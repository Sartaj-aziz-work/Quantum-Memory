"""Calibrate the ECM compact model to the inkjet-printed Ag/MoS2/Au memristor of
J. Chen et al., "Inkjet-printed reconfigurable and recyclable memristors on paper",
InfoMat 7, e70000 (2025), DOI 10.1002/inf2.70000.

Data used (main text):
  CC 1 mA      non-volatile, retention > 5000 s, V_SET 0.29 +/- 0.10 V, V_RESET -0.44 +/- 0.20 V
  CC 0.1 mA    "unstable (self-recovering) non-volatile", retention < 2000 s
  CC 0.01 mA   volatile, V_SET 0.40 +/- 0.19 V (validation, not fitted)
  LIF test     after firing, the device recovers within the next 100 us at a 0.1 V read
  XPS          Mo:S = 1:1.83 -> S-vacancy fraction c = (2 - 1.83)/2 = 0.085 (fixed)
  BDT healing  higher forming voltage, retention even below 0.01 mA, switching lost
               within <= 3 scans (qualitative validation of the vacancy term)

Fixed from physics or from the hBN step (see docs/models/mos2_compact_model.md):
  e_gt = 0.44 eV   Gibbs-Thomson: gamma*Omega/r1 = 1.2 J/m2 * 1.7e-29 m3 / 0.145 nm = 0.88 eV,
                   times a Bronsted factor 0.5 (only part of the chemical-potential change
                   lowers the barrier)
  v_dep = 0.25 V   ON-state device voltage after SET, V_C ~ 0.2-0.4 V (Ielmini/Ambrogio)
  eta, r_th, nu0   as hBN; a = 0.25 nm; n_hops = 8; r_leak = 5e7 Ohm (ON/OFF ~1e5 at 1 mA)
Free: Ea, alpha, Eb, En, alpha_n, d_close, r_tip.
Assumed sweep: 10 mV steps, 10 ms/step (Keithley 4200; rate not stated); RESET branch to -1 V
with no current limit.
"""
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from qmem.devices.ecm import ECMDevice, ECMParams, ou_offsets

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "processed" / "mos2_params.json"
C_VAC = (2.0 - 1.83) / 2.0
BASE = {"c_vac": C_VAC, "de_pristine": 0.3, "e_gt": 0.44, "v_dep": 0.25, "v_dep_w": 0.05,
        "n_hops": 8, "a": 0.25, "r_leak": 5e7, "eta": 3.2e-7, "r_th": 1e7, "m_max": 3000, "i_cc": 1e-3}
NAMES = ["ea", "alpha", "eb", "e_neck", "alpha_neck", "d_close", "r_tip"]
X0 = [0.74, 2.1, 0.36, 0.88, 1.4, 0.10, 2.0]


def build(x):
    return ECMParams(**BASE, **dict(zip(NAMES, x)))


def measure(p, n=8, seed=1, ccs=(1e-3, 1e-4, 1e-5)):
    d = ECMDevice(p)
    res = {}
    for icc in ccs:
        rng = np.random.default_rng(seed)
        r = [d.bipolar_sweep(i_cc_set=icc, rng=rng) for _ in range(n)]
        ks = [x["k_after_set"] for x in r]
        on = [d.resistance(k) < d.r_on_threshold() for k in ks]
        res[icc] = {
            "v_set": np.array([x["v_set"] for x in r], float),
            "v_reset": np.array([x["v_reset"] for x in r], float),
            "nonvolatile": float(np.mean([x["on_at_zero"] for x in r])),
            "ret0": float(np.median([d.retention(k, 0.0) if o else 0.0 for k, o in zip(ks, on)])),
            "neck": float(np.median([d.neck(k) for k in ks])),
            "r_on": float(np.median([d.resistance(k) for k in ks])),
        }
    # LIF recovery: a just-connected filament (single-atom neck) at a 0.1 V read
    res["lif_recovery_s"] = d.retention(p.n_hops, 0.1, i_cc=1e-5)
    return res


def cost(x):
    ea, al, eb, en, an, dc, rt = x
    if not (0.3 < ea < 1.5 and 0.1 < al < 8 and 0.05 < eb < ea and 0.3 < en < 1.5
            and 0 <= an < 8 and 0.02 < dc < 0.6 and 0 <= rt < 6):
        return 1e3
    r = measure(build(x))
    hi, mid, lo = r[1e-3], r[1e-4], r[1e-5]
    if np.all(np.isnan(hi["v_set"])) or np.all(np.isnan(hi["v_reset"])):
        return 1e2
    ret_hi, ret_mid = max(hi["ret0"], 1e-12), max(mid["ret0"], 1e-12)
    terms = [
        np.log(np.nanmean(hi["v_set"]) / 0.29),
        np.log(np.nanmean(np.abs(hi["v_reset"])) / 0.44),
        max(np.log(5000.0 / ret_hi), 0.0) / 3,  # > 5000 s
        (max(np.log(10.0 / ret_mid), 0.0) + max(np.log(ret_mid / 2000.0), 0.0)) / 3,  # 10..2000 s
        2.0 * lo["nonvolatile"],  # volatile at 0.01 mA
        max(np.log(max(r["lif_recovery_s"], 1e-12) / 1e-4), 0.0) / 3,  # recovers < 100 us at 0.1 V
        (1.0 - hi["nonvolatile"]) * 2.0,
    ]
    return float(np.sum(np.square(terms)))


def varied(p, a, b):
    return p.with_(ea=p.ea + a, e_neck=p.en + b)


def main(skip_fit=False):
    if skip_fit:
        rep = json.loads(OUT.read_text())
        x = np.array([rep["params"][k] for k in NAMES])
        fit_cost = rep["fit_cost"]
    else:
        x0 = np.array(X0)
        simplex = [x0] + [x0 * (1 + 0.08 * np.eye(len(x0))[i]) for i in range(len(x0))]
        res = minimize(cost, x0, method="Nelder-Mead",
                       options={"initial_simplex": simplex, "maxiter": 160, "xatol": 1e-4, "fatol": 1e-5})
        x, fit_cost = res.x, float(res.fun)
    p = build(x)
    print("fit cost", round(fit_cost, 5), {k: round(float(v), 4) for k, v in zip(NAMES, x)}, flush=True)

    # cycle-to-cycle: OU on Ea (V_SET spread) and on En (V_RESET spread), 1 mA
    best = None
    for s_a in (0.06, 0.09, 0.12, 0.15):
        for s_n in (0.04, 0.08, 0.12, 0.16):
            rng = np.random.default_rng(9)
            o_a, o_n = ou_offsets(40, s_a, rng=rng), ou_offsets(40, s_n, rng=rng)
            r = [ECMDevice(varied(p, a, b)).bipolar_sweep(i_cc_set=1e-3, rng=rng) for a, b in zip(o_a, o_n)]
            vs = [z["v_set"] for z in r]
            vr = [z["v_reset"] for z in r]
            err = (np.nanstd(vs) - 0.10) ** 2 + (np.nanstd(vr) - 0.20) ** 2
            if best is None or err < best[0]:
                best = (err, s_a, s_n)
    _, sig, sig_n = best

    full = measure(p, n=30, seed=2)
    rng = np.random.default_rng(4)
    cyc = {}
    for icc in (1e-3, 1e-5):
        o_a, o_n = ou_offsets(60, sig, rng=rng), ou_offsets(60, sig_n, rng=rng)
        r = [ECMDevice(varied(p, a, b)).bipolar_sweep(i_cc_set=icc, rng=rng) for a, b in zip(o_a, o_n)]
        vs = np.array([x["v_set"] for x in r], float)
        vr = np.array([x["v_reset"] for x in r], float)
        cyc[icc] = {"v_set_mean": float(np.nanmean(vs)), "v_set_sd": float(np.nanstd(vs)),
                    "v_reset_mean": float(np.nanmean(vr)) if np.any(np.isfinite(vr)) else None,
                    "v_reset_sd": float(np.nanstd(vr)) if np.any(np.isfinite(vr)) else None}
    report = {
        "source": "Chen et al., InfoMat 7, e70000 (2025)",
        "params": p.to_dict(), "fit_cost": fit_cost, "ou": {"theta": 0.55, "sigma_ea_eV": sig, "sigma_e_neck_eV": sig_n},
        "simulated": {f"{k:g}A": {kk: (vv.tolist() if isinstance(vv, np.ndarray) else vv)
                                  for kk, vv in v.items() if kk not in ("v_set", "v_reset")}
                      for k, v in full.items() if k != "lif_recovery_s"},
        "lif_recovery_s": full["lif_recovery_s"],
        "cycle_to_cycle": {f"{k:g}A": v for k, v in cyc.items()},
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(report, indent=2))
    print(json.dumps(report["simulated"], indent=2), "\nLIF", report["lif_recovery_s"],
          "\ncycles", json.dumps(report["cycle_to_cycle"], indent=2))


if __name__ == "__main__":
    import sys
    main(skip_fit="--skip-fit" in sys.argv)
