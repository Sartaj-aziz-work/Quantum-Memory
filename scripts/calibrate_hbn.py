"""Calibrate the ECM compact model (gap + neck) to the Ag/hBN volatile memristor of
Song et al., Adv. Electron. Mater. 10, 2300564 (2024), main text Fig. 1 and SI Figs. S4-S5.

Two measurement circuits, as in the paper:
  DC sweeps   Keithley 4200, active compliance 1 uA, no series resistor
  pulses      source -> series resistor (value not given, fitted) -> device, 2 V

Targets
  DC      V_th 0.96 +/- 0.16 V, V_hold 0.20 +/- 0.12 V (100 cycles)
  pulse   delay <= ~30 ns                                    (SI Fig. S4b)
          relaxation t0 = 0.12, 0.26, 0.46 us for 0.5, 1, 2 us (SI Fig. S4c)
          current just after switching ~1.3 uA, at pulse end ~1.6, 1.85, 2.0 uA
          (read from SI Fig. S4c plots, so weighted lower)

Stage A  Nelder-Mead on (Ea, Eb, alpha, d_close, En, alpha_neck, eta, R_s), fixed seeds.
Stage B  cycle-to-cycle Ornstein-Uhlenbeck (theta = 0.55, Song 2024) on Ea (sets V_th
         spread, sigma from a grid) and a small fixed one on Eb (0.03 eV). The neck barrier
         En is NOT varied: any spread there multiplies the relaxation time by exp(sigma/kT)
         and breaks the SI Fig. S5 endurance (tested: sigma_En = 0.04 eV -> only 64 % of
         cycles reset). Then (Ea, alpha) are re-centred jointly with the noise on.
Stage C  checks not used in the fit: OU theta refit, ON/OFF ratio, and the SI Fig. S5
         endurance waveform (2.2 V/3 us program, 0 V/1 us gap, 0.2 V/6 us read).
"""
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from qmem.devices.ecm import ECMDevice, ECMParams, ou_offsets

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "processed" / "hbn_params.json"
V_PULSE = 2.0
WIDTHS = np.array([0.5e-6, 1e-6, 2e-6])
T0_TARGET = np.array([0.12e-6, 0.26e-6, 0.46e-6])
I_END_TARGET = np.array([1.6e-6, 1.85e-6, 2.0e-6])
I_ON_TARGET = 1.3e-6
BASE = {"n_hops": 9, "m_max": 6, "a": 0.25, "tunnel_barrier": 1.0}  # neck cap: see docs, endurance
NAMES = ["ea", "eb", "alpha", "d_close", "e_neck", "alpha_neck", "eta", "r_series"]
X0 = [0.959, 0.289, 0.835, 0.39, 0.366, 0.087, 3.2e-7, 0.95e6]  # analytic start (see docs)
SCALE = np.array([1, 1, 1, 1, 1, 1, 1e-7, 1e6])


def build(x):
    kw = dict(zip(NAMES, x))
    r_s = kw.pop("r_series")
    p = ECMParams(**BASE, **kw)
    return p, p.with_(r_series=r_s, i_cc=np.inf)


def measure(p_dc, p_pulse, seed=0, n_sweep=24, n_pulse=24):
    rng = np.random.default_rng(seed)
    dc, pl = ECMDevice(p_dc), ECMDevice(p_pulse)
    sw = [dc.dc_sweep(rng=rng) for _ in range(n_sweep)]
    res = {"v_th": np.array([s["v_th"] for s in sw]), "v_hold": np.array([s["v_hold"] for s in sw])}
    for w in WIDTHS:
        q = [pl.pulse(V_PULSE, w, t_after=20e-6, rng=rng) for _ in range(n_pulse)]
        for key in ("delay", "relaxation", "i_on", "i_end", "m_end"):
            res.setdefault(key, []).append(np.array([z[key] for z in q], float))
    return res


def _med(a):
    a = np.where(np.isfinite(a), a, np.nan)
    return np.nanmedian(a) if np.any(np.isfinite(a)) else np.nan


def summarize(r):
    return {
        "v_th": np.nanmean(r["v_th"]), "v_hold": np.nanmean(r["v_hold"]),
        "delay": _med(np.concatenate(r["delay"])),
        "t0": np.array([_med(a) for a in r["relaxation"]]),
        "i_on": _med(np.concatenate(r["i_on"])),
        "i_end": np.array([_med(a) for a in r["i_end"]]),
        "m_end": np.array([_med(a) for a in r["m_end"]]),
        "fail": np.mean(np.isnan(r["v_th"])) + np.mean(np.isnan(np.concatenate(r["delay"]))),
    }


def cost(xs):
    x = np.asarray(xs) * SCALE
    ea, eb, alpha, d, en, an, eta, rs = x
    if not (0.4 < ea < 2 and 0.1 < eb < ea and 0.2 < alpha < 3 and 0.1 < d < 0.9
            and 0.1 < en < 1 and 0.0 <= an < alpha and 0 < eta < 1e-4 and 1e5 < rs < 3e6):
        return 1e3
    s = summarize(measure(*build(x)))
    if s["fail"] > 0.3 or not np.all(np.isfinite(s["t0"])):
        return 1e2
    terms = [
        np.log(s["v_th"] / 0.96),
        np.log(max(s["v_hold"], 1e-3) / 0.20),
        0.5 * max(np.log(s["delay"] / 30e-9), 0.0),  # "within ~30 ns": penalise only slower
        *np.log(s["t0"] / T0_TARGET),
        *(0.5 * np.log(s["i_end"] / I_END_TARGET)),
        0.5 * np.log(s["i_on"] / I_ON_TARGET),
    ]
    return float(np.nansum(np.square(terms)))


SIG_EB = 0.03  # eV, fixed: larger values break endurance (docs section 5)


def varied(p, a, b):
    return p.with_(ea=p.ea + a, eb=p.eb + b)


def cycles(p_dc, sig_ea, sig_en, n=100, seed=7):
    rng = np.random.default_rng(seed)
    o_ea, o_en = ou_offsets(n, sig_ea, rng=rng), ou_offsets(n, sig_en, rng=rng)
    out = [ECMDevice(varied(p_dc, a, b)).dc_sweep(rng=rng) for a, b in zip(o_ea, o_en)]
    return np.array([c["v_th"] for c in out]), np.array([c["v_hold"] for c in out])


def endurance(p_pulse, sig_ea, sig_en, n=300, seed=3):
    """SI Fig. S5 waveform. LRS from the program-pulse state, HRS from the state after the 0.2 V read."""
    rng = np.random.default_rng(seed)
    o_ea, o_en = ou_offsets(n, sig_ea, rng=rng), ou_offsets(n, sig_en, rng=rng)
    lrs, hrs, k = [], [], 0
    for a, b in zip(o_ea, o_en):
        d = ECMDevice(varied(p_pulse, a, b))
        out = d.run([(3e-6, 2.2), (1e-6, 0.0), (6e-6, 0.2)], n0=k, rng=rng, record_events=False)
        k_prog, k = out["seg_end_n"][0], out["seg_end_n"][2]
        lrs.append(float(d.resistance(k_prog)))
        hrs.append(float(d.resistance(k)))
    lrs, hrs = np.array(lrs), np.array(hrs)
    thr = ECMDevice(p_pulse).r_on_threshold()
    return {"lrs_median_ohm": float(np.median(lrs)), "hrs_median_ohm": float(np.median(hrs)),
            "frac_cycles_set": float(np.mean(lrs < thr)),
            "frac_cycles_reset_by_read_end": float(np.mean(hrs > thr))}


def main(skip_fit=False):
    if skip_fit:
        rep = json.loads(OUT.read_text())
        x = np.array([rep["stage_a_x"][k] for k in NAMES])
        fit_cost = rep["fit_cost"]
    else:
        x0 = np.array(X0) / SCALE
        simplex = [x0] + [x0 * (1 + 0.06 * np.eye(len(x0))[i]) for i in range(len(x0))]
        res = minimize(cost, x0, method="Nelder-Mead",
                       options={"initial_simplex": simplex, "maxiter": 220, "xatol": 1e-4, "fatol": 1e-4})
        x, fit_cost = res.x * SCALE, float(res.fun)
    print("Stage A cost", round(fit_cost, 4), {k: float(f"{v:.4g}") for k, v in zip(NAMES, x)}, flush=True)
    p_dc, p_pl = build(x)

    # Stage B: sigmas by grid, then re-centre (Ea, alpha) jointly with the noise on,
    # so the noisy mean V_th, V_hold and the pulse delay stay on target (two rounds).
    def recentre_cost(y, sig_ea, sig_en):
        q_dc = p_dc.with_(ea=y[0], alpha=y[1])
        q_pl = p_pl.with_(ea=y[0], alpha=y[1])
        vth, vh = cycles(q_dc, sig_ea, sig_en, n=60)
        rng = np.random.default_rng(5)
        dl = np.nanmedian([ECMDevice(q_pl).pulse(V_PULSE, 0.5e-6, t_after=0, rng=rng)["delay"] for _ in range(40)])
        return (np.log(np.nanmean(vth) / 0.96) ** 2 + 0.5 * np.log(max(np.nanmean(vh), 1e-3) / 0.20) ** 2
                + 0.5 * max(np.log(dl / 30e-9), 0.0) ** 2)

    for _ in range(2):
        best = None
        for sig_ea in (0.06, 0.08, 0.10, 0.12):
            sig_en = SIG_EB
            vth, vh = cycles(p_dc, sig_ea, sig_en, n=60)
            err = (np.nanstd(vth) - 0.16) ** 2
            if best is None or err < best[0]:
                best = (err, sig_ea, sig_en)
        _, sig_ea, sig_en = best
        r2 = minimize(recentre_cost, [p_dc.ea, p_dc.alpha], args=(sig_ea, sig_en), method="Nelder-Mead",
                      options={"maxiter": 40, "initial_simplex": [[p_dc.ea, p_dc.alpha], [p_dc.ea + 0.03, p_dc.alpha],
                                                                    [p_dc.ea, p_dc.alpha + 0.05]]})
        p_dc = p_dc.with_(ea=r2.x[0], alpha=r2.x[1])
        p_pl = p_pl.with_(ea=r2.x[0], alpha=r2.x[1])
        print("Stage B", sig_ea, sig_en, r2.x, round(r2.fun, 4), flush=True)
    vth, vh = cycles(p_dc, sig_ea, sig_en, n=100)
    z = vth - np.nanmean(vth)
    theta_fit = 1.0 - np.nansum(z[1:] * z[:-1]) / np.nansum(z[:-1] ** 2)
    s = summarize(measure(p_dc, p_pl, seed=1, n_sweep=100, n_pulse=100))

    d0 = ECMDevice(p_dc)
    report = {
        "source": "Song et al., Adv. Electron. Mater. 10, 2300564 (2024) + SI",
        "stage_a_x": dict(zip(NAMES, map(float, x))), "fit_cost": fit_cost,
        "params_dc": p_dc.to_dict(), "params_pulse": p_pl.to_dict(),
        "ou": {"theta": 0.55, "sigma_ea_eV": sig_ea, "sigma_eb_eV": sig_en, "sigma_e_neck_eV": 0.0},
        "targets": {"v_th": [0.96, 0.16], "v_hold": [0.20, 0.12], "delay_max_s": 30e-9,
                    "t0_s": T0_TARGET.tolist(), "i_on_A": I_ON_TARGET, "i_end_A": I_END_TARGET.tolist()},
        "simulated": {
            "v_th_mean": float(np.nanmean(vth)), "v_th_sd": float(np.nanstd(vth)),
            "v_hold_mean": float(np.nanmean(vh)), "v_hold_sd": float(np.nanstd(vh)),
            "delay_median_s": float(s["delay"]), "t0_s": s["t0"].tolist(),
            "i_on_A": float(s["i_on"]), "i_end_A": s["i_end"].tolist(), "neck_atoms_end": s["m_end"].tolist(),
            "theta_refit": float(theta_fit),
            "hrs_ohm": float(d0.resistance(0)), "r_connected_ohm": float(d0.resistance(p_dc.n_hops)),
        },
        "validation_si_fig_s5": endurance(p_pl, sig_ea, sig_en),
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(report, indent=2))
    print(json.dumps({k: report[k] for k in ("ou", "simulated", "validation_si_fig_s5")}, indent=2))


if __name__ == "__main__":
    import sys
    main(skip_fit="--skip-fit" in sys.argv)
