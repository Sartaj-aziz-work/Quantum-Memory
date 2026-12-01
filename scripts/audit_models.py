"""Physics and logic audit of the ECM model for both calibrated devices.

Each check prints PASS/FAIL with the number behind it. Run after any model change.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import calibrate_hbn as ch

from qmem.devices.ecm import K_B_EV, ECMDevice, ECMParams

ROOT = Path(__file__).resolve().parents[1]
H = json.loads((ROOT / "data/processed/hbn_params.json").read_text())
M = json.loads((ROOT / "data/processed/mos2_params.json").read_text())
h_dc, h_pl = ECMParams.from_dict(H["params_dc"]), ECMParams.from_dict(H["params_pulse"])
mo = ECMParams.from_dict(M["params"])
results = []


def check(name, ok, detail):
    results.append(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")


# 1. Zero-bias equilibrium: with no current, every volatile chain must relax to OFF
d = ECMDevice(h_dc)
r_f, r_b = d.rates(np.arange(h_dc.k_max + 1), 0.0)
check("hBN no growth at 0 V", np.all(r_f[h_dc.n_hops:] == 0), "neck growth rates zero at zero current")

# 2. Polarity: negative bias must never grow the neck and must speed dissolution
dm = ECMDevice(mo)
k = mo.n_hops + 50
f_neg, b_neg = dm.rates(np.array([k]), -0.2, np.inf)
f_pos, b_pos = dm.rates(np.array([k]), +0.0, np.inf)
check("MoS2 polarity", f_neg[0] == 0 and b_neg[0] > b_pos[0],
      f"growth at -0.2 V = {f_neg[0]:.1e}/s; loss -0.2 V / 0 V = {b_neg[0] / b_pos[0]:.1e}")

# 3. Compliance: current never exceeds i_cc; V_dev + I*R_s = V
for p, v in [(h_pl, 2.0), (mo, 0.8)]:
    dd = ECMDevice(p)
    ks = np.arange(p.k_max + 1)
    i, vd = dd.operating_point(ks, v)
    limited = np.abs(i) >= p.i_cc * (1 - 1e-12)
    kirchhoff = np.isclose(vd + i * p.r_series, v, atol=1e-9)
    ok = np.all(np.abs(i) <= p.i_cc * (1 + 1e-12)) and np.all(limited | kirchhoff)
    check("circuit law", bool(ok), f"max |I| = {np.max(np.abs(i)):.3g} A, limited states obey I = I_cc")

# 4. MFPT vs SSA (MoS2, mid-size neck, 0 V)
k0 = mo.n_hops + 12
mf = dm.mfpt_down(0.0, k0, dm.k_off())
rng = np.random.default_rng(0)
ts = []
for _ in range(300):
    out = dm.run([(50 * mf, 0.0)], n0=k0, rng=rng)
    off = dm.resistance(out["ev_n"]) > dm.r_on_threshold()
    ts.append(out["ev_t"][off][0])
err = abs(np.mean(ts) - mf) / mf
check("MFPT = SSA mean", err < 0.1, f"MFPT {mf:.3g} s, SSA {np.mean(ts):.3g} s ({100 * err:.1f} %)")

# 5. Neck lumping: compare retention with atom-by-atom neck
for icc in (1e-3, 1e-4):
    r = dm.bipolar_sweep(i_cc_set=icc, v_neg=-0.01, rng=np.random.default_rng(1))
    m = dm.neck(r["k_after_set"])
    exact = ECMDevice(mo.with_(neck_lin=3000))
    k_exact = mo.n_hops + int(m) - 1
    t_l = dm.retention(r["k_after_set"], 0.0)
    t_e = exact.retention(k_exact, 0.0)
    check(f"lumped neck retention @{icc * 1e3:g} mA", abs(np.log(t_l / t_e)) < np.log(1.5),
          f"m = {m:.0f}: lumped {t_l:.3g} s vs atom-by-atom {t_e:.3g} s")

# 6. Joule heating stays physical at the MoS2 RESET point and in hBN pulses
for p, v, icc, lab in [(mo, -0.44, np.inf, "MoS2 RESET -0.44 V, 1 mA neck"), (h_pl, 2.0, np.inf, "hBN 2 V pulse")]:
    dd = ECMDevice(p)
    kk = p.n_hops + (140 if p is mo else 3)
    kk = min(kk, p.k_max)
    i, vd = dd.operating_point(kk, v, icc)
    dT = p.r_th / dd.neck(kk) * abs(i * vd)
    check(f"heating {lab}", dT < 300, f"dT = {dT:.1f} K (I = {abs(i) * 1e3:.3g} mA)")

# 7. MoS2 neck cap not limiting
r = dm.bipolar_sweep(i_cc_set=3e-3, v_neg=-0.01, rng=np.random.default_rng(2))
check("MoS2 m_max not reached at 3 mA", dm.neck(r["k_after_set"]) < 0.5 * mo.m_max,
      f"neck {dm.neck(r['k_after_set']):.0f} atoms, cap {mo.m_max}")

# 8. R_on * I_cc ~ V_C (Ielmini): 0.2-0.4 V
vc = []
for icc in (1e-4, 1e-3):
    r = dm.bipolar_sweep(i_cc_set=icc, v_neg=-0.01, rng=np.random.default_rng(3))
    vc.append(dm.resistance(r["k_after_set"]) * icc)
check("R_on * I_cc = V_C", all(0.15 < x < 0.45 for x in vc), f"{np.round(vc, 3)} V")

# 9. Gibbs-Thomson magnitude vs theory (gamma*Omega/r, Bronsted 0.5)
gamma, omega, r1 = 1.2, 1.7e-29, 0.145e-9
theory = 0.5 * gamma * omega / r1 / 1.602e-19
check("Gibbs-Thomson e_gt", abs(mo.e_gt - theory) < 0.1, f"model {mo.e_gt:.2f} eV, theory {theory:.2f} eV")

# 10. Barrier sanity: Ag migration barriers 0.2-1.2 eV; neck barrier near Ag surface diffusion (0.5-0.7 eV
#     measured, Wang 2019) once the vacancy prefactor c is folded in
for lab, p in [("hBN", h_dc), ("MoS2", mo)]:
    eff = p.en + (0 if p.c_vac is None else -K_B_EV * 300 * np.log(p.c_vac))
    check(f"{lab} barriers in range", 0.2 < p.eb < 1.2 and 0.2 < p.ea < 1.2 and 0.2 < p.en < 1.2,
          f"Ea {p.ea:.2f}, Eb {p.eb:.2f}, En {p.en:.2f} eV (effective En incl. pathway factor {eff:.2f} eV)")

# 11. hBN regression with the current code. The relaxation distribution is very broad
#     (0.5 us pulse: p25 0.02 us, p75 0.26 us), so use 400 pulses per width.
s = ch.summarize(ch.measure(h_dc, h_pl, seed=1, n_sweep=40, n_pulse=20))
hp = ECMDevice(h_pl)
rng = np.random.default_rng(11)
t0 = np.array([np.nanmedian([hp.pulse(2.0, w, t_after=20e-6, rng=rng)["relaxation"] for _ in range(400)])
               for w in ch.WIDTHS])
check("hBN still calibrated", s["delay"] < 60e-9 and np.all(np.abs(np.log(t0 / ch.T0_TARGET)) < np.log(1.5))
      and abs(s["v_th"] - 0.96) < 0.1,
      f"delay {s['delay'] * 1e9:.0f} ns, t0 {np.round(t0 * 1e6, 3)} us (data 0.12/0.26/0.46), "
      f"Vth {s['v_th']:.2f}, Vhold {s['v_hold']:.2f}")

# 12. BDT-healed MoS2 (c = 0.001): Chen observations, qualitative
b = ECMDevice(mo.with_(c_vac=1e-3))
rs = [b.bipolar_sweep(i_cc_set=1e-3, rng=np.random.default_rng(s)) for s in range(10)]
rl = [b.bipolar_sweep(i_cc_set=1e-5, v_neg=-0.01, rng=np.random.default_rng(s)) for s in range(10)]
vset = np.nanmean([x["v_set"] for x in rs])
vres = np.nanmean([x["v_reset"] for x in rs])
ret_low = np.median([b.retention(x["k_after_set"], 0.0) for x in rl])
check("BDT: higher V_SET", vset > 0.29, f"{vset:.3f} V vs 0.29 V")
check("BDT: longer low-CC retention", ret_low > 1e-3, f"{ret_low:.3g} s at 0.01 mA (untreated: volatile)")
check("BDT: switching lost (EXPECTED FAIL, breakdown damage not modelled)", not np.isfinite(vres),
      f"model still RESETs at {vres:.3f} V; Chen's BDT devices lose switching within 3 scans")

print(f"\n{sum(results)}/{len(results)} checks passed")
