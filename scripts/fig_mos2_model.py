"""MoS2 (Ag/MoS2/Au, Chen et al. InfoMat 2025) model: validation and predictions."""
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from qmem.devices.ecm import ECMDevice, ECMParams, ou_offsets

ROOT = Path(__file__).resolve().parents[1]
rep = json.loads((ROOT / "data/processed/mos2_params.json").read_text())
p = ECMParams.from_dict(rep["params"])
s_a, s_n = rep["ou"]["sigma_ea_eV"], rep["ou"]["sigma_e_neck_eV"]
pred = {}


def varied(q, a, b):
    return q.with_(ea=q.ea + a, e_neck=q.en + b)


def set_and_retain(q, icc, n, rng, noise=True, v_read=0.0):
    o_a = ou_offsets(n, s_a, rng=rng) if noise else np.zeros(n)
    o_n = ou_offsets(n, s_n, rng=rng) if noise else np.zeros(n)
    out = []
    for a, b in zip(o_a, o_n):
        d = ECMDevice(varied(q, a, b))
        r = d.bipolar_sweep(i_cc_set=icc, v_neg=-0.01, v_pos=2.0 if q.t0 < 250 else 0.8, rng=rng)
        k = r["k_after_set"]
        on = d.resistance(k) < d.r_on_threshold()
        out.append((r["v_set"], d.retention(k, v_read) if on else 0.0, d.resistance(k), d.neck(k)))
    return np.array(out, float)


fig, ax = plt.subplots(2, 3, figsize=(15.5, 8.8), constrained_layout=True)

# (a) bipolar I-V, 1 mA (non-volatile) and 0.01 mA (volatile)
rng = np.random.default_rng(1)
for icc, c, lab in [(1e-3, "C0", "CC 1 mA"), (1e-5, "C3", "CC 0.01 mA")]:
    for k, (a, b) in enumerate(zip(ou_offsets(30, s_a, rng=rng), ou_offsets(30, s_n, rng=rng))):
        r = ECMDevice(varied(p, a, b)).bipolar_sweep(i_cc_set=icc, rng=rng)
        ax[0, 0].semilogy(r["v"], np.abs(r["i"]) + 1e-12, color=c, alpha=0.15, lw=0.8,
                          label=lab if k == 0 else None)
ax[0, 0].set(xlabel="Voltage (V)", ylabel="|I| (A)", title="(a) Bipolar sweeps: non-volatile vs volatile")
ax[0, 0].legend()

# (b) retention vs compliance current (zero bias)
ccs = np.logspace(-6, -2.5, 12)
med, lo, hi = [], [], []
for icc in ccs:
    x = set_and_retain(p, icc, 24, np.random.default_rng(2))[:, 1]
    x = np.maximum(x, 1e-9)
    med.append(np.median(x)); lo.append(np.percentile(x, 10)); hi.append(np.percentile(x, 90))
pred["retention_vs_cc"] = {"cc_A": ccs.tolist(), "median_s": med, "p10_s": lo, "p90_s": hi}
ax[0, 1].fill_between(ccs * 1e3, lo, hi, alpha=0.25, label="model 10–90 %")
ax[0, 1].loglog(ccs * 1e3, med, "o-", label="model median")
ax[0, 1].annotate("", xy=(1, 2e4), xytext=(1, 5e3), arrowprops={"arrowstyle": "->", "lw": 2})
ax[0, 1].plot([1], [5e3], "ks", ms=8, label="Chen 2025: >5000 s @1 mA")
ax[0, 1].plot([0.1], [2e3], "kv", ms=8, label="<2000 s @0.1 mA")
ax[0, 1].axvspan(1e-3, 1e-2, color="0.85", label="volatile @≤0.01 mA")
ax[0, 1].axhline(1e-4, ls=":", color="k")
ax[0, 1].set(xlabel="Compliance current (mA)", ylabel="Zero-bias retention (s)", ylim=(1e-9, 1e12),
             title="(b) Volatile → non-volatile with compliance")
ax[0, 1].legend(fontsize=8, loc="upper left")

# (c) R_on vs compliance: R_on * I_cc ~ constant
r_on = []
for icc in ccs:
    x = set_and_retain(p, icc, 6, np.random.default_rng(3), noise=False)
    r_on.append(np.median(x[:, 2]))
ax[0, 2].loglog(ccs * 1e3, r_on, "o-", label="model (end of SET branch)")
ax[0, 2].loglog(ccs * 1e3, 0.3 / ccs, "k--", label="R = 0.3 V / I_cc")
ax[0, 2].set(xlabel="Compliance current (mA)", ylabel="R_on (Ω)", title="(c) Neck size set by compliance")
ax[0, 2].legend()

# (d) sulfur-vacancy trade-off
cs = np.array([1e-3, 3e-3, 1e-2, 3e-2, 0.085, 0.2])
vset, ret_mid, vol_lo = [], [], []
for c in cs:
    q = p.with_(c_vac=float(c))
    x1 = set_and_retain(q, 1e-3, 10, np.random.default_rng(4), noise=False)
    x2 = set_and_retain(q, 1e-4, 6, np.random.default_rng(5), noise=False)
    x3 = set_and_retain(q, 1e-5, 6, np.random.default_rng(6), noise=False)
    vset.append(np.nanmean(x1[:, 0])); ret_mid.append(np.median(np.maximum(x2[:, 1], 1e-9)))
    vol_lo.append(np.median(np.maximum(x3[:, 1], 1e-9)))
pred["vacancy_tradeoff"] = {"c_vac": cs.tolist(), "v_set_1mA_V": vset, "ret_0p1mA_s": ret_mid,
                            "ret_0p01mA_s": vol_lo}
ax2 = ax[1, 0].twinx()
ax[1, 0].semilogx(cs, vset, "o-", color="C0", label="V_SET @1 mA")
ax2.loglog(cs, ret_mid, "s-", color="C1", label="retention @0.1 mA")
ax2.loglog(cs, vol_lo, "^-", color="C3", label="retention @0.01 mA")
ax[1, 0].axvline(0.085, color="k", ls="--")
ax[1, 0].text(0.09, np.nanmin(vset), " as-printed\n (XPS)", va="bottom")
ax[1, 0].axvline(1e-3, color="0.5", ls=":")
ax[1, 0].text(1.1e-3, np.nanmin(vset), " BDT-healed\n (assumed)", va="bottom")
ax[1, 0].set(xlabel="S-vacancy pathway fraction c", ylabel="V_SET (V)",
             title="(d) Vacancies: easier switching, shorter memory")
ax2.set_ylabel("Zero-bias retention (s)")
h1, l1 = ax[1, 0].get_legend_handles_labels(); h2, l2 = ax2.get_legend_handles_labels()
ax[1, 0].legend(h1 + h2, l1 + l2, fontsize=8, loc="center right")

# (e) temperature (preliminary, Arrhenius only)
temps = np.array([300, 250, 200, 150, 100, 77])
vs_t, ret_t = [], []
for t0 in temps:
    q = p.with_(t0=float(t0))
    x = set_and_retain(q, 1e-5, 6, np.random.default_rng(7), noise=False)
    vs_t.append(np.nanmean(x[:, 0])); ret_t.append(np.median(np.maximum(x[:, 1], 1e-9)))
pred["temperature"] = {"T_K": temps.tolist(), "v_set_0p01mA_V": vs_t, "ret_0p01mA_s": ret_t}
ax3 = ax[1, 1].twinx()
ax[1, 1].plot(temps, vs_t, "o-", color="C0", label="V_SET")
ax3.semilogy(temps, ret_t, "s-", color="C1", label="retention (0.01 mA SET)")
ax[1, 1].set(xlabel="Ambient temperature (K)", ylabel="V_SET (V)",
             title="(e) Cooling: volatile becomes non-volatile (Arrhenius only)")
ax3.set_ylabel("Zero-bias retention (s)")
h1, l1 = ax[1, 1].get_legend_handles_labels(); h2, l2 = ax3.get_legend_handles_labels()
ax[1, 1].legend(h1 + h2, l1 + l2, fontsize=8)

# (f) neck dissolution after SET at 1 mA vs 0.1 mA (zero bias), one trajectory each
for icc, c in [(1e-3, "C0"), (1e-4, "C1"), (3e-5, "C2")]:
    d = ECMDevice(p)
    r = d.bipolar_sweep(i_cc_set=icc, v_neg=-0.01, rng=np.random.default_rng(8))
    k0 = r["k_after_set"]
    t_end = max(10 * d.retention(k0, 0.0), 1e-6)
    out = d.run([(t_end, 0.0)], n0=k0, rng=np.random.default_rng(9))
    t = np.concatenate([[1e-9], out["ev_t"]]); k = np.concatenate([[k0], out["ev_n"]])
    ax[1, 2].step(t, d.resistance(k), where="post", color=c, label=f"after SET @{icc*1e3:g} mA")
ax[1, 2].axhline(ECMDevice(p).r_on_threshold(), ls=":", color="k")
ax[1, 2].set(xscale="log", yscale="log", xlabel="Time at 0 V (s)", ylabel="R (Ω)",
             title="(f) Zero-bias decay: thin necks fail first")
ax[1, 2].legend(fontsize=8)

(ROOT / "figures").mkdir(exist_ok=True)
fig.savefig(ROOT / "figures/mos2_model.png", dpi=170)
(ROOT / "data/processed/mos2_predictions.json").write_text(json.dumps(pred, indent=2, default=float))
print(json.dumps(pred, indent=1, default=float))
