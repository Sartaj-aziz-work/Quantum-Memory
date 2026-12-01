"""Validation figure for the calibrated hBN volatile memristor model (step 1b: gap + neck).

Compares with Song et al., Adv. Electron. Mater. 10, 2300564 (2024), Fig. 1 and SI Figs. S4-S5.
"""
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from qmem.devices.ecm import ECMDevice, ECMParams, ou_offsets

ROOT = Path(__file__).resolve().parents[1]
rep = json.loads((ROOT / "data/processed/hbn_params.json").read_text())
p_dc = ECMParams.from_dict(rep["params_dc"])
p_pl = ECMParams.from_dict(rep["params_pulse"])
sig_ea, sig_eb = rep["ou"]["sigma_ea_eV"], rep["ou"]["sigma_eb_eV"]
rng = np.random.default_rng(11)

fig, ax = plt.subplots(2, 3, figsize=(15, 8.5), constrained_layout=True)

# (a) 100 DC cycles with OU cycle-to-cycle variation
o_ea, o_eb = ou_offsets(100, sig_ea, rng=rng), ou_offsets(100, sig_eb, rng=rng)
vth, vh = [], []
for a, b in zip(o_ea, o_eb):
    r = ECMDevice(p_dc.with_(ea=p_dc.ea + a, eb=p_dc.eb + b)).dc_sweep(rng=rng)
    vth.append(r["v_th"]); vh.append(r["v_hold"])
    ax[0, 0].semilogy(r["v"], np.abs(r["i"]) + 1e-14, color="C0", alpha=0.12, lw=0.8)
ax[0, 0].set(xlabel="Voltage (V)", ylabel="|I| (A)", title="(a) 100 simulated DC cycles, CC 1 µA")

# (b) V_th, V_hold histograms vs paper
b = np.linspace(0, 1.6, 33)
ax[0, 1].hist(vth, b, alpha=0.7, label=f"V_th model {np.nanmean(vth):.2f}±{np.nanstd(vth):.2f}")
ax[0, 1].hist(vh, b, alpha=0.7, label=f"V_hold model {np.nanmean(vh):.2f}±{np.nanstd(vh):.2f}")
for m, s, c in [(0.96, 0.16, "C0"), (0.20, 0.12, "C1")]:
    ax[0, 1].axvspan(m - s, m + s, color=c, alpha=0.12)
    ax[0, 1].axvline(m, color=c, ls="--")
ax[0, 1].set(xlabel="Voltage (V)", ylabel="Cycles", title="(b) Model vs paper (dashed: mean ± sd)")
ax[0, 1].legend(fontsize=9)

# (c) current during 2 V pulses (cf. SI Fig. S4c)
d = ECMDevice(p_pl)
for w, c in zip([0.5e-6, 1e-6, 2e-6], ["C0", "C1", "C2"]):
    out = d.run([(w, 2.0), (3e-6, 0.0)], rng=int(w * 1e7) + 3)
    t = np.concatenate([[0], out["ev_t"], [w + 3e-6]])
    k = np.concatenate([[0], out["ev_n"], [out["ev_n"][-1]]])
    v = np.where(t < w, 2.0, 0.0)
    i = d.operating_point(k, v)[0]
    ax[0, 2].step(t * 1e6, i * 1e6, where="post", color=c, lw=2.2 - 0.5 * (c != "C0"), label=f"{w*1e6:g} µs")
ax[0, 2].set(xlabel="Time (µs)", ylabel="Current (µA)", title="(c) 2 V pulses, series R: ON current rises")
ax[0, 2].legend(title="width")

# (d) relaxation vs pulse width: model vs SI Fig. S4c
widths = np.array([0.25, 0.5, 1, 1.5, 2, 3]) * 1e-6
rng2 = np.random.default_rng(4)
q = [[d.pulse(2.0, w, t_after=20e-6, rng=rng2)["relaxation"] for _ in range(80)] for w in widths]
med = np.array([np.nanmedian(x) for x in q])
lo = np.array([np.nanpercentile(x, 25) for x in q]); hi = np.array([np.nanpercentile(x, 75) for x in q])
ax[1, 0].fill_between(widths * 1e6, lo * 1e6, hi * 1e6, alpha=0.25, label="model 25–75 %")
ax[1, 0].plot(widths * 1e6, med * 1e6, "o-", label="model median")
ax[1, 0].plot([0.5, 1, 2], [0.12, 0.26, 0.46], "ks", ms=8, label="Song 2024 SI S4c")
ax[1, 0].set(xlabel="Pulse width (µs)", ylabel="Relaxation (µs)", title="(d) Longer pulse, thicker neck, slower reset (cap 6 atoms)")
ax[1, 0].legend()

# (e) resistance trajectory through gap closing, neck growth, neck loss, gap opening
out = d.run([(2e-6, 2.0), (2e-6, 0.0)], rng=8)
t = np.concatenate([[0], out["ev_t"]]); k = np.concatenate([[0], out["ev_n"]])
ax[1, 1].step(t * 1e6, d.resistance(k), where="post")
ax[1, 1].axvspan(0, 2, color="0.88")
ax[1, 1].axhline(d.r_on_threshold(), ls=":", color="k")
ax[1, 1].set(yscale="log", xlabel="Time (µs)", ylabel="R device (Ω)",
             title="(e) One 2 µs pulse: SET, thickening, self-reset")

# (f) switching probability map
amps = np.linspace(0.8, 2.2, 15)
pw = np.logspace(-9, -6, 13)
P = np.array([[d.switching_probability(a, w, trials=50, rng=5) for w in pw] for a in amps])
im = ax[1, 2].pcolormesh(pw * 1e9, amps, P, shading="auto", cmap="viridis", vmin=0, vmax=1)
ax[1, 2].set(xscale="log", xlabel="Pulse width (ns)", ylabel="Amplitude (V)", title="(f) Switching probability")
fig.colorbar(im, ax=ax[1, 2], label="P(switch)")

(ROOT / "figures").mkdir(exist_ok=True)
fig.savefig(ROOT / "figures/hbn_model_validation.png", dpi=180)
print("saved figures/hbn_model_validation.png")
