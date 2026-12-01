# Step 1 / 1b / 1c: hBN volatile memristor, stochastic compact model

Code: `src/qmem/devices/ecm.py` · Calibration: `scripts/calibrate_hbn.py` · Figure: `scripts/fig_hbn_model.py` · Audit: `scripts/audit_models.py` · Tests: `tests/test_ecm.py`

Calibration source: L. Song et al., "Spiking Neurons with Neural Dynamics Implemented Using Stochastic Memristors", Adv. Electron. Mater. 10, 2300564 (2024), Fig. 1 and Supporting Information Figs. S4–S5.

## 1. Physical picture
- Ag/hBN/Ag electrochemical-metallization cell, one dominant weak spot.
- The filament crosses most of the film; a tunnel gap remains at the inert electrode.
- **Gap:** Ag hops (a = 0.25 nm) close the gap from the remnant value x_res to the connected gap d_close.
- **Neck (step 1b):** once connected, current-driven Ag deposition adds atoms to the contact (m atoms = m parallel tunnelling channels). The neck must dissolve before the gap can reopen.
- Volatile because the dissolution barriers are lower than the closing barrier, and hBN has no dangling bonds to anchor Ag.

## 2. Equations (shared with MoS₂; MoS₂-only terms are off for hBN)
| Quantity | Expression |
|---|---|
| Device resistance | [R0·exp(gap/λ)/m] ∥ R_leak, R0 = h/2e², λ = 0.098 nm (Simmons, φ = 1 eV) |
| Circuit | source → R_series → device, active limit I_cc (DC: 1 µA, R_s = 0; pulses: R_s fitted, no limit) |
| Gap closing / opening | ν0·exp(−max(Ea ∓ α·V_dev/gap, 0)/kT) |
| Neck growth | η·I/q for I > 0 |
| Neck loss | ν0·exp(−max(En + α_n·V_dev/gap, 0)/kT) |
| Temperature | T = T0 + (R_th/m)·I·V_dev |

## 3. Calibration and final values
- Nelder–Mead on 8 parameters against 10 targets. Then the cycle-to-cycle OU process (θ = 0.55): σ(Ea) = 0.08 eV and σ(Eb) = 0.03 eV, with (Ea, α) re-centred while the noise is on.

| Parameter | Value |
|---|---|
| Ea / Eb / En | 0.970 / 0.289 / 0.366 eV |
| α / α_n | 0.831 / 0.087 nm |
| d_close | 0.390 nm (single-atom contact ≈ 0.70 MΩ) |
| x_res | 2.64 nm (9 hops) |
| Neck cap m_max | 6 atoms |
| η | 3.2×10⁻⁷ Ag atoms per electron |
| R_series | 0.97 MΩ |

| Observable | Paper | Model |
|---|---|---|
| V_th | 0.96 ± 0.16 V | 0.93–0.99 ± 0.15–0.16 V |
| V_hold | 0.20 ± 0.12 V | 0.18 ± 0.02 V |
| Delay at 2 V | within ~30 ns | 33–47 ns |
| t0 after 0.5 / 1 / 2 µs | 0.12 / 0.26 / 0.46 µs | 0.08 / 0.31 / 0.52 µs (400-pulse medians) |
| ON current after switching → at 2 µs | ~1.3 → ~2.0 µA | 1.19 → 1.82 µA |
| OU θ refit (not fitted) | 0.55 | 0.52–0.62 |
| Endurance waveform S5 (not fitted) | clean HRS/LRS | 99 % SET, 87 % reset by read end |

## 4. Step 1c: fixing the endurance mismatch
- **Before:** only 47 % of the S5 cycles returned to HRS.
- **Diagnosis:**
  - Without cycle-to-cycle noise, 95 % reset. The failures came from noise on the neck barrier (σ = 0.06 eV).
  - That noise multiplies the dissolution time by exp(±σ/kT) ≈ 10×, so slow cycles cannot reset within 7 µs.
- **Neck cap scan:**
  - The cap alone helped little: 51 % → 60 % at m_max = 6.
  - The cap with no neck-barrier noise gave 93–95 %.
  - m_max = 6 also matches the 2 µs relaxation and predicts saturation beyond 2 µs. It corresponds to a ≈0.7 nm-wide contact, a geometric limit of the channel.
- **Conclusion (useful physics):** one filament with barrier noise cannot give both the broad V_hold spread (0.12 V) and clean endurance. The V_hold spread probably comes from which filament or weak spot switches in each cycle (spatial variation), not from one filament's barrier (temporal variation). A multi-filament model is the natural next refinement.

## 5. Numerical correctness (audit)
- **Basin bug, found and fixed:** the equilibrated-basin shortcut could hide an ON/OFF crossing inside a basin, so the measured switching time snapped to the end of the segment. Basins are now never allowed to span the threshold when events are recorded. After the fix, exact mean first-passage = SSA to 2.4 %.
- **Broad relaxation distribution:** at 0.5 µs, p25 = 0.02 µs and p75 = 0.26 µs, because late switching leaves almost no neck. Medians need ~400 pulses; 100-pulse medians scatter ~2×.
- **Audit result:** the 0.5 µs relaxation is under-predicted by 1.5× (0.079 vs 0.12 µs). It fails the 1.5× tolerance narrowly and is kept as a known misfit.

## 6. Assumptions and open questions
- **Confirmed from SI:** pulse amplitude 2 V (S4c); pulse circuit uses a series resistor (S4a).
- **Assumed:** DC sweep 10 mV, 10 ms/step; R_th = 10⁷ K/W per atom; one weak spot.
- **Measurement question:** the S4c relaxation is a current decay recorded at 0 V input, so it must be an electromotive (nanobattery, Valov 2013) or capacitive current. The model maps it to filament dissolution. The device RC is ≈0.3 µs, the same order, so this needs checking with the authors.
- **Known misfits:**
  - V_hold spread too narrow (section 4)
  - t0 at 0.5 µs 1.5× low
  - delay 10–50 % above "within 30 ns"
  - 13 % of S5 cycles not reset
- **Cryogenic:** pure Arrhenius hopping freezes at 4 K. Field-driven and tunnelling-assisted ion motion are needed before any 4 K claim (see MoS₂ doc, panel e).

## 7. Role in the project
- Supplies filament current I(t), gap and neck size for the Biot–Savart sensing module.
- Supplies switching statistics and flicker under bias for the qubit-noise module.
- Pulse-history-dependent memory (the neck) is the mechanism that sets how stable a held gate voltage is.
