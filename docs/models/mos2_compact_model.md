# Step 2: Ag/MoS₂ memristor, stochastic compact model

Code: `src/qmem/devices/ecm.py` (same model as hBN) · Calibration: `scripts/calibrate_mos2.py` · Figure: `scripts/fig_mos2_model.py` · Audit: `scripts/audit_models.py` · Tests: `tests/test_ecm.py`

Calibration source: J. Chen et al., "Inkjet-printed reconfigurable and recyclable memristors on paper", InfoMat 7, e70000 (2025), DOI 10.1002/inf2.70000. Ag/MoS₂/Au, 30 printed layers (>500 nm), flakes 2.6 ± 0.8 nm thick, 42 ± 15 nm wide.

## 1. What the data demand
| Observation (Chen 2025) | What the model must contain |
|---|---|
| 1 mA: non-volatile, >5000 s; 0.1 mA: self-recovering, <2000 s; 0.01 mA: volatile | Filament lifetime must rise ~7 decades over 2 decades of compliance current. Neck size ∝ I_cc alone gives only ~2 decades, so stability must depend strongly on size. |
| SET 0.29 ± 0.10 V, RESET −0.44 ± 0.20 V (bipolar) | Field-assisted ion motion both ways; growth only with positive current |
| Mo:S = 1:1.83 (XPS) | S-vacancy fraction c = 0.085 |
| BDT vacancy healing: higher forming voltage, retention even below 0.01 mA, switching lost within ≤3 scans | Vacancies speed both forming and dissolution |
| Integrate-and-fire: recovers within 100 µs at a 0.1 V read | The single-atom contact must not be pinned by a small read bias |

## 2. Physics added to the shared model (all off by default, so hBN is unchanged)
- **Gibbs–Thomson size dependence:** En(m) = En − e_gt/√m. A thin neck has high curvature, so a higher chemical potential, so it dissolves faster.
  - e_gt is fixed from theory, not fitted: γΩ/r₁ = 1.2 J m⁻² × 1.7×10⁻²⁹ m³ / 0.145 nm = 0.88 eV. A Brønsted factor of 0.5 gives e_gt = 0.44 eV.
  - This is the atom-level form of the surface-diffusion lifetime law (τ ∝ d⁴, Wang et al., Nat. Commun. 2019).
- **Deposition overpotential:** growth = η·I/q·[1 − exp(−(V_dev − v_dep)/v_w)].
  - Under a current limit, the neck grows until the device voltage falls to about v_dep, so R_on·I_cc ≈ V_C.
  - This is the "universal" relation R_on = V_C/I_cc with V_C ≈ 0.2–0.4 V (Ielmini, Ambrogio). v_dep = 0.25 V is fixed.
- **Vacancy pathway factor:** every ionic rate is multiplied by f = c + (1 − c)·exp(−ΔE_p/kT). Ions move mostly through vacancy-related pathways (fraction c); vacancy-free paths cost ΔE_p = 0.3 eV more (assumed).
- **Polarity:** neck growth needs positive current (Ag⁺ from the Ag anode). Under negative bias the field lowers the dissolution barrier, and Joule heating adds to it.
- **Joule heating per neck size:** T = T0 + (R_th/m)·P, because a thicker neck conducts heat away.
- **Saturating tip field:** dU = α·V/(gap + r_tip).
  - With r_tip = 0 (hBN) this is the old V/gap law.
  - Without saturation, a 0.1 nm closing gap at 0.1 V gave a 1 eV stabilisation. That pinned a single-atom contact for ~10¹⁹ s, against Chen's measured <100 µs recovery.
  - Physically, the field at an atomic tip saturates near V/r_tip.
- **Numerics:** large necks are grouped on a geometric grid; the audit checks this against the atom-by-atom chain to within 4%. Exact mean first-passage times (`mfpt_down`) give retention up to 10⁶ s and beyond.

## 3. Calibration
Fixed:
- c = 0.085 (from XPS)
- e_gt = 0.44 eV (theory)
- v_dep = 0.25 V (V_C)
- η = 3.2×10⁻⁷, R_th = 10⁷ K/W per atom, ν0 = 10¹³ Hz (taken from hBN)
- n_hops = 8, a = 0.25 nm
- R_leak = 5×10⁷ Ω (assumed, gives ON/OFF ~10⁵)
- Sweep: 10 mV, 10 ms/step

Free (Nelder–Mead, 7 parameters): Ea, α, Eb, En, α_n, d_close, r_tip.

| Parameter | Value |
|---|---|
| Ea / Eb / En | 0.699 / 0.343 / 0.921 eV |
| α / α_n | 2.19 / 1.43 nm |
| d_close / r_tip | 0.104 / 2.01 nm |
| σ(Ea), σ(En) (OU, θ = 0.55) | 0.09, 0.16 eV |

| Observable | Chen 2025 | Model |
|---|---|---|
| SET @1 mA | 0.29 ± 0.10 V | 0.28 ± 0.08 V |
| RESET @1 mA | −0.44 ± 0.20 V | −0.44 ± 0.15 V |
| Retention @1 mA | >5000 s | 7×10⁴ s (median) |
| Retention @0.1 mA | <2000 s | 250 s |
| @0.01 mA | volatile | volatile in 87 % of sweeps |
| Recovery at 0.1 V read | <100 µs | 56 µs |
| SET @0.01 mA (not fitted) | 0.40 ± 0.19 V | 0.33 ± 0.10 V |
| R_on·I_cc (not fitted) | — | 0.24–0.25 V |

## 4. Predictions
- **(b) Volatile → non-volatile boundary at ≈15 µA.** Retention grows ~8 decades from 20 µA to 3 mA.
- **(c) R_on = 0.3 V/I_cc.** The compliance current sets the filament size; at 1 mA the neck is ~150 atoms (≈3.5 nm wide), at 0.1 mA ~16 atoms.
- **(d) Vacancy trade-off.** Lowering c from 0.085 to 0.001 (BDT-like):
  - V_SET rises from 0.29 to 0.38 V.
  - Retention at 0.1 mA rises 250 s → 2×10⁴ s.
  - A 0.01 mA filament goes from volatile to ~2 s.
  - This matches all three BDT directions. Switchability and memory are traded against each other through one parameter.
- **(e) Cooling (Arrhenius only, preliminary).**
  - A filament that is volatile at room temperature retains for 10³ s at 200 K and effectively forever below 150 K.
  - V_SET rises from 0.30 V (300 K) to 1.0 V (77 K).
  - For the qubit-memory question, this means a device that is volatile at room temperature may become a usable non-volatile bias memory at 4 K. SET will need more voltage, or heating.

## 5. Audit (`scripts/audit_models.py`, 17/18 pass)
- **Passing checks:**
  - circuit law; polarity
  - exact MFPT = SSA (2.4 %); lumped vs atom-by-atom neck (4 %)
  - Joule heating at RESET +52 K (physical)
  - neck cap not reached; R_on·I_cc = V_C
  - Gibbs–Thomson equals theory; barriers inside the 0.2–1.2 eV range for Ag migration
  - hBN still calibrated after all code changes
  - BDT: higher SET and longer low-CC retention
- **Expected fail:** BDT devices lose switching within 3 scans. The model still resets at −0.56 V. Chen attribute the loss to breakdown damage from the 9 V forming step, which the model does not include.
- **Bug found and fixed by the audit:** the equilibrated-basin shortcut hid threshold crossings inside a basin, so measured switching times snapped to the segment end (50× error). Basins are now never allowed to span the ON/OFF boundary when events are recorded.

## 6. Open physics questions (good for the Cambridge discussion)
- **Vacancies: pathway or trap?**
  - DFT (Hus 2021 Nat. Nanotechnol.; Fatheema 2025 npj 2D Mater.) shows Ag/Au binding strongly in S vacancies, which would stabilise filaments.
  - Chen's BDT data suggest vacancies speed dissolution.
  - The model encodes the pathway picture. The trap picture predicts the opposite slope in panel (d), so retention vs vacancy density (e.g. by annealing time) would decide it.
- **Read voltage for retention.** Chen's retention read conditions (SI Fig. S9) were not available here. The model gives zero-bias retention; a read bias near v_dep would stabilise the filament.
- **SET vs compliance.** The data show a higher SET at 0.01 mA (0.40 V) than at 1 mA (0.29 V). In the model, SET is set by the remnant gap, which does not depend on the previous compliance. A compliance-dependent remnant (more residual Ag after thick filaments, Ran 2025 operando TEM) would explain it.
- **Cryogenic physics.** Below ~100 K, ion motion is field-driven and may involve tunnelling. The Arrhenius-only panel (e) is an upper bound on retention and a lower bound on SET voltage.

## 7. Assumptions to remove with more data
- R_leak and the ON/OFF definition, from Chen's raw I–V or SI.
- Sweep rate (10 ms/step assumed).
- ΔE_p = 0.3 eV for vacancy-free paths, used only for the BDT predictions.
- One filament per device; real devices may switch different filaments in each cycle. This is likely the source of the broad RESET spread (σ_En = 0.16 eV needed).
