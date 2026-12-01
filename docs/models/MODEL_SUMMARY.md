# Ag-filament memristor models (hBN and MoS₂): code, physics and results

Project: quantum-memory · BRAC University Nano-Bio-AI Lab · status as of 29 Nov 2026

Detailed per-device notes: `hbn_compact_model.md`, `mos2_compact_model.md` (same folder).

---

## 1. Why we built these models
- **Project question:** can a 2D memristor hold a qubit gate voltage at cryogenic temperature with less noise than the qubit's intrinsic charge noise?
- **First requirement:** a device model that reproduces real measured devices (switching voltages, speeds, randomness, retention). Noise, magnetic-field (sensing) and 4 K predictions are only credible if built on such a model.
- **Devices modelled (both from Prof. Tawfique Hasan's group, Cambridge):**
  - **hBN:** Ag/hBN/Ag, volatile (self-resetting). L. Song et al., Adv. Electron. Mater. 10, 2300564 (2024), plus its Supporting Information.
  - **MoS₂:** Ag/MoS₂/Au, volatile at low current, non-volatile at high current. J. Chen et al., InfoMat 7, e70000 (2025).
- **Key design choice:** one physics model and one code for both materials. Material differences are parameters plus a few physics terms that are switched off for hBN. This makes the hBN-vs-MoS₂ comparison physically meaningful.

---

## 2. Physical picture (shared by both devices)
- **Electrochemical metallization (ECM):** a positive voltage on the Ag electrode oxidises Ag to Ag⁺. The ions drift through the switching layer and are reduced back to Ag, building a metal filament.
- **One weak spot:** the device is modelled as one dominant filament (a known simplification; see §9).
- **Two-stage state:**
  - **Gap stage:** the filament reaches almost across the film. A small gap remains between its tip and the inert electrode. Ag hops of a = 0.25 nm (≈ Ag–Ag spacing) close or reopen it.
    - Fully dissolved, the gap is the remnant gap x_res; Ag clusters left from earlier cycles stay, so it doesn't reopen to the full film thickness.
    - Connected, the gap is d_close (a sub-nm tunnel gap).
  - **Neck stage:** once connected, current keeps delivering Ag to the contact, so the contact thickens. m = number of atoms in the contact cross-section. Before the gap can reopen, the neck must dissolve.
- **Volatility** is a race between ion deposition (driven by field and current) and dissolution (driven by heat, curvature and reverse field). Volatile vs non-volatile is decided by which barriers are larger and how thick the neck grows.

---

## 3. Equations and the physics behind each

### 3.1 State space
- Single chain of states k = 0 … K:
  - k = 0 … n_hops: gap = d_close + (n_hops − k)·a, neck m = 1
  - k > n_hops: gap = d_close, neck m = 1, 2, 3, …
- Every transition is to a neighbouring state, so the system is a **birth–death Markov chain**. This allows exact simulation and exact first-passage times.

### 3.2 Electrical
- **Tunnelling resistance (quantum transport):** R_gap = R₀·exp(gap/λ)/m
  - R₀ = h/2e² = 12.906 kΩ, the resistance of a single-atom (one quantum channel) contact.
  - λ = ħ/(2√(2mφ)) = 0.098 nm for a 1 eV barrier (Simmons). R grows ×13 per 0.25 nm hop.
  - m atoms act as m parallel tunnelling channels.
- **Leakage:** R_device = R_gap ∥ R_leak. R_leak sets the OFF state (hBN 17.8 GΩ measured; MoS₂ 5×10⁷ Ω assumed).
- **Measurement circuit:** source → series resistor R_s → device, with an optional active current limit I_cc.
  - I = clip(V/(R_device + R_s), ±I_cc); V_dev = I·R_device.
  - The paper's circuits are reproduced: DC sweeps on a parameter analyser use I_cc only; hBN pulse tests use a series resistor (SI Fig. S4a).

### 3.3 Ion kinetics (thermally activated, field-assisted hopping)
- **Field term:** ΔU = α·V_dev/(gap + r_tip) (eV).
  - The electric field tilts the energy landscape, lowering forward barriers and raising backward ones.
  - α (nm) = charge × half-hop distance × local field enhancement at the tip.
  - r_tip: the field at an atomically sharp tip saturates near V/r_tip when the gap closes (sphere–plane geometry). r_tip = 0 gives the plain V/gap law.
- **Gap closing:** r = f·ν₀·exp(−max(Ea − ΔU, 0)/kT)
- **Gap opening:** r = f·ν₀·exp(−max(Eb + ΔU, 0)/kT)
  - ν₀ = 10¹³ Hz (attempt frequency); T is the local temperature.
- **Neck growth (electrochemical deposition):** g = η·max(I, 0)/q·S(V_dev)
  - Faradaic: Ag atoms supplied are proportional to the charge flowing. η = Ag atoms deposited per electron.
  - Only positive current grows the neck (Ag⁺ comes from the Ag anode).
  - S(V) = 1 − exp(−(V − v_dep)/v_w): deposition needs an overpotential (MoS₂ only; S = 1 for hBN).
- **Neck loss (dissolution):** r = f·ν₀·exp(−max(En − e_gt/√m + α_n·V_dev/(gap + r_tip), 0)/kT)
  - En: dissolution barrier of a thick neck.
  - **Gibbs–Thomson term** e_gt/√m: a thin neck is strongly curved, so its atoms have a higher chemical potential and leave more easily. The radius scales as √m. Used for MoS₂ only.
  - α_n: field coupling of neck atoms. Side atoms sit outside the concentrated tip field, so α_n < α. Negative V lowers this barrier (field-driven RESET).
- **Vacancy pathway factor:** f = c + (1 − c)·exp(−ΔE_p/kT) (MoS₂ only).
  - Ions move mainly through S-vacancy-related pathways (fraction c); vacancy-free paths cost ΔE_p more.
  - It multiplies all ion rates, so it speeds forming and dissolution together. This is the switchability–retention trade-off.
- **Joule heating:** T = T₀ + (R_th/m)·|I·V_dev|.
  - R_th = 10⁷ K/W for a one-atom filament; a thicker neck conducts heat away (∝ 1/m).
  - T₀ is the ambient temperature, the hook for cryogenic studies.

### 3.4 Why the observed behaviour emerges (not put in by hand)
- **Abrupt SET:** ΔU grows as the gap shrinks, so once a few hops happen the rest follow (avalanche).
- **Hysteresis (V_th > V_hold):** a closed gap feels a strong field even at low voltage, so it stays ON below the voltage that formed it.
- **Self-reset:** at 0 V the backward rates win.
- **R_on ∝ 1/I_cc:** under a current limit the neck grows until the device voltage falls to ≈ v_dep, so R_on·I_cc ≈ constant (V_C).
- **Volatile → non-volatile with current:** a larger I_cc gives a thicker neck. The Gibbs–Thomson term makes thick necks far more stable (super-linear).

---

## 4. Code structure (`src/qmem/devices/ecm.py`)
| Item | What it does |
|---|---|
| `ECMParams` | Frozen dataclass of all parameters. Every MoS₂-specific term defaults to off, so old hBN results are unchanged. `to_dict` / `from_dict` handle JSON (incl. `i_cc = inf`). |
| `neck_levels()` | Neck sizes in the chain: atom by atom up to 30, then a geometric grid (×1.1) up to m_max |
| `ECMDevice.resistance` / `operating_point` | Tunnelling + leakage resistance; circuit solution with series R and current limit |
| `ECMDevice.rates` | All forward/backward rates for every state at a given voltage (and optional per-segment I_cc) |
| `ECMDevice.run` | Exact stochastic simulation (Gillespie SSA) of a piecewise-constant voltage waveform, with the fast-basin shortcut |
| `ECMDevice.mfpt_down` / `retention` | Exact mean first-passage time to OFF at constant bias (retention up to 10⁶ s and beyond) |
| `dc_sweep` | Unipolar triangular sweep → V_th, V_hold (hBN) |
| `bipolar_sweep` | 0 → +V (limit I_cc,set) → 0 → −V → 0 → V_SET, non-volatile flag, V_RESET (MoS₂) |
| `pulse` / `switching_probability` | Pulse response: delay, relaxation, ON current, neck size, P(switch) |
| `ou_series`, `ou_offsets` | Ornstein–Uhlenbeck cycle-to-cycle variation (Song 2024 form, θ = 0.55) |

| Script | Purpose |
|---|---|
| `scripts/calibrate_hbn.py` | hBN fit (Nelder–Mead) + cycle-to-cycle noise + endurance validation → `data/processed/hbn_params.json` |
| `scripts/calibrate_mos2.py` | MoS₂ fit + noise → `data/processed/mos2_params.json` |
| `scripts/fig_hbn_model.py`, `fig_mos2_model.py` | Validation and prediction figures in `figures/` |
| `scripts/audit_models.py` | 18 quantitative physics/numerics checks (PASS/FAIL) |
| `tests/test_ecm.py` | 33 unit tests (pytest) |

---

## 5. Numerical methods
- **Gillespie SSA (exact):** draw the waiting time from the total rate, pick forward or backward in proportion to the rates. Each run is one realisation of the random device, like one experimental cycle.
- **Fast-basin shortcut:** when neighbouring states exchange more than 200 times within the remaining segment time, that group is locally equilibrated. Use the birth–death stationary distribution and simulate only escapes. This makes 10 ms-per-step DC sweeps cost milliseconds.
- **Threshold split (bug fix):** the audit found that a basin could contain the ON/OFF boundary, so switching times snapped to the end of the segment (50× error). When events are recorded, basins are never allowed to span the threshold.
- **Exact mean first-passage time:** τᵢ = (1 + fᵢ·τᵢ₊₁)/bᵢ (time to step i → i−1, reflecting top). Summing gives retention exactly; it matches the SSA mean within 2.4%.
- **Neck lumping:** a step between grid levels m_j → m_j+1 needs Δm atoms, so its rate is the per-atom rate / Δm (mean-time preserving). Checked against the atom-by-atom chain: retention agrees within 4%.
- **Calibration:** Nelder–Mead with fixed random seeds (common random numbers), so the stochastic cost function is smooth. Log-error cost; inequality targets are penalised only when violated.

---

## 6. hBN (volatile) — what we did and found

### 6.1 Data used
- **Main text:** V_th 0.96 ± 0.16 V, V_hold 0.20 ± 0.12 V (100 sweeps, I_cc = 1 µA); HRS 17.8 GΩ; ON/OFF > 10⁵; OU θ = 0.55.
- **SI Fig. S4:**
  - 2 V pulses through a series resistor (value not given)
  - delay ≲ 30 ns
  - relaxation t₀ = 0.12 / 0.26 / 0.46 µs after 0.5 / 1 / 2 µs pulses
  - ON current rises during the pulse (~1.3 → ~2 µA)
- **SI Fig. S5 (validation only):** 2.2 V/3 µs program, 0 V/1 µs, 0.2 V/6 µs read, clean HRS/LRS over 50,000 cycles.

### 6.2 Process
1. **Step 1, gap-only model.**
   - Matched V_th, delay, a single relaxation time and the ON/OFF ratio.
   - OU θ re-extracted 0.58 (not fitted).
2. **SI check.**
   - Confirmed the 2 V assumption and revealed the series-resistor circuit.
   - **Falsified step 1:** the measured relaxation grows with pulse width, but the model's stayed flat at 0.11 µs.
3. **Step 1b, neck added.**
   - Longer pulse → thicker neck → slower reset; this also explains the rising ON current.
   - First version held the device ON down to 0.03 V, so α_n < α was introduced (side atoms feel a weaker field).
4. **Step 1c, endurance fix.**
   - Only 47% of S5 cycles reset.
   - Diagnosis: without noise, 95% reset. The noise on the neck barrier (σ = 0.06 eV) changed the dissolution time ~10× between cycles.
   - Neck cap alone: 60%. Cap of 6 atoms plus noise moved to Ea/Eb: 87%.

### 6.3 Final parameters
| Ea | Eb | En | α | α_n | d_close | x_res | m_max | η | R_s | σ(Ea), σ(Eb) |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.970 eV | 0.289 eV | 0.366 eV | 0.831 nm | 0.087 nm | 0.390 nm | 2.64 nm (9 hops) | 6 | 3.2×10⁻⁷ | 0.97 MΩ | 0.08, 0.03 eV |

### 6.4 Results
| Observable | Measured | Model |
|---|---|---|
| V_th | 0.96 ± 0.16 V | 0.93 ± 0.15 V |
| V_hold | 0.20 ± 0.12 V | 0.18 ± 0.02 V |
| Delay at 2 V | ≲ 30 ns | 33–47 ns |
| t₀ at 0.5 / 1 / 2 µs | 0.12 / 0.26 / 0.46 µs | 0.08 / 0.25–0.31 / 0.50–0.52 µs |
| ON current, switching → 2 µs | ~1.3 → ~2.0 µA | 1.19 → 1.82 µA |
| OU θ (not fitted) | 0.55 | 0.52–0.62 |
| Endurance S5 (not fitted) | clean | 99% SET, 87% reset |
| Neck at end of 0.5 / 1 / 2 µs pulse | — | 2 / 3 / 5–6 atoms |

### 6.5 Physics learned from hBN
- The neck makes the state **depend on drive history** (pulse length), not just on whether it switched. This sets how stable a held voltage is.
- **A single filament cannot give both the broad V_hold spread and clean endurance.** The spread is likely spatial: different filaments switch in different cycles.
- **Prediction:** relaxation saturates for pulses longer than ~2 µs (neck limited to ~0.7 nm width).

---

## 7. MoS₂ (volatile ↔ non-volatile) — what we did and found

### 7.1 Data used (Chen 2025)
- **1 mA:** non-volatile, retention > 5000 s, SET 0.29 ± 0.10 V, RESET −0.44 ± 0.20 V.
- **0.1 mA:** self-recovering, retention < 2000 s. **0.01 mA:** volatile, SET 0.40 ± 0.19 V.
- **Integrate-and-fire:** recovers within 100 µs at a 0.1 V read.
- **XPS:** Mo:S = 1:1.83, so S-vacancy fraction c = 0.085.
- **BDT vacancy healing:**
  - forming 9 V
  - retention even below 0.01 mA
  - switching lost within ≤ 3 scans
- **Operando TEM (Ran 2025):** Ag filaments from Å to tens of nm, moving along vdW gaps and between flakes, fully dissolved on reverse bias.

### 7.2 Physics reasoning, step by step
1. **Retention must be strongly size-dependent.** Retention changes ~7 decades over 2 decades of current; neck ∝ I_cc alone gives ~2 decades.
   - Literature: Herring/Mullins surface diffusion gives filament lifetime τ ∝ d⁴ (Wang et al., Nat. Commun. 2019).
   - Implemented as Gibbs–Thomson destabilisation, **fixed from theory**: γΩ/r₁ = 1.2 J m⁻² × 1.7×10⁻²⁹ m³ / 0.145 nm = 0.88 eV, × Brønsted factor 0.5 = 0.44 eV.
2. **ON resistance set by compliance.** Ielmini's universal relation is R_on = V_C/I_cc with V_C ≈ 0.2–0.4 V. Implemented as a deposition overpotential, v_dep = 0.25 V.
3. **Bipolar switching.** Growth needs positive current. RESET comes from the reverse field plus Joule heating; the audit puts it at +52 K at RESET, consistent with Chen's "thermally assisted" description.
4. **Two failures that taught physics:**
   - **No SET at all at first.** The estimate ignored backward hops. Rule: SET needs Ea − Eb ≈ 2·ΔU at V_SET, and the hBN fit obeys this too.
   - **A 0.1 V read held a one-atom contact for 10¹⁹ s,** against Chen's < 100 µs. The V/gap field diverges at a 0.1 nm gap. Fix: the tip field saturates, giving r_tip ≈ 2 nm.
5. **Vacancies as ion pathways:** the prefactor c, with c = 0.085 from XPS (not fitted).

### 7.3 Final parameters
| Ea | Eb | En | α | α_n | d_close | r_tip | c | e_gt | v_dep | σ(Ea), σ(En) |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.699 eV | 0.343 eV | 0.921 eV | 2.19 nm | 1.43 nm | 0.104 nm | 2.01 nm | 0.085 | 0.44 eV | 0.25 V | 0.09, 0.16 eV |

### 7.4 Results
| Observable | Measured | Model |
|---|---|---|
| SET @ 1 mA | 0.29 ± 0.10 V | 0.28 ± 0.08 V |
| RESET @ 1 mA | −0.44 ± 0.20 V | −0.44 ± 0.15 V |
| Retention @ 1 mA | > 5000 s | 7.3×10⁴ s (neck 152 atoms, R_on 247 Ω) |
| Retention @ 0.1 mA | < 2000 s | 254 s (neck 16 atoms, R_on 2.35 kΩ) |
| 0.01 mA | volatile | volatile in 87% of sweeps |
| Recovery at 0.1 V read | < 100 µs | 56 µs |
| SET @ 0.01 mA (not fitted) | 0.40 ± 0.19 V | 0.33 ± 0.10 V |
| R_on·I_cc (not fitted) | V_C ≈ 0.2–0.4 V | 0.24–0.25 V |

### 7.5 Predictions (`figures/mos2_model.png`)
- **Volatile/non-volatile boundary ≈ 15 µA;** retention rises ~8 decades from 20 µA to 3 mA.
- **R_on = 0.3 V/I_cc:** compliance current controls filament size (≈ 3.5 nm wide at 1 mA).
- **Vacancy trade-off:** c from 0.085 to 0.001 (BDT-like) gives
  - V_SET 0.29 → 0.38 V
  - retention @ 0.1 mA ×80
  - a 0.01 mA filament goes from volatile to ~2 s

  All three match the direction of Chen's BDT observations.
- **Cooling (Arrhenius only, preliminary):**
  - A room-temperature volatile filament retains ~10³ s at 200 K and is effectively permanent below 150 K.
  - V_SET rises 0.30 → 1.0 V (77 K).
  - So a device that forgets at 300 K could become a cryogenic bias memory.

---

## 8. Audit (`scripts/audit_models.py`): 16/18 pass
- **Passing checks:**
  - no growth at 0 V; correct polarity (negative bias never grows the neck, speeds loss 500×)
  - Kirchhoff/compliance law in both circuits
  - exact MFPT = SSA (2.4%); lumped neck = atom-by-atom (≤ 4%)
  - Joule heating physical (MoS₂ RESET +52 K, hBN pulse +1.3 K)
  - neck cap not limiting (476 of 3000 atoms at 3 mA)
  - R_on·I_cc = 0.235–0.247 V
  - Gibbs–Thomson equals theory
  - all barriers 0.2–1.2 eV (Ag migration range; MoS₂ effective En 0.98 eV vs Ag surface diffusion 0.5–0.7 eV plus binding)
  - BDT: higher SET, longer low-current retention
- **FAIL — hBN 0.5 µs relaxation 1.5× short** (0.079 vs 0.12 µs, 400-pulse median; the distribution is very broad, p25 = 0.02 µs).
- **FAIL (expected) — BDT loss of switching not reproduced.** The model still resets at −0.56 V; Chen attribute the loss to breakdown damage from the 9 V forming step, which is not modelled.

---

## 9. hBN vs MoS₂ in one view
| | hBN | MoS₂ | Physical meaning |
|---|---|---|---|
| Neck dissolution barrier | 0.37 eV | 0.92 eV (+ Gibbs–Thomson) | Ag much more stable in MoS₂: volatile vs non-volatile |
| Gap closing barrier Ea | 0.97 eV | 0.70 eV | MoS₂ switches at lower voltage (vacancy pathways) |
| Field law | V/gap (r_tip = 0) | V/(gap + 2 nm) | MoS₂ closed contact is metallic, so the field saturates |
| Neck size | ≤ 6 atoms (µA) | 1–500 atoms (µA–mA) | Compliance sets filament size |
| Retention | ~0.1–0.5 µs | µs (0.01 mA) to 10⁴–10⁵ s (1 mA) | Size-dependent stability |
| Shared constants | λ, R₀, ν₀, a, η, R_th | same | One physics, two materials |

---

## 10. Assumptions, limitations and open questions
- **Assumed:**
  - DC sweep 10 mV, 10 ms/step (both papers)
  - R_th = 10⁷ K/W per atom
  - MoS₂ R_leak = 5×10⁷ Ω; ΔE_p = 0.3 eV (BDT predictions only)
  - single filament
  - MoS₂ retention at zero bias (read conditions in Chen SI S9 not available)
- **Known misfits:**
  - hBN V_hold spread (0.02 vs 0.12 V)
  - hBN short-pulse relaxation
  - 13% of hBN endurance cycles not reset
  - MoS₂ SET not higher at low current
  - BDT loss of switching
- **Open physics questions (for Cambridge):**
  1. Is the hBN S4c relaxation current (measured at 0 V) a nanobattery or capacitive current? The device RC ≈ 0.3 µs is the same order.
  2. Do S vacancies act as Ag pathways (Chen's reading) or traps (DFT: strong Ag/Au binding at S vacancies, Hus 2021, Fatheema 2025)? The model predicts opposite slopes of retention vs vacancy density, so an annealing series would decide it.
  3. Is V_hold/RESET spread spatial (multi-filament)? Answering this needs raw cycle data.
- **Cryogenic validity:** below ~100 K, ion motion is field-driven and may involve tunnelling. The Arrhenius results are an upper bound on retention and a lower bound on SET voltage.

---

## 11. How to reproduce
```
conda activate qmem
pytest -q                               # 33 tests
python scripts/calibrate_hbn.py         # ~8 min  -> data/processed/hbn_params.json
python scripts/calibrate_mos2.py        # ~5 min  -> data/processed/mos2_params.json
python scripts/fig_hbn_model.py         # figures/hbn_model_validation.png
python scripts/fig_mos2_model.py        # figures/mos2_model.png
python scripts/audit_models.py          # 16/18 expected
```
Both calibration scripts accept `--skip-fit` to rerun only the noise and validation stages.

---

## 12. Next steps
1. **Cryogenic ion transport:** field-driven (non-Arrhenius) and tunnelling-assisted hopping, with Joule heating during SET pulses. This turns §7.5 into a real 4 K answer.
2. **Multi-filament model** (several weak spots per device) for the V_hold/RESET spread.
3. **Validate against Song 2025 open data** (Figshare) and Chen SI (S9, S10, S20).
4. **Couple to the project modules:**
   - filament current I(t) and geometry → Biot–Savart field for quantum sensing
   - switching statistics and flicker under bias → qubit gate-voltage noise
