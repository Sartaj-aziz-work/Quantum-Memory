# Roadmap: which module answers which gap

Gaps are numbered as in "Final Research Scope: Filament vs Domain Memories for Qubit Control".

| Gap | Module | Status | Next step |
|---|---|---|---|
| 1. No stochastic 2D-memristor model | `devices/ecm.py` | hBN (Song 2024 + SI) and MoS₂ (Chen 2025) calibrated with one shared physics model; audit 16/18 (docs/models/) | Multi-filament version for V_hold/RESET spread; MoS₂ SI retention data; cryogenic ion transport (field-driven/tunnelling) |
| 2. No fast grain → threshold → noise model | `devices/domain.py` | Multi-grain NLS skeleton (placeholder parameters) | Calibrate Ea spread and window to HZO data; check against FerroX |
| 3. No sensing design rules for vertical filaments | `fields/`, `sensors/` | Biot–Savart filament + leads; shot-noise SNR | Add finite-element current spreading and Joule heating (scikit-fem); full lock-in model |
| 4. 3D inversion non-unique | `inverse/fit.py` | Least-squares fit of (x0, y0, I) with errors | Bayesian version with emcee; sweep stand-off and noise |
| 5. No self-heating cryogenic model | `devices/` + `circuits/` | Not started | T_fil = T0 + R_th·P; metal–insulator transition; export Verilog-A |
| 6. Noise never converted to qubit decoherence | `qubit/noise.py` | RTN, Gaussian T2*, trace simulation, budget helper | Cite a lever arm; run filament vs domain budget |
| 7–8. Experiments | – | With Cambridge | Measurement recipe from Steps 3 and 5 |

## Rules for new code
- One function, one job; physical units in SI and in the docstring.
- A test for each new model (`tests/`), including one known analytical limit.
- A literature number goes in `constants.py` with its source.
