# Data

`raw/` holds measured or digitised data exactly as received (not tracked by git; share large files separately).
`processed/` holds cleaned data in the shared format below.

## Shared format (one HDF5 file per device)

| Group / field | Content | Units |
|---|---|---|
| `meta/device_id` | Unique ID, e.g. `CAM-MoS2-A03-r12c40` | – |
| `meta/stack` | Layer stack, e.g. `Ag/MoS2/Au` | – |
| `meta/thickness_nm`, `meta/area_um2` | Switching-layer thickness, device area | nm, µm² |
| `meta/source` | Who measured it, or the paper and figure it was digitised from | – |
| `meta/temperature_K` | Measurement temperature | K |
| `iv/{cycle}` | Voltage and current per sweep | V, A |
| `iv/compliance_A` | Compliance current | A |
| `pulses/` | Pulse amplitude, width, outcome (switched or not) | V, s, bool |
| `rtn/{trace}` | Resistance or current time series at a fixed read voltage | s, Ω or A |
| `retention/` | Resistance vs time after programming | s, Ω |

Always record the compliance current: for Cambridge MoS2 devices it decides whether switching is volatile or non-volatile (Chen et al., InfoMat 2025).

## First data to add
- Song et al. 2025 (Nat. Commun.): open switching data on Figshare, doi:10.6084/m9.figshare.28879031
- Song et al. 2024 (Adv. Electron. Mater.), Fig. 1–2: Vth/Vhold statistics (digitise)
- Chen et al. 2025 (InfoMat): array statistics and compliance-current retention (digitise)
