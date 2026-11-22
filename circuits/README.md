# Circuit models (Step 5)

Verilog-A compact models go here, one file per device, e.g. `filament_4K.va`, `fefet_4K.va`.

## Tool chain
1. **OpenVAF** compiles Verilog-A into an `.osdi` file. It is a separate download (a single program, not a Python package): get it from the OpenVAF project page and put it on your PATH.
2. **ngspice** (version 39 or later) loads the `.osdi` file. It is installed by `environment.yml` through conda-forge; if conda cannot find it for your system, install ngspice from its official website instead.

```
openvaf filament_4K.va            # -> filament_4K.osdi
ngspice test_filament.cir         # netlist that loads it with: pre_osdi filament_4K.osdi
```

## Starting points
- JART VCM (Jülich) and the Stanford-PKU RRAM model: open Verilog-A filament models for oxides; reuse their structure.
- Song et al. 2024 used a modified Verilog-A threshold-switching model without stochasticity; ours adds it.
