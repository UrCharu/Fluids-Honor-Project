# Fluids-Honor-Project
# ME 2250 Honors Project: Scanning Flow Cell Simulator

## Python version and packages

- Python 3.14
- `numpy`, `matplotlib` (`math`, `itertools` and `dataclasses` are built in)

## How to run

```
pip install numpy matplotlib
python Fa_2026_ME2250_HonorsPrjt.py
```

The simulator asks for each input in the terminal, with units in every prompt. Choose the upstream (A or B) and downstream (A or B) configuration when prompted.

## Baseline input set

| Input | Value | Units | Source |
|---|---|---|---|
| Inlet flow rate | 1 | mm^3/s | Assumed geometry/flow input |
| Inlet pressure | 0 | Pa | Assumed geometry/flow input |
| Inlet ion concentration | 1 | mol/mm^3 | Assumed geometry/flow input |
| Inlet tube diameter | 10 | mm | Assumed geometry/flow input |
| Tube incline angle | .5236 | rad | Assumed geometry/flow input |
| Tube length | 115.5 | mm | Assumed geometry/flow input |
| Outlet flow rate | .5 | mm^3/s | Assumed geometry/flow input |
| Outlet pressure | 0 | Pa | Assumed geometry/flow input |
| Outlet ion concentration | .5 | mol/mm^3 | Assumed geometry/flow input |
| Leakage (opening) diameter, Do | 2.38 | mm | Handout, Sec. 7 |
| Initial reservoir volume | 1000 | mm^3 | Assumed geometry/flow input |
| Density | 1.03 | mg/mm^3 (= 1030 kg/m^3) | Handout, 1 M HNO3 at room temperature |
| Dynamic viscosity | 1.0e-3 | Pa s | Handout |
| Surface tension | 0.070 | mN/mm (= N/m) | Handout |
| Pump pressure rise | 10000 | Pa | Assumed pump property |
| Pump amplitude | 10000 | Pa | Assumed pump property |
| Pump frequency | 3.14 | Hz | Assumed pump property |
| Pump phase | 0 | rad | Assumed pump property |
| Simulation duration | 100 | s | Test time |
| Limit contact angles | 70 (air entry), 120 (leakage) | deg | Handout, Sec. 7 (built into the code) |
| Hydraulic compliance, Ch | 1e-12 | m^3/Pa | Handout, Sec. 5.1 (built into the code) |
| Electrode source rate | 0 | mol/s | Passive tracer (handout, Sec. 3) |
| Atmospheric pressure, P_atm | 103.1 | kPa | Assumed (built into the code) |
| Gas temperature, T | 273 | K | Assumed, Upstream B (built into the code) |
| Universal gas constant, R | 8.314 | J/(mol K) | Physical constant, Upstream B (built into the code) |

## Reproducing each plot

Run with the baseline inputs. Plot windows open in this order; close each to continue. Each of the plots tested are in the file. They are named: "Concentration of ions.png", "Downstream pressure distributions.png", "Lifting sequence Capillary Pressure (Pa) vs time (s).png", "Pressure Capillary #1.png", and "Upstream pressure distributions.png". 

1. **Downstream and upstream pressure distributions:** shown after the hydraulic inputs and configuration are entered.
2. **Species concentration (step test):** shown after entering the electrode source rate (0 for baseline). The step is 0 to the inlet concentration at t = 0; the residence time tau is printed.
3. **Operating window (normal operation):** shown after entering the supply and withdrawal flow amplitudes and the withdrawal phase. For the Downstream B mismatch case, enter an inlet flow slightly different from the outlet flow and a withdrawal phase different from the supply phase.
4. **Operating window (lifting sequence):** shown after entering the withdrawal flow before lift and the five sequence times (supply stop, withdrawal end, lift, reseal, restart, in that order).
