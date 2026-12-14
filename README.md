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
| Inlet flow rate |  | mm^3/s |  |
| Inlet pressure |  | Pa |  |
| Inlet ion concentration |  | mol/mm^3 |  |
| Inlet tube diameter |  | mm |  |
| Tube incline angle |  | rad |  |
| Tube length |  | mm |  |
| Outlet flow rate |  | mm^3/s |  |
| Outlet pressure |  | Pa |  |
| Outlet ion concentration |  | mol/mm^3 |  |
| Leakage (opening) diameter, Do | 2.38 | mm | Handout, Sec. 7 |
| Initial reservoir volume |  | mm^3 |  |
| Density | 1.03 | mg/mm^3 (= 1030 kg/m^3) | Handout, 1 M HNO3 at room temperature |
| Dynamic viscosity | 1.0e-3 | Pa s | Handout |
| Surface tension | 0.070 | mN/mm (= N/m) | Handout |
| Pump pressure rise |  | Pa |  |
| Pump amplitude |  | Pa |  |
| Pump frequency |  | Hz |  |
| Pump phase |  | rad |  |
| Simulation duration |  | s |  |
| Limit contact angles | 70 (air entry), 120 (leakage) | deg | Handout, Sec. 7 (built into the code) |
| Hydraulic compliance, Ch | 1e-12 | m^3/Pa | Handout, Sec. 5.1 (built into the code) |
| Electrode source rate | 0 | mol/s | Passive tracer (handout, Sec. 3) |
| Atmospheric pressure, P_atm | 103.1 | kPa | Assumed (built into the code) |
| Gas temperature, T | 273 | K | Assumed, Upstream B (built into the code) |
| Universal gas constant, R | 8.314 | J/(mol K) | Physical constant, Upstream B (built into the code) |

## Reproducing each plot

Run with the baseline inputs. Plot windows open in this order; close each to continue.

1. **Downstream and upstream pressure distributions:** shown after the hydraulic inputs and configuration are entered.
2. **Species concentration (step test):** shown after entering the electrode source rate (0 for baseline). The step is 0 to the inlet concentration at t = 0; the residence time tau is printed.
3. **Operating window (normal operation):** shown after entering the supply and withdrawal flow amplitudes and the withdrawal phase. For the Downstream B mismatch case, enter an inlet flow slightly different from the outlet flow and a withdrawal phase different from the supply phase.
4. **Operating window (lifting sequence):** shown after entering the withdrawal flow before lift and the five sequence times (supply stop, withdrawal end, lift, reseal, restart, in that order).
