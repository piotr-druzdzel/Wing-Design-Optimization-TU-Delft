# Recorded evaluations of the original tools

The design problem of this repository was first solved with two tools of TU Delft: the
quasi-three-dimensional aerodynamic solver Q3D and the wing-weight estimator EMWET. Their
inputs and outputs were logged during that work. The logs are kept here, in a tidy form, as
an independent reference for the open models; the tools themselves are not part of this
repository.

## `original_tool_evaluations.csv`

One row per evaluation, 1,563 rows, in the order they were made.

| Columns | Meaning |
| :--- | :--- |
| `evaluation` | running number |
| `root_chord`, `tip_le_x`, `tip_te_x`, `semi_span` | planform [m] |
| `root_upper_1` ... `tip_lower_6` | CST coefficients of the root, kink and tip airfoil (6 upper + 6 lower each) |
| `twist_root`, `twist_kink`, `twist_tip` | twist [deg] |
| `mtow`, `fuel` | take-off mass and fuel mass the tools were given [kg] |
| `lift_to_drag_q3d` | lift-to-drag ratio of the aircraft in cruise from Q3D; empty where the solver did not return a result (196 rows) |
| `wing_mass_emwet` | wing mass from EMWET [kg]; empty in one row |

Most rows repeat an earlier row or differ from one in a single variable; 139 rows are
distinct designs in the sense of `wingmdo.experiments.distinct_designs`, 54 of them with
a result from Q3D.

## `emwet_case/`

The one complete EMWET sizing on record: the design (`design.json`, the 46 values of the
design vector), the lift distribution in the 2.5 g pull-up it was given (`loads.txt`) and
the sized wing box (`sizing.txt`: panel and spar-web thicknesses along the span, and the
wing mass in the header).
