# Fast charging on IEEE 118

The [case](../../../cases/EMT/XFC150/README.md) replaces ten PQ loads
with 150 chargers. Each run uses adaptive IDA, maximum order two and
`rel_tol = 1e-3`. Monitor intervals are 50 µs for continuous duty and
10 µs for switched PWM.

## Reference comparisons

[Figure 15](https://doi.org/10.1109/TPWRS.2022.3212639) provides the
[baseline traces](reference/XFC150.PowerStep.paper.csv). The feeder
location and order change are estimates. The plots use the 34.5 kV
trunk current and terminal PMU at bus 97 and include the printed startup.
The final column averages the last 60 Hz cycle. The printed trace
averages 9.81 MW over that interval.

| Solver | Phase A current | Active power | Final cycle |
| --- | --- | --- | ---: |
| [150 individual, continuous duty, π](XFC150.PowerStep.solver.json) | [Current](figures/XFC150.PowerStep.paper.i.png) | [Power](figures/XFC150.PowerStep.paper.p.png) | 11.39 MW |
| [Grouped, switched, π](XFC150.Switched.solver.json) | [Current](figures/XFC150.Switched.paper.i.png) | [Power](figures/XFC150.Switched.paper.p.png) | 11.41 MW |
| [Grouped, switched, local Bergeron](XFC150.Bergeron.solver.json) | [Current](figures/XFC150.Bergeron.paper.i.png) | [Power](figures/XFC150.Bergeron.paper.p.png) | 11.40 MW |

The all-Bergeron trial failed during the initial cycle. The local model
uses propagation on both branches incident on bus 97 and retains π
sections elsewhere. Its small change in final-cycle power leaves the
power-order and controller assumptions unresolved.

![Power at the connection point](figures/XFC150.Bergeron.paper.p.png)
