# Fast charging on IEEE 118

The [case](../../../cases/EMT/XFC150/README.md) replaces ten PQ loads
with 150 individual chargers. The [power step](XFC150.PowerStep.solver.json)
uses adaptive IDA, maximum order two, `rel_tol = 1e-3` and 50 µs output.
Carrier ripple is suppressed.

## Reference comparisons

[Figure 15](https://doi.org/10.1109/TPWRS.2022.3212639) provides the
[baseline traces](reference/XFC150.PowerStep.paper.csv). The feeder
location and order change are estimates. The [phase A current](figures/XFC150.PowerStep.paper.i.png)
is the series current on the 34.5 kV trunk at bus 97. The
[active power](figures/XFC150.PowerStep.paper.p.png) uses the terminal PMU.
Both plots retain the original time axis and include the paper's startup.
GridKit starts at 15.24 MW and reaches 11.33 MW at 0.2 s.

![Power at the connection point](figures/XFC150.PowerStep.paper.p.png)
