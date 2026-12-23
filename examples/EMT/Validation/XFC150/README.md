# Fast charging on IEEE 118

At 100 ms, 15 of the [150 chargers](../../../../cases/EMT/XFC150/README.md)
reduce their power orders by one third. The location and order change
are estimates. PSCAD switches all chargers at a 1 µs integration step.
The plots use the 34.5 kV feeder at bus 97 from 50 to 200 ms at 50 µs
intervals.

| GridKit solver | PSCAD project | Phase A current | Active power |
| --- | --- | --- | --- |
| [Individual, continuous duty, π](XFC150.PowerStep.solver.json) | [π](reference/XFC150_PowerStep_Pi.pscx) | [A](figures/XFC150.PowerStep.ia.png) | [MW](figures/XFC150.PowerStep.p.png) |
| [Grouped, switched, π](XFC150.Switched.solver.json) | [π](reference/XFC150_PowerStep_Pi.pscx) | [A](figures/XFC150.Switched.ia.png) | [MW](figures/XFC150.Switched.p.png) |
| [Grouped, switched, local Bergeron](XFC150.Bergeron.solver.json) | [Bergeron](reference/XFC150_PowerStep.pscx) | [A](figures/XFC150.Bergeron.ia.png) | [MW](figures/XFC150.Bergeron.p.png) |

The grouped runs use one representative charger per feeder. The local
Bergeron case models propagation on 80–97 and 97–96. PSCAD uses Bergeron
lines on all 172 branches in that comparison. Active power RMSE ranges
from 0.098 to 0.102 MW across the three runs.

![Feeder power with local Bergeron lines](figures/XFC150.Bergeron.p.png)
