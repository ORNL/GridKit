# Fast charging

The [XFC15 case](../../../cases/EMT/XFC15/README.md) uses adaptive IDA
with `rel_tol = 1e-3` and 10 µs monitor output. The right column shows
charger 1A around the command. Consumption is positive in the power
plots. Phase currents are positive toward the AC bus.

## Power step at ten chargers

![Main feeder and charger response at 0.1 s](figures/XFC15.POCStep.png)

## Power step at all fifteen chargers

![Main feeder and charger response at 0.2 s](figures/XFC15.PowerStep.png)

## Supply voltage step

![Main feeder and charger response to a voltage sag](figures/XFC15.VoltageStep.png)
