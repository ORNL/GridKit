# Fast charging

The [XFC15 case](../../../cases/EMT/XFC15/README.md) uses adaptive IDA
at `rel_tol = 1e-3` with 10 µs monitor output. Consumption is positive
in the power plots. Negative inductor current charges the battery.

The left column shows the event response with DC quantities averaged
over each 100 µs carrier period. The right column shows individual
samples for charger 1A around the command.

## Power step at ten chargers

![Feeder power, charging current and DC link response at 0.1 s](figures/XFC15.POCStep.png)

## Power step at all fifteen chargers

![Feeder power, charging current and DC link response at 0.2 s](figures/XFC15.PowerStep.png)

## Supply voltage step

![Feeder power, charging current and DC link response to a voltage sag](figures/XFC15.VoltageStep.png)
