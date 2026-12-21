# Fast charging

The [XFC15 case](../../../cases/EMT/XFC15/README.md) represents each
charger by its AC current injection. Consumption is positive in the power
plots. The phase currents for charger 1A are positive into the bus.

The left panels compare GridKit's 1 µs fixed steps with adaptive steps at
`rel_tol` of `1e-3`, sampled every 100 µs. To run adaptively, omit
`dt_fixed` and the comparison settings (`reference_file` and
`error_tolerance`). The phase waveforms on the right use a separate
adaptive run with `dt_monitor` set to `5e-6`.

## Power step at ten chargers

![Main feeder and charger response at 0.1 s](figures/XFC15.POCStep.png)

## Power step at all fifteen chargers

![Main feeder and charger response at 0.2 s](figures/XFC15.PowerStep.png)

## Supply voltage step

![Main feeder and charger response to a voltage sag](figures/XFC15.VoltageStep.png)
