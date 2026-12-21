# Fast charging

The [XFC15 case](../../../cases/EMT/XFC15/README.md) uses adaptive IDA
at `rel_tol = 1e-3` with 10 µs monitor output. The plots show active
power consumption as positive. Negative inductor current charges the battery.

## Reference comparisons

The orange curves below approximate the baseline traces in [Debnath and Choi](https://doi.org/10.1109/TPWRS.2022.3212639).
GridKit starts under load. The comparisons omit startup and use 1 ms means
for charger 1A and 0.5 ms means for the feeder network. Figure 10c compares
inverter power with the terminal PMU. Figure 15b includes the 118-bus grid,
which this case omits.

| Published baseline | Signal |
| --- | --- |
| Power step, Fig. 9a | [DC link voltage](figures/XFC15.PowerStep.paper.vdc.png) · [Inductor current](figures/XFC15.PowerStep.paper.i.png) |
| Voltage step, Fig. 10 | [DC link voltage](figures/XFC15.VoltageStep.paper.vdc.png) · [Inductor current](figures/XFC15.VoltageStep.paper.i.png) · [AC power](figures/XFC15.VoltageStep.paper.p.png) |
| Feeder power step, Fig. 15b | [Power into the feeders](figures/XFC15.POCStep.paper.poc.png) |

## Charger controls

The power step halves the battery power order. The supply voltage step
leaves it unchanged. Both hold the DC voltage reference at 1,200 V and
the reactive power reference at zero. The control traces average one
200 µs bridge carrier period. Current orders use the 15 MVA system base.

![Charger 1A power, duty, DC link voltage, current orders and reactive power](figures/XFC15.Controls.png)

![Three-phase LCL capacitor voltages around the two steps](figures/XFC15.FilterVoltages.png)

## Event responses

The left column shows each response with DC quantities averaged over
the 100 µs DC–DC carrier period. The right column shows individual samples
for charger 1A around the command.

### Power step at ten chargers

Chargers A and B at each station halve their DC power orders. Charger 1C
keeps its original order.

![Feeder power, charging current and DC link response at 0.1 s](figures/XFC15.POCStep.png)

### Power step at all fifteen chargers

![Feeder power, charging current and DC link response at 0.2 s](figures/XFC15.PowerStep.png)

### Supply voltage step

![Feeder power, charging current and DC link response to a voltage sag](figures/XFC15.VoltageStep.png)
