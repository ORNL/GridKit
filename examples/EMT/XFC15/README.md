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

### Adaptive IDA at `1e-3` and `1e-5`

These [numerical comparisons](../README.md#reference-comparisons) use
matched 10 µs samples. The inductor current and filter voltage plots
zoom in on switching around the step. Each link gives the RMSE over the
displayed interval.

| Signal | Power step | Voltage step | POC step |
| --- | --- | --- | --- |
| DC link voltage | [19.2 mV](figures/XFC15.PowerStep.vdc.png) | [18 mV](figures/XFC15.VoltageStep.vdc.png) | [16.9 mV](figures/XFC15.POCStep.vdc.png) |
| DC–DC inductor current | [47.1 mA](figures/XFC15.PowerStep.i.png) | [62.3 mA](figures/XFC15.VoltageStep.i.png) | [106 mA](figures/XFC15.POCStep.i.png) |
| Upper switch duty | [2.2 × 10⁻⁵](figures/XFC15.PowerStep.duty.png) | [2.11 × 10⁻⁵](figures/XFC15.VoltageStep.duty.png) | [2.11 × 10⁻⁵](figures/XFC15.POCStep.duty.png) |
| Battery power | [47 W](figures/XFC15.PowerStep.pdc.png) | [36.5 W](figures/XFC15.VoltageStep.pdc.png) | [44.3 W](figures/XFC15.POCStep.pdc.png) |
| Active current order | [1.03 × 10⁻⁶ p.u.](figures/XFC15.PowerStep.ip.png) | [9.08 × 10⁻⁷ p.u.](figures/XFC15.VoltageStep.ip.png) | [7.88 × 10⁻⁷ p.u.](figures/XFC15.POCStep.ip.png) |
| Reactive current order | [3.44 × 10⁻⁷ p.u.](figures/XFC15.PowerStep.iq.png) | [2.82 × 10⁻⁷ p.u.](figures/XFC15.VoltageStep.iq.png) | [4.2 × 10⁻⁷ p.u.](figures/XFC15.POCStep.iq.png) |
| AC consumption | [22 W](figures/XFC15.PowerStep.p.png) | [13.7 W](figures/XFC15.VoltageStep.p.png) | [18.8 W](figures/XFC15.POCStep.p.png) |
| Grid reactive power | [9.27 var](figures/XFC15.PowerStep.q.png) | [7.83 var](figures/XFC15.VoltageStep.q.png) | [10.5 var](figures/XFC15.POCStep.q.png) |
| Phase A filter voltage | [18.3 mV](figures/XFC15.PowerStep.vo.png) | [23.7 mV](figures/XFC15.VoltageStep.vo.png) | [38.8 mV](figures/XFC15.POCStep.vo.png) |
| Power into the feeders | [1.07 kW](figures/XFC15.PowerStep.poc.png) | [1.34 kW](figures/XFC15.VoltageStep.poc.png) | [0.999 kW](figures/XFC15.POCStep.poc.png) |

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
