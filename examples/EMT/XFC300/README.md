# Fast charging on the IEEE 9-bus grid

The [300-charger case](../../../cases/EMT/XFC300/README.md) starts under
load. All runs use adaptive IDA at `rel_tol = 1e-3` with 10 µs output
and maximum BDF order two.
The [reference files](reference/) are digitized from
[Debnath and Choi, Figs. 11–14](https://doi.org/10.1109/TPWRS.2022.3212639).
Figure 11 includes a PSCAD baseline. Figures 12–14 report the authors'
advanced or detailed model.

## One-cycle check

Use the [one-cycle solver](XFC300.OneCycle.solver.json) for a short check
with the original switched PWM and maximum adaptive BDF order two.

```bash
../../../build/application/EMT/TransientSimulation ../../../build/examples/EMT/XFC300/XFC300.OneCycle.solver.json
python3 ../plot.py XFC300.OneCycle.csv
```

![Raw feeder voltages and DC link](figures/XFC300.OneCycle.png)

The [grouped solver](XFC300.Grouped.solver.json) uses the same π network
and initial state. Against the full first cycle, its relative RMS
differences at `ds15` are 0.217% for phase A voltage, 0.300% for trunk
current per feeder and 0.020% for charger inductor current. This checks
the parallel scaling before any disturbance.

The saved full-size run with a maximum BDF order of five showed a 14.57 kV
RMS residual from a 60 Hz fit across phases from 2 ms through the first
cycle. The order-two check gives 0.044 kV. The comparisons below use
new grouped runs with resolved PWM.

## Reference comparisons

The [steady run](XFC300.SteadyState.solver.json) and power step use all
six Bergeron lines. The [power step](XFC300.PowerStep.solver.json) halves all 90 battery
power orders at bus 8 at 0.2 s. The plots use 1 ms means from 0.05 s
for charger 1A in the first distribution system at each monitored bus.
Negative inductor current charges the battery.

| Published signal | DC link | Inductor |
| --- | --- | --- |
| [Steady state](XFC300.SteadyState.solver.json), Fig. 11a | [Voltage](figures/XFC300.SteadyState.paper.vdc.png) | [Current](figures/XFC300.SteadyState.paper.i.png) |
| Reduced power at bus 8, Fig. 12a | [Voltage](figures/XFC300.PowerStep.paper.vdc.png) | [Current](figures/XFC300.PowerStep.paper.i.png) |
| Unchanged order at bus 5, Fig. 13a | [Voltage](figures/XFC300.NoChange.paper.vdc.png) | [Current](figures/XFC300.NoChange.paper.i.png) |

![Charging current at bus 8](figures/XFC300.PowerStep.paper.i.png)

## Transmission fault

The [A–B fault](XFC300.LineToLineFault.solver.json) starts at 80 ms.
The printed pre-fault period in Fig. 14 is about 67 ms. GridKit runs
at 60 Hz. To compare magnitudes on the original time axis, use the
three phase values at the 34.5 kV connection of `ds15`. Average each
GridKit phase over the 0.5 ms digitization interval before combining them.
The [voltage](figures/XFC300.LineToLineFault.paper.v.png)
is $\sqrt{v_a^2+v_b^2+v_c^2}$ and the [current](figures/XFC300.LineToLineFault.paper.i.png)
is $\sqrt{(i_a^2+i_b^2+i_c^2)/3}$. These equal line-to-line RMS voltage
and phase RMS current under balanced sinusoidal conditions. The two
plots use the series current in the distribution trunk and its sending-end
voltage.

The all-Bergeron fault stopped at 82.78 ms when the delayed signals
produced closely spaced arrivals. The [fault network](../../../cases/EMT/XFC300/XFC300.Fault.case.json)
retains a π section on 7–8. From 110 to 150 ms the mean raw voltage
magnitude is 18.87 kV. The monitored DC link falls to 161 V at 93.84 ms
and the upper duty saturates. The fault response differs materially
from Fig. 14. The case has no additional low-voltage protection.
