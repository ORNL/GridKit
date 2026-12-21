# Fast charging on the IEEE 9-bus grid

The [300-charger case](../../../cases/EMT/XFC300/README.md) starts under
load. All runs use adaptive IDA at `rel_tol = 1e-3` with 10 µs output.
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

The longer runs below retain their original order-five limit. Treat
their high-frequency content cautiously. From 2 ms to the end of the
first cycle, fitting a 60 Hz sinusoid to each phase at `ds15` gives
14.57 kV RMS residual across phases in the saved steady-state run and
0.044 kV in the order-two check. The check covers the pre-event interval
only. It does not establish convergence during the fault.

## Reference comparisons

The [power step](XFC300.PowerStep.solver.json) halves all 90 battery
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

The 0.5 ms means attenuate substantial high-frequency voltage ripple.
From 110 to 150 ms the mean voltage magnitude is 35.2 kV from the raw
samples and 18.8 kV from the phase means. The monitored DC link drops
to 166 V at 93.6 ms and the upper duty reaches its limit. The fault
response differs materially from Fig. 14.
