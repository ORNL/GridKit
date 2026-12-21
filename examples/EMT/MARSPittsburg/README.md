# Pittsburg MMC faults

[Case data and assumptions](../../../cases/EMT/MARSPittsburg/README.md)
cover the six-arm model and reduced grid. All studies use adaptive IDA
with `rel_tol = 1e-3` and 100 µs output for the fault and [individual-cell](MARSPittsburg.Cells.solver.json)
runs. The [cell voltages](figures/MARSPittsburg.Cells.png) cover 0.5 s
of simultaneous 32.8 MW PV generation and storage charging. The
[switched supply case](MARSPittsburg.Switched.solver.json) resolves
10 kHz carriers with 10 µs output over 35 ms. The [currents](figures/MARSPittsburg.Switched.png)
use grouped cells. The report's Figure 8 starts at zero DC current with
different resource orders. GridKit starts under load.

The 1,500 monitored capacitor voltages span 1,356–1,734 V. Over the last
0.1 s their mean is 1,593 V. This checks the report's 1,200–2,000 V
range at the chosen orders. The dispatch differs from Figure 14.
Integrating DC, PV and battery inputs less AC output and winding losses
and subtracting the change in stored energy leaves 0.326 MJ, or 0.66%
of the 49.80 MJ AC export. [plot.py](../plot.py) computes this balance
from the monitor samples.

## Reference comparisons

The orange traces are digitized from [ORNL Figures 16–17](https://info.ornl.gov/sites/publications/Files/Pub188750.pdf).
The fault runs group identical cells. Shading marks the 250 ms command.
The table gives GridKit and paper means over 170–230 ms after fault onset.

| Fault and traces | Voltage (kV) | Active (MW) | Reactive (Mvar) |
| --- | ---: | ---: | ---: |
| [Three-phase](figures/MARSPittsburg.ThreePhaseFault.png) | [146.5 / 145.3](figures/MARSPittsburg.ThreePhaseFault.paper.v.png) | [100.0 / 77.2](figures/MARSPittsburg.ThreePhaseFault.paper.p.png) | [16.5 / 4.1](figures/MARSPittsburg.ThreePhaseFault.paper.q.png) |
| [Three-phase, VSG](figures/MARSPittsburg.ThreePhaseFault.VSG.png) | [164.7 / 169.7](figures/MARSPittsburg.ThreePhaseFault.VSG.paper.v.png) | [100.0 / 88.7](figures/MARSPittsburg.ThreePhaseFault.VSG.paper.p.png) | [228.6 / 234.7](figures/MARSPittsburg.ThreePhaseFault.VSG.paper.q.png) |
| [A–B](figures/MARSPittsburg.LineToLineFault.png) | [206.3 / 205.9](figures/MARSPittsburg.LineToLineFault.paper.v.png) | [99.6 / 93.0](figures/MARSPittsburg.LineToLineFault.paper.p.png) | [16.4 / 15.1](figures/MARSPittsburg.LineToLineFault.paper.q.png) |
| [A–B, VSG](figures/MARSPittsburg.LineToLineFault.VSG.png) | [210.0 / 216.1](figures/MARSPittsburg.LineToLineFault.VSG.paper.v.png) | [99.0 / 97.6](figures/MARSPittsburg.LineToLineFault.VSG.paper.p.png) | [63.8 / 129.0](figures/MARSPittsburg.LineToLineFault.VSG.paper.q.png) |

The new controller can sustain the 100 MW order through the three-phase
fault at the assumed 400 MVA current limit. The published power falls.
The separate [three-phase](figures/MARSPittsburg.ThreePhaseFault.phasor.v.png)
and [A–B](figures/MARSPittsburg.LineToLineFault.phasor.v.png) checks use the
same network with a balanced positive-sequence current injection at the
specified P and Q and the PMU half-cycle filter.

The switch opens at current zero. After the 3.75 s release, phases
A/B/C open at 3.758042/3.755156/3.752467 s without support and
3.758079/3.755212/3.752497 s with support. After the 8.25 s A–B
release, contact A opens at 8.256494 and 8.256560 s respectively.

![Three-phase fault with VSG](figures/MARSPittsburg.ThreePhaseFault.VSG.png)
