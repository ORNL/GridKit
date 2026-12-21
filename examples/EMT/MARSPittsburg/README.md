# Pittsburg MMC faults

[Case data and assumptions](../../../cases/EMT/MARSPittsburg/README.md)
cover the six-arm model and reduced grid. All studies use adaptive IDA
with `rel_tol = 1e-3` and 100 µs output. The [individual-cell run](MARSPittsburg.Cells.solver.json)
covers 20 ms. The [cell voltages](figures/MARSPittsburg.Cells.png)
span 1,323–1,690 V. The storage cells are still discharging their
capacitors into the batteries at the end of the window. Long-term
balancing under simultaneous PV generation and charging remains unverified.

## Reference comparisons

The orange traces are digitized from [ORNL Figures 16–17](https://info.ornl.gov/sites/publications/Files/Pub188750.pdf).
The fault runs group identical cells. Shading marks the 250 ms command.
The table gives GridKit and paper means over 170–230 ms after fault onset.

| Fault and traces | Voltage (kV) | Active (MW) | Reactive (Mvar) |
| --- | ---: | ---: | ---: |
| [Three-phase](figures/MARSPittsburg.ThreePhaseFault.png) | [146.5 / 145.3](figures/MARSPittsburg.ThreePhaseFault.paper.v.png) | [100.0 / 77.2](figures/MARSPittsburg.ThreePhaseFault.paper.p.png) | [16.5 / 4.1](figures/MARSPittsburg.ThreePhaseFault.paper.q.png) |
| [Three-phase, VSG](figures/MARSPittsburg.ThreePhaseFault.VSG.png) | [164.7 / 169.7](figures/MARSPittsburg.ThreePhaseFault.VSG.paper.v.png) | [100.0 / 88.7](figures/MARSPittsburg.ThreePhaseFault.VSG.paper.p.png) | [228.5 / 234.7](figures/MARSPittsburg.ThreePhaseFault.VSG.paper.q.png) |
| [A–B](figures/MARSPittsburg.LineToLineFault.png) | [206.3 / 205.9](figures/MARSPittsburg.LineToLineFault.paper.v.png) | [99.6 / 93.0](figures/MARSPittsburg.LineToLineFault.paper.p.png) | [16.3 / 15.1](figures/MARSPittsburg.LineToLineFault.paper.q.png) |
| [A–B, VSG](figures/MARSPittsburg.LineToLineFault.VSG.png) | [210.1 / 216.1](figures/MARSPittsburg.LineToLineFault.VSG.paper.v.png) | [99.1 / 97.6](figures/MARSPittsburg.LineToLineFault.VSG.paper.p.png) | [63.8 / 129.0](figures/MARSPittsburg.LineToLineFault.VSG.paper.q.png) |

The new controller can sustain the 100 MW order through the three-phase
fault at the assumed 400 MVA current limit. The published power falls.
The separate [three-phase](figures/MARSPittsburg.ThreePhaseFault.phasor.v.png)
and [A–B](figures/MARSPittsburg.LineToLineFault.phasor.v.png) checks use the
same network with a balanced positive-sequence current injection at the
specified P and Q and the PMU half-cycle filter.

The switch opens at current zero. After the 3.75 s release, phases
A/B/C open at 3.758042/3.755150/3.752459 s without support and
3.758063/3.755190/3.752492 s with support. After the 8.25 s A–B
release, contact A opens at 8.256508 and 8.256538 s respectively.

![Three-phase fault with VSG](figures/MARSPittsburg.ThreePhaseFault.VSG.png)
