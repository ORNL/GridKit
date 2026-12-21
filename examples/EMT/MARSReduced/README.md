# MARS reduced model

The [case](../../../cases/EMT/MARSReduced/README.md) runs for 3 s
with adaptive IDA, `rel_tol = 1e-3` and 100 µs output. Both runs export
100.00 MW and approximately zero Mvar over 2–3 s. The mean DC input
increases from 99.99 to 100.17 MW with the tabulated resistances.

## Reference comparisons

[ORNL Figure 6](https://info.ornl.gov/sites/publications/Files/Pub188750.pdf)
shows the reduced model in red. Voltage and current use separate 60 Hz
fits to the printed phase A traces over 2.4–2.6 s. The time origin is
unchanged. DC power uses the readable red trace. AC power uses the
caption values because the line width obscures small variations.

| Solver | Phase A | DC input | AC output |
| --- | --- | --- | --- |
| [Lossless](MARSReduced.solver.json) | [Voltage](figures/MARSReduced.paper.v.png) · [Current](figures/MARSReduced.paper.i.png) | [Power](figures/MARSReduced.paper.pdc.png) | [P](figures/MARSReduced.paper.p.png) · [Q](figures/MARSReduced.paper.q.png) |
| [With losses](MARSReduced.Losses.solver.json) | [Voltage](figures/MARSReduced.Losses.paper.v.png) · [Current](figures/MARSReduced.Losses.paper.i.png) | [Power](figures/MARSReduced.Losses.paper.pdc.png) | [P](figures/MARSReduced.Losses.paper.p.png) · [Q](figures/MARSReduced.Losses.paper.q.png) |

The lossless phase A RMSE is 1.73 kV and 6.01 A. The DC power trace
differs by 10.33 MW RMS. The fixed-voltage power balance produces little
ripple compared with the printed 81–119 MW range.

![DC power and same-scale error](figures/MARSReduced.paper.pdc.png)
