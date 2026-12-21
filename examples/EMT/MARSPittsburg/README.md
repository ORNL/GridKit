# Pittsburg transmission faults

The [reduced MARS case](../../../cases/EMT/MARSPittsburg/README.md)
starts at 100 MW. Shading marks the 250 ms fault command. Each affected
contact opens at its next current zero.

Adaptive IDA uses `rel_tol = 1e-3` with 10 µs monitor output. Positive
inductor current supplies the DC link from storage. The left column
averages DC quantities over each 100 µs carrier period. The right
column shows individual samples around fault onset.

## Reference comparisons

The published curves come from the **without VSG support** traces in
ORNL/TM-2022/2572. Before both faults the paper shows about 16 Mvar.
The reduced case starts at zero reactive power. The phasor plots show
only the stored RMS voltage checkpoints in the displayed interval.

| Fault | Published curves | Phasor solution |
| --- | --- | --- |
| Three-phase, Fig. 16 | [Voltage](figures/MARSPittsburg.ThreePhaseFault.paper.v.png) · [Active power](figures/MARSPittsburg.ThreePhaseFault.paper.p.png) · [Reactive power](figures/MARSPittsburg.ThreePhaseFault.paper.q.png) | [Voltage](figures/MARSPittsburg.ThreePhaseFault.phasor.v.png) |
| A–B, Fig. 17 | [Voltage](figures/MARSPittsburg.LineToLineFault.paper.v.png) · [Active power](figures/MARSPittsburg.LineToLineFault.paper.p.png) · [Reactive power](figures/MARSPittsburg.LineToLineFault.paper.q.png) | [Voltage](figures/MARSPittsburg.LineToLineFault.phasor.v.png) |

## Three-phase fault

![Terminal voltage, plant power and DC–DC switching during the three-phase fault](figures/MARSPittsburg.ThreePhaseFault.png)

## A–B fault

![Terminal voltage, plant power and DC–DC switching during the A–B fault](figures/MARSPittsburg.LineToLineFault.png)
