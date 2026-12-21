# Pittsburg transmission faults

The [reduced MARS case](../../../cases/EMT/MARSPittsburg/README.md)
starts at 100 MW and 16.5 Mvar. Shading marks the 250 ms fault command.
Each affected contact opens at its next current zero.

Adaptive IDA uses `rel_tol = 1e-3` with 10 µs monitor output. The left column
shows terminal measurements. The right column shows DC–DC switching
around fault onset. Positive current supplies the link from storage.

## Reference comparisons

The published curves come from the **without VSG support** traces in
ORNL/TM-2022/2572. The initial reactive power is estimated from both curves.
The phasor checkpoints use the same pre-fault power and active-current
priority as the EMT case.

| Fault | Published curves | Phasor solution |
| --- | --- | --- |
| Three-phase, Fig. 16 | [Voltage](figures/MARSPittsburg.ThreePhaseFault.paper.v.png) · [Active power](figures/MARSPittsburg.ThreePhaseFault.paper.p.png) · [Reactive power](figures/MARSPittsburg.ThreePhaseFault.paper.q.png) | [Voltage](figures/MARSPittsburg.ThreePhaseFault.phasor.v.png) |
| A–B, Fig. 17 | [Voltage](figures/MARSPittsburg.LineToLineFault.paper.v.png) · [Active power](figures/MARSPittsburg.LineToLineFault.paper.p.png) · [Reactive power](figures/MARSPittsburg.LineToLineFault.paper.q.png) | [Voltage](figures/MARSPittsburg.LineToLineFault.phasor.v.png) |

## Three-phase fault

From 3.67 to 3.73 s, GridKit supplies 76.3 MW and nearly zero reactive
power. Figure 16 shows approximately 77 MW and 4 Mvar.

![Terminal voltage, plant power and DC–DC switching during the three-phase fault](figures/MARSPittsburg.ThreePhaseFault.png)

## A–B fault

From 8.17 to 8.23 s, terminal voltage averages 206 kV in both traces.
Active power averages 99.5 MW in GridKit and about 93 MW in Figure 17.

![Terminal voltage, plant power and DC–DC switching during the A–B fault](figures/MARSPittsburg.LineToLineFault.png)
