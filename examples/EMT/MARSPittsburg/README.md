# Pittsburg transmission faults

The [reduced MARS case](../../../cases/EMT/MARSPittsburg/README.md)
starts at 100 MW. Shading marks the 250 ms fault command. Each affected
contact opens at its next current zero.

Adaptive IDA uses `rel_tol = 1e-3` with 10 µs monitor output. Positive
inductor current supplies the DC link from storage. The left column
averages DC quantities over each 100 µs carrier period. The right
column shows individual samples around fault onset.

## Three-phase fault

![Terminal voltage, plant power and DC–DC switching during the three-phase fault](figures/MARSPittsburg.ThreePhaseFault.png)

## A–B fault

![Terminal voltage, plant power and DC–DC switching during the A–B fault](figures/MARSPittsburg.LineToLineFault.png)
