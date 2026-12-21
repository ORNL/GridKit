# Pittsburg transmission faults

The [reduced MARS case](../../../cases/EMT/MARSPittsburg/README.md)
starts at 100 MW. Shading marks the 250 ms fault command. Each affected
contact opens at its next current zero.

The fault runs use adaptive IDA with `rel_tol = 1e-3` and 50 µs monitor
output. The right column shows the common pre-fault operating point from
a 0.1 s adaptive run with 5 µs monitor output to resolve the PWM ripple.

## Three-phase fault

![Terminal voltage, power and phase currents during the three-phase fault](figures/MARSPittsburg.ThreePhaseFault.png)

## A–B fault

![Terminal voltage, power and phase currents during the A–B fault](figures/MARSPittsburg.LineToLineFault.png)
