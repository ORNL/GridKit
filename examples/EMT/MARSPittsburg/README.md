# Pittsburg transmission faults

The [reduced MARS case](../../../cases/EMT/MARSPittsburg/README.md) starts
at 100 MW. Shading marks the 250 ms fault command. Each switched phase
opens at its next current zero, visible in the bottom right panel.

The left panels compare GridKit's 10 µs fixed steps with adaptive steps at
`rel_tol` of `1e-3`, sampled every 500 µs. To run adaptively, omit
`dt_fixed` and the comparison settings (`reference_file` and
`error_tolerance`). The phase waveforms on the right use a separate
adaptive run with `dt_monitor` set to `1e-5` to resolve the oscillations
after opening.

## Three-phase fault

![Terminal voltage, power and phase currents during the three-phase fault](figures/MARSPittsburg.ThreePhaseFault.png)

## A–B fault

![Terminal voltage, power and phase currents during the A–B fault](figures/MARSPittsburg.LineToLineFault.png)
