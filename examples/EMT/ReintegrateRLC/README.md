# Battery energization

The [RLC case](../../../cases/EMT/ReintegrateRLC/README.md) connects the
battery at 10 ms. The plots start at closing. The left column shows 500 ms
of the oscillatory response and the right column shows the first 100 ms
of charging in the second branch.

Both curves come from GridKit with `max_order` set to 1 and `rel_tol` set
to `1e-3`. The solid curves use the fixed steps in the solver files. The
dashed curves use adaptive steps with the same output intervals. To run
adaptively, omit `dt_fixed` and the fixed-step check (`reference_file` and
`error_tolerance`).

![Capacitor voltages at 100 µs, 1 ms and 10 ms](figures/ReintegrateRLC.voltages.png)
