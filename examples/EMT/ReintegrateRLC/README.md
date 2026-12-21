# Battery energization

The [RLC case](../../../cases/EMT/ReintegrateRLC/README.md) connects the
battery at 10 ms. The plots start at closing. The left column shows 500 ms
of the oscillatory response and the right column shows the first 100 ms
of charging in the second branch.

The plots compare adaptive IDA at `rel_tol = 1e-3` with the analytical
circuit solution. The three intervals set the monitor cadence. The
validation allows 3% total relative error over the sampled voltages and
currents, including accumulated phase error over 0.5 s.

![Capacitor voltages at 100 µs, 1 ms and 10 ms](figures/ReintegrateRLC.voltages.png)
