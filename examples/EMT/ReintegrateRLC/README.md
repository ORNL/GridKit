# Battery energization

The [RLC case](../../../cases/EMT/ReintegrateRLC/README.md) connects the
battery at 10 ms. The plots start at closing. The left column shows 500 ms
of the oscillatory response and the right column shows the first 100 ms
of charging in the second branch.

The plots compare adaptive IDA at `rel_tol = 1e-3` with the analytical
circuit solution. The three intervals set the monitor cadence. The
validation allows 3% total relative error over the sampled voltages and
currents, including accumulated phase error over 0.5 s.

## Reference comparisons

### Published implicit Euler results

Each column gives the step used in [Marthi et al., Fig. 5](https://doi.org/10.1109/PESGM52009.2025.11225390).
The Simulink and RE-INTEGRATE curves overlap at the resolution of the
figure. All six [overlays](../README.md#reference-comparisons) use the same
adaptive GridKit run sampled every 100 µs. Time starts at switch closing.

| Signal | 100 µs | 1 ms | 10 ms |
| --- | --- | --- | --- |
| 12 mF capacitor voltage | [100 µs](figures/ReintegrateRLC.100us.paper.v1.png) | [1 ms](figures/ReintegrateRLC.1ms.paper.v1.png) | [10 ms](figures/ReintegrateRLC.10ms.paper.v1.png) |
| 10 mF capacitor voltage | [100 µs](figures/ReintegrateRLC.100us.paper.v2.png) | [1 ms](figures/ReintegrateRLC.1ms.paper.v2.png) | [10 ms](figures/ReintegrateRLC.10ms.paper.v2.png) |

### Analytical circuit solution

Each column gives the GridKit monitor interval. The matrix exponential
gives the reference at each sample. Each voltage link gives the RMSE.

| Signal | 100 µs | 1 ms | 10 ms |
| --- | --- | --- | --- |
| 12 mF capacitor voltage | [63.6 mV](figures/ReintegrateRLC.100us.v1.png) | [45.5 mV](figures/ReintegrateRLC.1ms.v1.png) | [47.2 mV](figures/ReintegrateRLC.10ms.v1.png) |
| 10 mF capacitor voltage | [0.187 mV](figures/ReintegrateRLC.100us.v2.png) | [0.097 mV](figures/ReintegrateRLC.1ms.v2.png) | [0.0867 mV](figures/ReintegrateRLC.10ms.v2.png) |

Currents at 100 µs monitor intervals · [Battery](figures/ReintegrateRLC.100us.battery.png) · [4.5 mH](figures/ReintegrateRLC.100us.i21.png) · [9.6 mH](figures/ReintegrateRLC.100us.i43a.png) · [3.6 mH](figures/ReintegrateRLC.100us.i43b.png) · [100 mH](figures/ReintegrateRLC.100us.i43c.png)

## Voltage overview

![Capacitor voltages at 100 µs, 1 ms and 10 ms](figures/ReintegrateRLC.voltages.png)
