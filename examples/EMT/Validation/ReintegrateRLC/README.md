# Battery energization

The [RLC circuit](../../../../cases/EMT/ReintegrateRLC/README.md)
closes at 10 ms. Each EMTDC step matches a GridKit monitor interval.
The figures use all common samples strictly after closing through 510 ms.
The 12 mF voltage RMSE rises from 0.059 V to 1.34 V as the EMTDC step
increases. GridKit integrates adaptively in all three runs.

| GridKit solver | PSCAD project | Capacitor voltage | Battery and 4.5 mH currents | Parallel inductor currents |
| --- | --- | --- | --- | --- |
| [100 µs](ReintegrateRLC.100us.solver.json) | [100 µs](reference/ReintegrateRLC_100us.pscx) | [12 mF](figures/ReintegrateRLC.100us.v1.png) · [10 mF](figures/ReintegrateRLC.100us.v2.png) | [Battery](figures/ReintegrateRLC.100us.battery.png) · [4.5 mH](figures/ReintegrateRLC.100us.i21.png) | [9.6 mH](figures/ReintegrateRLC.100us.i43a.png) · [3.6 mH](figures/ReintegrateRLC.100us.i43b.png) · [100 mH](figures/ReintegrateRLC.100us.i43c.png) |
| [1 ms](ReintegrateRLC.1ms.solver.json) | [1 ms](reference/ReintegrateRLC_1ms.pscx) | [12 mF](figures/ReintegrateRLC.1ms.v1.png) · [10 mF](figures/ReintegrateRLC.1ms.v2.png) | [Battery](figures/ReintegrateRLC.1ms.battery.png) · [4.5 mH](figures/ReintegrateRLC.1ms.i21.png) | [9.6 mH](figures/ReintegrateRLC.1ms.i43a.png) · [3.6 mH](figures/ReintegrateRLC.1ms.i43b.png) · [100 mH](figures/ReintegrateRLC.1ms.i43c.png) |
| [10 ms](ReintegrateRLC.10ms.solver.json) | [10 ms](reference/ReintegrateRLC_10ms.pscx) | [12 mF](figures/ReintegrateRLC.10ms.v1.png) · [10 mF](figures/ReintegrateRLC.10ms.v2.png) | [Battery](figures/ReintegrateRLC.10ms.battery.png) · [4.5 mH](figures/ReintegrateRLC.10ms.i21.png) | [9.6 mH](figures/ReintegrateRLC.10ms.i43a.png) · [3.6 mH](figures/ReintegrateRLC.10ms.i43b.png) · [100 mH](figures/ReintegrateRLC.10ms.i43c.png) |

The three automated checks use independent matrix exponential solutions
in [reference](reference/) with a 3% bound on the total relative error.

![12 mF capacitor voltage at 100 µs](figures/ReintegrateRLC.100us.v1.png)
