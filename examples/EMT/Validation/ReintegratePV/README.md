# Grid-connected PV inverter

The [PV array](../../../../cases/EMT/ReintegratePV/README.md) feeds a
5 kHz boost leg and a 10 kHz inverter. The [GridKit solver](ReintegratePV.solver.json)
and [PSCAD project](reference/ReintegratePV.pscx) record 3 s at 10 µs
intervals. EMTDC steps at 1 µs. The panel curve and gains are estimates.

The DC quantities use 10 ms means. Over the last 100 ms, the link averages
1,200.1 V in GridKit and 1,199.8 V in PSCAD. AC plots retain individual
samples over the final 40 ms.

| Location | Signals |
| --- | --- |
| DC circuit | [Array voltage](figures/ReintegratePV.vpv.png) · [Boost current](figures/ReintegratePV.boost.png) · [Link voltage](figures/ReintegratePV.vdc.png) |
| Inverter current | [Phase A](figures/ReintegratePV.ia.png) · [Phase B](figures/ReintegratePV.ib.png) · [Phase C](figures/ReintegratePV.ic.png) |
| Filter, phase A | [Capacitor voltage](figures/ReintegratePV.vo.png) · [Grid current](figures/ReintegratePV.ig.png) |

![PV array voltage](figures/ReintegratePV.vpv.png)
