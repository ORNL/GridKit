# PV inverter

The [PV case](../../../cases/EMT/ReintegratePV/README.md) starts under
load. [Adaptive IDA](ReintegratePV.solver.json) uses `rel_tol = 1e-3`
and writes samples every 10 µs for 3 s.

## Reference comparisons

The primary reference is [Marthi et al., Fig. 3](https://doi.org/10.1109/PESGM52009.2025.11225390).
The [related study by Choi et al.](https://www.osti.gov/servlets/purl/3009488)
adds three independently digitized PSCAD signals. The two studies may
have different settings. The DC plots use 10 ms means from 0.1 s.
AC comparisons retain the printed time axis over the last six cycles.

Over those cycles the array averages 797.5 V, the inductor current
averages 1.303 kA and the link averages 1,200 V. The maximum of the
assumed smooth array power curve occurs at 797.1 V.

| Signal | GridKit and reference |
| --- | --- |
| Boost current, Fig. 3a | [Current](figures/ReintegratePV.paper.i.png) |
| DC link, Fig. 3b | [Voltage](figures/ReintegratePV.paper.vdc.png) |
| Inverter current, Fig. 3c | [Phase A](figures/ReintegratePV.paper.ia.png) · [Phase B](figures/ReintegratePV.paper.ib.png) · [Phase C](figures/ReintegratePV.paper.ic.png) |
| Array voltage, Fig. 4a | [Voltage](figures/ReintegratePV.paper.vpv.png) |
| Filter capacitor voltage, Fig. 5a | [Phase A](figures/ReintegratePV.paper.vo.png) |
| Grid-side current, Fig. 5b | [Phase A](figures/ReintegratePV.paper.ig.png) |

![Boost current during maximum power point tracking](figures/ReintegratePV.paper.i.png)
