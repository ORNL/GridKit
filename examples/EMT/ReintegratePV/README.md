# PV inverter

The [PV case](../../../cases/EMT/ReintegratePV/README.md) starts under
load. [Adaptive IDA](ReintegratePV.solver.json) uses `rel_tol = 1e-3`
and writes samples every 10 µs for 3 s.

## Reference comparisons

Orange traces are estimates digitized from [Marthi et al., Fig. 3](https://doi.org/10.1109/PESGM52009.2025.11225390).
The DC comparisons start at 0.1 s and use 10 ms means to resolve the trend
in the printed curves. The paper's inductor current rises toward 1.3 kA.
GridKit starts near that value with constant irradiance and boost duty.

| Published signal | GridKit and reference |
| --- | --- |
| Boost inductor, Fig. 3a | [Current](figures/ReintegratePV.paper.i.png) |
| DC link, Fig. 3b | [Voltage](figures/ReintegratePV.paper.vdc.png) |
| Inverter current before the LCL filter, Fig. 3c | [Phase A](figures/ReintegratePV.paper.ia.png) · [Phase B](figures/ReintegratePV.paper.ib.png) · [Phase C](figures/ReintegratePV.paper.ic.png) |

![Phase A inverter current in the final six cycles](figures/ReintegratePV.paper.ia.png)
