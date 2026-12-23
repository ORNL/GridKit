# Fast charging on IEEE 9

The [network](../../../../cases/EMT/XFC300/README.md) has 20 distribution
systems. PSCAD switches all 300 chargers with a 1 µs step. GridKit
uses individual chargers for one cycle or one switched group per load
bus. Both record at 10 µs.

## First cycle

Both GridKit configurations use π lines and compare with the same
[PSCAD project](reference/XFC300_OneCycle.pscx). The plots show feeder
15 at bus 8 during energization.

| GridKit solver | Phase A | Phase B | Phase C | DC link |
| --- | --- | --- | --- | --- |
| [Individual](XFC300.OneCycle.solver.json) | [A](figures/XFC300.OneCycle.va.png) | [B](figures/XFC300.OneCycle.vb.png) | [C](figures/XFC300.OneCycle.vc.png) | [1A](figures/XFC300.OneCycle.vdc.png) |
| [Grouped](XFC300.Grouped.solver.json) | [A](figures/XFC300.Grouped.va.png) | [B](figures/XFC300.Grouped.vb.png) | [C](figures/XFC300.Grouped.vc.png) | [1A](figures/XFC300.Grouped.vdc.png) |

## Charging power

Both networks use six Bergeron lines. At 0.2 s the power step halves
90 orders at bus 8. The orders at bus 5 stay constant. The plots use
1 ms means from 50 ms onward for charger 1A on each feeder.

| GridKit solver | PSCAD project | Bus 8, feeder 15 | Bus 5, feeder 1 |
| --- | --- | --- | --- |
| [Steady state](XFC300.SteadyState.solver.json) | [0.25 s](reference/XFC300_SteadyState.pscx) | [Link](figures/XFC300.SteadyState.vdc.png) · [Inductor](figures/XFC300.SteadyState.i.png) | [Link](figures/XFC300.SteadyState.vdc1.png) · [Inductor](figures/XFC300.SteadyState.i1.png) |
| [Power step](XFC300.PowerStep.solver.json) | [0.4 s](reference/XFC300_PowerStep.pscx) | [Link](figures/XFC300.PowerStep.vdc.png) · [Inductor](figures/XFC300.PowerStep.i.png) | [Link](figures/XFC300.PowerStep.vdc1.png) · [Inductor](figures/XFC300.PowerStep.i1.png) |

![DC link on feeder 15](figures/XFC300.PowerStep.vdc.png)

## A–B fault

A 1 Ω fault starts at bus 8 at 80 ms and remains applied.
[GridKit](XFC300.LineToLineFault.solver.json) retains a π section on
7–8 and five Bergeron lines. [PSCAD](reference/XFC300_AB.pscx) uses six
Bergeron lines. The [DC link](figures/XFC300.LineToLineFault.vdc.png)
reaches 161 V in GridKit and 159 V in PSCAD at 93.84 ms.

The [voltage](figures/XFC300.LineToLineFault.v.png) is the Euclidean
norm of the three instantaneous phase voltages at feeder 15.
The [current](figures/XFC300.LineToLineFault.i.png) is the phase current
norm divided by $\sqrt{3}$. Divide the grouped trunk current by six
to recover one feeder.
