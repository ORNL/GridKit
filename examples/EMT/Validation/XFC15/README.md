# Fifteen fast chargers

Each model switches all [15 chargers](../../../../cases/EMT/XFC15/README.md).
At 0.2 s the power step halves all battery orders or the voltage step
connects a 4 Ω shunt. EMTDC steps at 1 µs and both models record at 10 µs.

| GridKit solver | PSCAD project | AC power | Charger 1A | Switching detail |
| --- | --- | --- | --- | --- |
| [Steady state](XFC15.SteadyState.solver.json) | [0.2 s](reference/XFC15_SteadyState.pscx) | [Feeder](figures/XFC15.SteadyState.feeders.png) · [Charger](figures/XFC15.SteadyState.p.png) | [RMS voltage](figures/XFC15.SteadyState.vrms.png) · [DC link](figures/XFC15.SteadyState.vdc.png) · [Inductor](figures/XFC15.SteadyState.i.png) | [Filter](figures/XFC15.SteadyState.vo.pwm.png) · [Inductor](figures/XFC15.SteadyState.i.pwm.png) |
| [Power step](XFC15.PowerStep.solver.json) | [0.4 s](reference/XFC15_PowerStep.pscx) | [Feeder](figures/XFC15.PowerStep.feeders.png) · [Charger](figures/XFC15.PowerStep.p.png) | [RMS voltage](figures/XFC15.PowerStep.vrms.png) · [DC link](figures/XFC15.PowerStep.vdc.png) · [Inductor](figures/XFC15.PowerStep.i.png) | [Filter](figures/XFC15.PowerStep.vo.pwm.png) · [Inductor](figures/XFC15.PowerStep.i.pwm.png) |
| [Voltage step](XFC15.VoltageStep.solver.json) | [0.4 s](reference/XFC15_VoltageStep.pscx) | [Feeder](figures/XFC15.VoltageStep.feeders.png) · [Charger](figures/XFC15.VoltageStep.p.png) | [RMS voltage](figures/XFC15.VoltageStep.vrms.png) · [DC link](figures/XFC15.VoltageStep.vdc.png) · [Inductor](figures/XFC15.VoltageStep.i.png) | [Filter](figures/XFC15.VoltageStep.vo.pwm.png) · [Inductor](figures/XFC15.VoltageStep.i.pwm.png) |

The power plots include energization. The DC plots use 1 ms means after
50 ms. Negative inductor current charges the battery. The switching views
start at 198 ms and retain every sample for up to 4 ms.

Each solver checks charger 1A RMS voltage at 100 µs intervals after
50 ms. The peak absolute difference must stay below 1% of the maximum
PSCAD RMS voltage. The largest observed difference is 2.46 V during
the power-step run.

![DC link during the power step](figures/XFC15.PowerStep.vdc.png)
