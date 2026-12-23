# MMC with fixed cell voltages

The [converter](../../../../cases/EMT/MARSReduced/README.md) exports
100 MW at zero reactive power. EMTDC steps at 10 µs and both models
record at 100 µs intervals for 3 s. Terminal measurements and DC current
show the first 100 ms. Phase A waveforms and DC input power show the
last three cycles.

| GridKit solver | PSCAD project | Terminal measurements | Phase A | DC input |
| --- | --- | --- | --- | --- |
| [Lossless](MARSReduced.solver.json) | [3 s](reference/MARSReduced.pscx) | [RMS voltage](figures/MARSReduced.vrms.png) · [P](figures/MARSReduced.p.png) · [Q](figures/MARSReduced.q.png) | [Voltage](figures/MARSReduced.va.png) · [Current](figures/MARSReduced.ia.png) | [Power](figures/MARSReduced.pdc.png) · [Current](figures/MARSReduced.idc.png) |
| [With losses](MARSReduced.Losses.solver.json) | [3 s](reference/MARSReduced_Losses.pscx) | [RMS voltage](figures/MARSReduced.Losses.vrms.png) · [P](figures/MARSReduced.Losses.p.png) · [Q](figures/MARSReduced.Losses.q.png) | [Voltage](figures/MARSReduced.Losses.va.png) · [Current](figures/MARSReduced.Losses.ia.png) | [Power](figures/MARSReduced.Losses.pdc.png) · [Current](figures/MARSReduced.Losses.idc.png) |

Across the last three cycles, winding resistance increases mean DC input
by 182.5 kW in each model. GridKit shows about 0.65 MW peak-to-peak
ripple in DC input power while PSCAD is nearly constant.

![Phase A current with losses](figures/MARSReduced.Losses.ia.png)
