# Pittsburg MMC

The [reduced grid](../../../../cases/EMT/MARSPittsburg/README.md) uses
two π sections and estimated control gains. Cell insertion is averaged.
Only the switched supply study resolves the 10 kHz DC–DC carriers.

## Cell voltages and supply currents

The [individual-cell solver](MARSPittsburg.Cells.solver.json) and
[PSCAD project](reference/Pittsburg_Cells.pscx) use 1,500 capacitors
and 888 continuous-duty supplies. PV generation and storage charging
each total 32.8 MW. Compare the first cell of each type in phase A
over 0.5 s. EMTDC steps at 10 µs and both record at 100 µs.

| Arm | PV | Storage | Normal |
| --- | --- | --- | --- |
| Upper | [1](figures/MARSPittsburg.Cells.upperPV.png) | [112](figures/MARSPittsburg.Cells.upperStorage.png) | [149](figures/MARSPittsburg.Cells.upperNormal.png) |
| Lower | [251](figures/MARSPittsburg.Cells.lowerPV.png) | [362](figures/MARSPittsburg.Cells.lowerStorage.png) | [399](figures/MARSPittsburg.Cells.lowerNormal.png) |

The [switched solver](MARSPittsburg.Switched.solver.json) and
[PSCAD project](reference/Pittsburg_Switched.pscx) group identical cells
within each arm and type. EMTDC steps at 1 µs. The 35 ms traces use
10 µs samples. Startup dominates the [DC rail current](figures/MARSPittsburg.Switched.idc.png)
difference.

- Compare the upper-arm [PV](figures/MARSPittsburg.Switched.upperPVI.png)
  and [storage](figures/MARSPittsburg.Switched.upperStorageI.png) inductor currents.
- Compare circulating currents in phases [A](figures/MARSPittsburg.Switched.ica.png),
  [B](figures/MARSPittsburg.Switched.icb.png) and [C](figures/MARSPittsburg.Switched.icc.png).

## Faults

Both models group the cells and set local dispatch to zero. The
three-phase fault starts at 3.5 s and the A–B fault at 8 s. Both
release commands follow 250 ms later. The traces cover 100 ms before
the fault through 250 ms after the command, with 100 µs samples.
EMTDC steps at 10 µs. The VSG pairs change only the support flag.

| GridKit solver | PSCAD project | Terminal | Currents | Upper arm A |
| --- | --- | --- | --- | --- |
| [Three-phase](MARSPittsburg.ThreePhaseFault.solver.json) | [5 s](reference/Pittsburg_ABC.pscx) | [RMS voltage](figures/MARSPittsburg.ThreePhaseFault.vrms.png) · [P](figures/MARSPittsburg.ThreePhaseFault.p.png) · [Q](figures/MARSPittsburg.ThreePhaseFault.q.png) | [DC](figures/MARSPittsburg.ThreePhaseFault.idc.png) · [Circulating A](figures/MARSPittsburg.ThreePhaseFault.ica.png) | [Mean voltage](figures/MARSPittsburg.ThreePhaseFault.vavg.png) |
| [Three-phase with VSG](MARSPittsburg.ThreePhaseFault.VSG.solver.json) | [5 s](reference/Pittsburg_ABC_VSG.pscx) | [RMS voltage](figures/MARSPittsburg.ThreePhaseFault.VSG.vrms.png) · [P](figures/MARSPittsburg.ThreePhaseFault.VSG.p.png) · [Q](figures/MARSPittsburg.ThreePhaseFault.VSG.q.png) | [DC](figures/MARSPittsburg.ThreePhaseFault.VSG.idc.png) · [Circulating A](figures/MARSPittsburg.ThreePhaseFault.VSG.ica.png) | [Mean voltage](figures/MARSPittsburg.ThreePhaseFault.VSG.vavg.png) |
| [A–B](MARSPittsburg.LineToLineFault.solver.json) | [10 s](reference/Pittsburg_AB.pscx) | [RMS voltage](figures/MARSPittsburg.LineToLineFault.vrms.png) · [P](figures/MARSPittsburg.LineToLineFault.p.png) · [Q](figures/MARSPittsburg.LineToLineFault.q.png) | [DC](figures/MARSPittsburg.LineToLineFault.idc.png) · [Circulating A](figures/MARSPittsburg.LineToLineFault.ica.png) | [Mean voltage](figures/MARSPittsburg.LineToLineFault.vavg.png) |
| [A–B with VSG](MARSPittsburg.LineToLineFault.VSG.solver.json) | [10 s](reference/Pittsburg_AB_VSG.pscx) | [RMS voltage](figures/MARSPittsburg.LineToLineFault.VSG.vrms.png) · [P](figures/MARSPittsburg.LineToLineFault.VSG.p.png) · [Q](figures/MARSPittsburg.LineToLineFault.VSG.q.png) | [DC](figures/MARSPittsburg.LineToLineFault.VSG.idc.png) · [Circulating A](figures/MARSPittsburg.LineToLineFault.VSG.ica.png) | [Mean voltage](figures/MARSPittsburg.LineToLineFault.VSG.vavg.png) |

Peak RMS voltage error stays below 0.3% in all four runs. In the
three-phase fault with VSG, DC current RMSE reaches 38.3 A. The two
automated checks without VSG use independent phasor voltages in
[reference](reference/).

![Active power during the three-phase fault with VSG](figures/MARSPittsburg.ThreePhaseFault.VSG.p.png)
