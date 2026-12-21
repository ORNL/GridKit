# IEEE 118-bus power flow

The [network](../../../cases/EMT/IEEE118/README.md) uses the public PSCAD
project. The [solver](IEEE118.solver.json) runs 0.15 s with adaptive IDA,
maximum order two, `rel_tol = 1e-3` and 50 µs output.

[Table 4](https://www.pscad.com/knowledge-base/download/ieee_118_bus_technical_note.pdf)
supplies the [PSCAD powers](reference/IEEE118.pscad.csv) on 100 MVA.
Over the final six cycles the largest differences at the ten reported
sources are 1.75 MW and 2.54 Mvar.

![Source power](figures/IEEE118.Sources.png)

The [branch plot](figures/IEEE118.Branches.png) shows phase A fundamental
power at both ends, positive in the printed direction. Line currents
include the terminal shunt. Some tabulated values match the receiving
end. The 11–5 active flow has the opposite sign. The project connects
17–30 with a transformer. The plot shows its winding 1 power and retains
the large discrepancy with the published line entry.
