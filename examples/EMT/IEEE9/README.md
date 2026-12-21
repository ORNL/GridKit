# IEEE 9-bus power flow

[Adaptive IDA](IEEE9.solver.json) runs the [unmodified load pattern](../../../cases/EMT/IEEE9/README.md)
for 0.25 s at `rel_tol = 1e-3`. The [PSCAD values](reference/IEEE9.pscad.csv)
come from Table 4 of the [technical note](https://www.pscad.com/knowledge-base/download/ieee_9_bus_technical_note.pdf).
The comparison uses mean generator power and sending-end fundamental power
over the final six cycles, including the sending-end shunt. The terminal
labels follow the direction of active power flow. The largest differences
are 0.31 MW and 0.35 Mvar on the 100 MVA base.

![Source and line power](figures/IEEE9.Power.png)
