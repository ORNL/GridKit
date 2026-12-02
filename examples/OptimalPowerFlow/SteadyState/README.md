# SteadyState

Steady state of the machines, governors, and exciters of a case, solved by
Ipopt with exact sparse derivatives. The machines share the demand in
proportion to their ratings.

| Case | Buses | Optimal loading |
| --- | --- | --- |
| [ThreeBusGenrou](../../../cases/OptimalPowerFlow/ThreeBusGenrou/README.md) | 3 | 0.458912 |

| Device | Result | Value |
| --- | --- | --- |
| `1_1_genrou` | $P_\mathrm{m}$, $E_\mathrm{fd}$ | 0.801619, 1.543437 |
| `3_1_genrou` | $P_\mathrm{m}$, $E_\mathrm{fd}$ | 0.405948, 1.562418 |
| `1_1_tgov1` | $P_\mathrm{v}$, $P_\mathrm{ref}$ | 0.400809, 0.020040 |
| `3_1_tgov1` | $P_\mathrm{v}$, $P_\mathrm{ref}$ | 0.405948, 0.020297 |
| `1_1_ieeet1` | $V_R$, $V_\mathrm{ref}$ | -0.092606, 1.048148 |
| `3_1_ieeet1` | $V_R$, $V_\mathrm{ref}$ | -0.093745, 1.048125 |

`--state-file` writes the bus voltages and the currents of the machines and
loads as a PhasorDynamics state file. The state of the PhasorDynamics
[ThreeBusGenrou](../../PhasorDynamics/DynamicSimulation/Toy/ThreeBusGenrou/README.md)
example comes from

```bash
SteadyState --case-file ThreeBusGenrou.case.json --solver-tolerance 1e-12 --state-file ThreeBusGenrou.state.json
```

and the simulation from it stays at rest: over 10 s without events no monitored
value moves by more than 3e-15.
