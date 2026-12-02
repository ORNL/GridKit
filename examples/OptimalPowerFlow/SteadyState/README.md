# SteadyState

Steady state of the machines, governors, and exciters of a case, solved by
Ipopt with exact sparse derivatives. The machines share the demand in
proportion to their ratings.

| Case | Buses | Optimal loading |
| --- | --- | --- |
| [ThreeBusGenrou](../../../cases/OptimalPowerFlow/ThreeBusGenrou/README.md) | 3 | 0.458912 |
| [ACTIVSg500](../../../cases/OptimalPowerFlow/ACTIVSg500/README.md) | 500 | 19.707103 |
| [ACTIVSg10k](../../../cases/OptimalPowerFlow/ACTIVSg10k/README.md) | 10000 | 863.565833 |

ThreeBusGenrou:

| Device | Result | Value |
| --- | --- | --- |
| `1_1_genrou` | $P_\mathrm{m}$, $E_\mathrm{fd}$ | 0.801619, 1.543437 |
| `3_1_genrou` | $P_\mathrm{m}$, $E_\mathrm{fd}$ | 0.405948, 1.562418 |
| `1_1_tgov1` | $P_\mathrm{v}$, $P_\mathrm{ref}$ | 0.400809, 0.020040 |
| `3_1_tgov1` | $P_\mathrm{v}$, $P_\mathrm{ref}$ | 0.405948, 0.020297 |
| `1_1_ieeet1` | $V_R$, $V_\mathrm{ref}$ | -0.092606, 1.048148 |
| `3_1_ieeet1` | $V_R$, $V_\mathrm{ref}$ | -0.093745, 1.048125 |

`--state-file` writes a PhasorDynamics state file: the bus voltages, the tap,
phase shift, and service status that the case gives a branch, and the currents
of the machines, converters, and loads. The states of the PhasorDynamics
[ThreeBusGenrou](../../PhasorDynamics/DynamicSimulation/Toy/ThreeBusGenrou/README.md)
and [ACTIVSg500](../../PhasorDynamics/DynamicSimulation/ACTIVSg500/README.md)
examples come from

```bash
SteadyState --case-file ThreeBusGenrou.case.json --solver-tolerance 1e-12 --state-file ThreeBusGenrou.state.json
SteadyState --case-file ACTIVSg500.case.json --solver-tolerance 1e-10 --state-file ACTIVSg500.steady.state.json
```

and each simulation from them stays at rest: over 10 s without events no
monitored value moves by more than 3e-15 in ThreeBusGenrou, or 4e-14 in
ACTIVSg500.

`--demand` multiplies the demand of every load by a factor, which gives the
operating points of the PhasorDynamics
[ACTIVSg10kDemand](../../PhasorDynamics/DynamicSimulation/ACTIVSg10kDemand/README.md)
example. ACTIVSg10k solves from the flat start in 45 iterations, and over 10 s
without events no monitored speed moves by more than 7e-16.
