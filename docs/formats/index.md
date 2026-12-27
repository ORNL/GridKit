# File formats

A case describes the network. A state assigns an operating point to that
network. To compare two operating points, keep the case and change
`state_file` in the solver settings.

```{toctree}
:hidden:
:titlesonly:

Case <../GridKit/Model/PhasorDynamics/INPUT_FORMAT>
State <../GridKit/Model/PhasorDynamics/STATE>
Solver <../application/PhasorDynamics/solver>
Partition <../GridKit/Model/PhasorDynamics/Partition/README>
```

| File | What it contains |
| --- | --- |
| [Case](../GridKit/Model/PhasorDynamics/INPUT_FORMAT.md) | Buses, devices, parameters and connections |
| [State](../GridKit/Model/PhasorDynamics/STATE.md) | Initial voltages, currents and operating settings |
| [Solver](../application/PhasorDynamics/solver.md) | Input paths, simulation time, events and output settings |
| [Partition](../GridKit/Model/PhasorDynamics/Partition/README.md) | How to divide a network into subsystems |

[Optimal Power Flow](../GridKit/Model/OptimalPowerFlow/README.md#data)
and [Phasor Dynamics](../GridKit/Model/PhasorDynamics/README.md)
share the case layout. Each family defines its own device parameters.
The solver and partition settings here apply to the Phasor Dynamics applications.

## Three-bus example

The [line switching study](../examples/PhasorDynamics/DynamicSimulation/Toy/ThreeBusBasic/README.md)
uses the same branch ID in three files.

1. {download}`ThreeBusBasic.case.json <../../cases/PhasorDynamics/Toy/ThreeBusBasic.case.json>` connects `BR_1_2` to buses 1 and 2.
2. {download}`ThreeBusBasic.state.json <../../cases/PhasorDynamics/Toy/ThreeBusBasic.state.json>` sets its terminal currents and starts it in service.
3. {download}`ThreeBusBasic.solver.json <../../examples/PhasorDynamics/DynamicSimulation/Toy/ThreeBusBasic/ThreeBusBasic.solver.json>` opens the branch at 1 second and closes it at 5 seconds.

```{literalinclude} ../../examples/PhasorDynamics/DynamicSimulation/Toy/ThreeBusBasic/ThreeBusBasic.solver.json
:language: json
```

See [branch lookup](../api/systems.md#dynamic-simulation) and
[event handling](../api/solvers.md#ida) in C++.
