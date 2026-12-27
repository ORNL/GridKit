# Dynamic simulation

Pass a [solver file](solver.md) to `DynamicSimulation`. The
[three-bus example](../../formats/index.md#three-bus-example)
switches a line during the simulation.

```sh
DynamicSimulation ThreeBusBasic.solver.json
```

See the [C++ event loop](../../api/solvers.md#ida) in
`application/PhasorDynamics/DynamicSimulation.cpp`.
