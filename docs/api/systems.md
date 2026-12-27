# Systems

A system owns the equations for a network. Each family defines how to
build the network and which [solver](solvers.md) to use.

## Economic dispatch

[The dispatch example](../examples/OptimalPowerFlow/EconomicDispatch/README.md)
uses `OPF` for `GridKit::OptimalPowerFlow`. Its
{cpp:class}`GridKit::OptimalPowerFlow::SystemModel` allocates the variables
and constraints, then sets the bounds and starting point for Ipopt.

```{literalinclude} ../../examples/OptimalPowerFlow/EconomicDispatch/EconomicDispatch.cpp
:language: cpp
:start-at: OPF::SystemModel<double, size_t> model(
:end-before: // Exact sparse Jacobians
:dedent:
```

[Case file](../GridKit/Model/PhasorDynamics/INPUT_FORMAT.md) and
[Ipopt setup](solvers.md#ipopt)

## Dynamic simulation

{cpp:class}`GridKit::PhasorDynamics::SystemModel` takes a network with its
initial values. The [application](../application/PhasorDynamics/DynamicSimulation.md)
applies any [partition](../GridKit/Model/PhasorDynamics/Partition/README.md)
before allocating the system.

```{literalinclude} ../../application/PhasorDynamics/DynamicSimulation.cpp
:language: cpp
:start-at: SystemModel<scalar_type, index_type> sys(study.model_data);
:end-at: sys.allocate();
:dedent:
```

In the [three-bus example](../formats/index.md#three-bus-example),
`getBranch` takes the ID from the case file. For a lookup by component
label, prefix that ID with the class name. Both calls find the same branch.

```cpp
auto* branch = sys.getBranch("BR_1_2");
auto* component = sys.getComponent("Branch_BR_1_2");
```

## Microgrid

In the [microgrid example](../examples/PowerElectronics/Microgrid/README.md),
`assembleSystem` adds nodes and components to a
{cpp:class}`GridKit::PowerElectronics::SystemModel`.

```{literalinclude} ../../examples/PowerElectronics/Microgrid/Microgrid.cpp
:language: cpp
:start-at: auto* sysmodel = new GridKit::PowerElectronics::SystemModel
:end-at: assembleSystem(network, *sysmodel);
:dedent:
```

After setting the initial state and its derivative, the example checks
the residual.

```{literalinclude} ../../examples/PowerElectronics/Microgrid/Microgrid.cpp
:language: cpp
:start-at: sysmodel->y().setDataUpdated();
:end-at: sysmodel->evaluateResidual();
:dedent:
```

For subsystems, see {cpp:class}`~GridKit::PowerElectronics::SubsystemModel`
and {cpp:class}`~GridKit::PowerElectronics::PartitionInterface`.
