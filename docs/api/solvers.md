# Solvers

| Problem | Solver |
| --- | --- |
| Constrained optimization | [Ipopt](#ipopt) |
| Time integration | [IDA](#ida) or [Rosenbrock](#rosenbrock) |
| Coupled subsystems | [Partitioned integration](#partitioned-integration) |
| Nonlinear equations | {cpp:class}`AnalysisManager::Sundials::Kinsol` |

## Ipopt

The [economic dispatch example](../examples/OptimalPowerFlow/EconomicDispatch/README.md)
passes the initialized model to {cpp:class}`AnalysisManager::SteadyState::IpoptInterface`.
After a successful solve, `model.f()` gives the cost.

```{literalinclude} ../../examples/OptimalPowerFlow/EconomicDispatch/EconomicDispatch.cpp
:language: cpp
:start-at: Ipopt::SmartPtr<Ipopt::TNLP> problem
:end-at: const double cost = model.f();
:dedent:
```

## IDA

[DynamicSimulation](../application/PhasorDynamics/DynamicSimulation.md)
configures {cpp:class}`AnalysisManager::Sundials::Ida` from the
[solver file](../application/PhasorDynamics/solver.md).

```{literalinclude} ../../application/PhasorDynamics/DynamicSimulation.cpp
:language: cpp
:start-at: Ida<scalar_type, index_type> ida(&sys);
:end-at: ida.configureSimulation();
:dedent:
```

At each event the application stops integration, changes the network and
restarts at the event time.

```{literalinclude} ../../application/PhasorDynamics/DynamicSimulation.cpp
:language: cpp
:start-at: ida.initializeSimulation(0.0);
:end-at: ida.runSimulation(final_time, dt_monitor);
:dedent:
```

## Partitioned integration

{cpp:class}`AnalysisManager::Sundials::Partitioned` advances coupled subsystems.
See the [TenGen](../examples/PhasorDynamics/Partitions/TenGen/README.md)
and [WECC240](../examples/PhasorDynamics/Partitions/WECC240/README.md)
partitions.

## Rosenbrock

{cpp:class}`AnalysisManager::NativeDynamicSolver::Rosenbrock` integrates
systems with a constant mass matrix. Use
{cpp:class}`~AnalysisManager::NativeDynamicSolver::FixedStep` for a fixed
time step or {cpp:class}`~AnalysisManager::NativeDynamicSolver::AdaptiveStep`
with an {cpp:class}`~AnalysisManager::NativeDynamicSolver::ErrorNorm`
for adaptive stepping.
