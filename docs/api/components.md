# Components

Each [model](../GridKit/Model/README.md) describes its equations, parameters
and connections. The C++ interface depends on the equations the solver needs.

| Family | Base class | Contribution |
| --- | --- | --- |
| Optimal Power Flow | {cpp:class}`GridKit::OptimalPowerFlow::Component` | Cost, constraints and derivatives |
| Phasor Dynamics | {cpp:class}`GridKit::PhasorDynamics::Component` | Device equations and currents at connected buses |
| Power Electronics | {cpp:class}`GridKit::PowerElectronics::Component` | Device equations and residuals at shared nodes |

## Solver interfaces

{cpp:class}`GridKit::Model::Evaluator` supplies residuals and Jacobians.
{cpp:class}`GridKit::Model::OptimizationEvaluator` supplies an objective,
constraints and bounds. Use {cpp:class}`GridKit::Model::ConfigurationChecks`
to inspect configuration errors.

## Parameters and initial values

{cpp:class}`~GridKit::Model::ParameterReader` reads model parameters.
{cpp:class}`~GridKit::Model::InitialValueReader` reads the operating point.
The [file formats](../formats/index.md) show how these values are specified.

## Component library

{cpp:class}`GridKit::PhasorDynamics::ComponentLibrary` lists the component
types with a {cpp:struct}`~GridKit::PhasorDynamics::ComponentManifest`.
Each manifest gives the names and units used by that component.

See [Adding a component](../development/components.md) for the source files
and tests that accompany a new model.

## C++ concepts

```{doxygenconcept} GridKit::OptimalPowerFlow::ComponentKernels
```

```{doxygenconcept} GridKit::PhasorDynamics::ModelData
```
