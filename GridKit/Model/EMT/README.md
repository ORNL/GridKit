# Electromagnetic Transients (EMT)

This directory documents electromagnetic transient (EMT) model specifications
and reusable operators in instantaneous phase coordinates.

> [!NOTE]
> The formulation supports $N$ phases; initial development targets three
> phases.

## Conventions

- $N$ denotes a phase or output dimension, $K$ a conductor or input dimension,
  $M$ a mode count, and $Q$ a pole count.
- Corresponding calligraphic symbols denote index sets, such as
  $\mathcal{M}$ for modal indices and $\mathcal{Q}$ for pole indices.
- Equations use SI units unless a model states otherwise. Per-unit power
  and current commands use the system power base. Convert to equipment base
  inside the model. Machine `efd` and `ifd` use the exciter base.
- Time derivatives are written explicitly as $\mathrm{d}(\cdot)/\mathrm{d}t$.
- Current injection terms are written as positive into buses.
- $\mathrm{j}$ denotes the imaginary unit and is not used as an index.
- The Model Variables section lists DAE variables owned directly by the model.
  Each scalar internal variable corresponds to one local residual row;
  external variables are owned elsewhere. The memory states of an operator
  are listed in its README and not repeated by the model.
- At a bus, a model reads the bus voltage and adds its current to the
  current balance of the bus. A model that only reads the voltage adds no
  current.
- A signal output is an internal variable of the model. A signal input reads
  its value and never its derivative.
- A signal input that the case leaves out is a system input, not a solver
  variable. The state file gives its value, and an event changes it.
- A monitor is an internal variable, or a value that the model computes from
  the variables it reads. A computed monitor adds no variable.
- The system tags a variable as differential if any residual uses its
  derivative. An equation is differential if its assembled row contains
  any derivative.

## Assembly

A device can contribute the derivative of one phase voltage to the
current balance of another phase.

Models exchange signals through `Model::Signal`. A signal refers to variables
that its source owns, so it adds no variable and no equation.

Bus voltages are the only external variables whose derivatives enter a
residual, and EMT does not require Hessenberg form. `tagDifferentiable`
identifies the variables whose derivatives enter the assembled residual. The
DAE index depends on the interconnection.

## Initialization

Apply the [state file](INPUT_FORMAT.md#state-file) to the case before
constructing the system.

```cpp
auto data = GridKit::EMT::parseSystemModelData(case_file);
GridKit::EMT::applyState(state_file, data);
GridKit::EMT::SystemModel<double, size_t> system(data);
if (system.allocate() != 0 || system.initialize() != 0)
{
  return 1;
}
```

`applyState` checks the fields, dimensions and required history against the
case before replacing the previous values. Constructors retain those values.
`SystemModel::initialize` resets time to zero. Each component restores its
own variables and history from its saved values and the initial voltages of
its buses. No component needs another component to initialize first.

The system checks that connected ports agree before initializing the models.
It then checks the signal outputs, phase current balances and assembled residual.

## Modeling checklist

[LoadZ](Component/Load/LoadZ/README.md) illustrates a model whose parameters set
its layout, and [Pll](Operators/Reference/Pll/README.md) a fixed-layout model.
[Controllers](Component/Controller/README.md) share their EMT adapter and keep
each model's ratings and manifest in its own header.

Each other model is implemented in four files. Use standard containers for case
data, `LinearAlgebra::Vector` for runtime arrays and `std::array` for fixed
sizes.
- `MyModel.hpp`: internal variables and declaration.
- `MyModelData.hpp`: parameters, buses, signal inputs, signal outputs,
  monitorable variables and initial values. The `MYMODEL_MANIFEST` lists
  their units, symbols and descriptions.
- `MyModelImpl.hpp`: constructor, `initializeMonitor`, `verify`, `initialize`,
  tolerances and kernels.
- `MyModelDependencyTracking.cpp`: forwards `allocate`, and
  `evaluateResidual` and `evaluateJacobian` where they apply, to `Component`.
  A fixed-layout model has `MyModelEnzyme.cpp` instead, which forwards
  `evaluateResidual` and `evaluateJacobian`.

To add a model:
1. Write its README in the PhasorDynamics section order.
2. In the constructor, read the parameters, call `setLayout` once, then store
   each offset the kernels use. A fixed-layout model instead declares
   `NUM_INTERNAL_VARIABLES`, `NUM_BUS_VARIABLES` and `NUM_INPUT_VARIABLES`,
   and constructs `Component` from `std::type_identity<MyModel>`. Derive
   offsets from the group widths. An enum ordinal is an offset only when all
   preceding groups are scalar.
3. Write `internalResidual`, and `externalResidual` for a model with buses,
   with the arguments defined in `ComponentImpl.hpp`. Kernels index only with
   the stored offsets.
4. Name the internal variable of each signal output in `SIGNAL_OUTPUTS`, and
   bind each monitor with `setMonitor` in `initializeMonitor`, which the
   constructor calls after `setLayout`. In `validateInitialValues`, check
   the name and size of each public signal input and output and require any
   history the model cannot derive. The enclosing model supplies the inputs
   of its private submodels.
   For a real output whose derivative follows from the model equations,
   return `InitialDerivative::model` from `initialDerivative(output)`.
   Phasors always prescribe both the value and its derivative.
5. Override `tagDifferentiable` if a residual uses a derivative, and
   `setAbsoluteTolerance` to scale variables by their physical bases.
   Use parameters and system bases directly so the result is independent
   of the order in which other components set their tolerances. An integrator
   at a limit remains differential when its derivative appears in the residual.
   A model with a [Delay](Operators/Shift/Delay/README.md) also overrides
   `hasHistory`, `acceptStep`, `nextArrival` and `applyArrival`.
6. Associate the model with its `MANIFEST` and add it to the model list in
   `ComponentLibrary.hpp`. Guard an Enzyme-only model, its registration and
   its tests together.
7. Add `MyModelTests.hpp` and `runMyModelTests.cpp` in `tests/UnitTests/EMT`:
   initialization from a consistent state, rejection of an inconsistent state,
   the residual at a state without zeros and ones, and
   `jacobianMatchesResidual`.

## Contents

- [Input Format](INPUT_FORMAT.md)
- [Bus](Bus/README.md)
- [Components](Component/README.md)
- [Operators](Operators/README.md)

## References

- B. Gustavsen and A. Semlyen, [“Rational approximation of frequency domain
  responses by vector fitting,”](https://doi.org/10.1109/61.772353) *IEEE
  Transactions on Power Delivery*, 1999.
- A. Morched, B. Gustavsen, and M. Tartibi, [“A universal model for accurate
  calculation of electromagnetic transients on overhead lines and underground
  cables,”](https://doi.org/10.1109/61.772350) *IEEE Transactions on Power
  Delivery*, 1999.
- B. Gustavsen and A. Semlyen, [“Enforcing passivity for admittance matrices
  approximated by rational functions,”](https://doi.org/10.1109/59.910786)
  *IEEE Transactions on Power Systems*, 2001.
