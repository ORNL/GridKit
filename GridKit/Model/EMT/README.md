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
  external variables are owned elsewhere. Submodel-owned variables are not
  repeated by the parent.
- At a bus, a model reads the bus voltage and adds its current to the
  current balance of the bus.
- An input reads a variable. An output is a value that a model computes; it
  is added to the residual of the variable it is connected to.
- An input that names an output reads a signal that follows it, a variable
  with residual $0 = -s + y$ to which the model adds its output $y$.
- During simulation an unconnected output is evaluated only for a monitor.
- An input that the case leaves out reads a constant signal, a variable with
  residual $0 = -\mathrm{d}s/\mathrm{d}t$, whose value the state gives and
  an event changes.
- A monitor is an internal variable or an output.
- The system tags a variable as differential if any residual uses its
  derivative. An equation is differential if its assembled row contains
  any derivative.

## Assembly

A device can contribute the derivative of one phase voltage to the
current balance of another phase.

An input reads an existing variable in place. When an input reads a
computed output, the system adds one [Signal](Operators/Reference/Signal/README.md)
variable per output entry, shared by all its readers. An input left out
of the case reads a constant signal.

PhasorDynamics signal nodes reference variables owned by their producers.
EMT permits residuals to depend on derivatives of external variables and
does not require Hessenberg form. `tagDifferentiable` identifies the
variables whose derivatives enter the assembled residual. The DAE index
depends on the interconnection.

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

`applyState` checks the fields and numbers before replacing the previous
values. Model constructors check vector sizes. Buses initialize first,
then each device initializes its variables and submodels. `initialize`
checks the resolved connections, phase current balances and assembled
residual.

## Modeling checklist

[LoadZ](Component/Load/LoadZ/README.md) illustrates a device with a submodel
and [VectorFit](Operators/Rational/VectorFit/README.md) a parameter-sized
operator. [Controllers](Component/Controller/README.md) share their EMT
adapter and keep each model's ratings and manifest in its own header.

A standalone model uses four files. Use standard containers for case data,
`LinearAlgebra::Vector` for runtime arrays and `std::array` for fixed sizes.

- `MyModel.hpp`: declaration, with its submodels if it has any.
- `MyModelData.hpp`: parameters, buses, inputs, outputs, internal
  variables and initial values. The `MYMODEL_MANIFEST` lists their units,
  symbols and descriptions.
- `MyModelImpl.hpp`: constructor, `verify`, `initialize`, tolerances and kernels.
- `MyModelDependencyTracking.cpp`, or `MyModelEnzyme.cpp` for a fixed-layout model: forwards `allocate`, and
  `evaluateResidual`, `evaluateJacobian` and `evaluateOutputs` where they
  apply, to `Component`.

To add a model:
1. Write its README in the PhasorDynamics section order.
2. In the constructor, read the parameters, call `setLayout` once, then store
   each offset the kernels use. A fixed-layout model instead declares
   `NUM_INTERNAL_VARIABLES`, `NUM_BUS_VARIABLES`, `NUM_INPUT_VARIABLES` and
   `NUM_OUTPUT_VARIABLES`, and constructs `Component` from
   `std::type_identity<MyModel>`. Derive offsets from the group widths.
   An enum ordinal is an offset only when all preceding groups are scalar.
3. Declare the state file fields in `InitialValues` and the manifest.
   Read them with `requireInitialValue` or `requireInitialScalar` in the
   constructor. Recover internal variables and submodel states in `initialize`.
4. Write `internalResidual`, `externalResidual` for a model with buses, and
   `output` for a model with outputs, with the arguments defined in
   `ComponentImpl.hpp`. A bus phase has index `busOffset(bus) + phase` in
   `w` and `local(bus, phase)` when wiring a submodel to its parent's bus.
5. Override `tagDifferentiable` if a residual uses a derivative, and
   `setAbsoluteTolerance` if a variable is not on the scale of the relative
   tolerance. Set `uses_input_tolerances_` when the state tolerances depend
   on input tolerances. Use `tag_` for owned variables and `external_tag_`
   for bus or input derivatives used in a residual. A frozen integrator
   remains differential when its derivative appears in the residual.
6. Add the model and its manifest to `ComponentLibrary::forEach`. Guard
   an Enzyme-only model, its registration and its tests together.
7. In `tests/UnitTests/EMT`, add `MyModelTests.hpp` and `runMyModelTests.cpp`.
   Test initialization from a consistent state and rejection of an
   inconsistent state. Check the residual at a state without zeros and
   ones and use `jacobianMatchesResidual`.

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
