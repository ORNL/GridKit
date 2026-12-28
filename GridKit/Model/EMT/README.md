# Electromagnetic Transients (EMT)

EMT models use instantaneous phase coordinates. A bus can have any
positive number of phases.

## Conventions

- $N$ denotes a phase or output dimension, $K$ a conductor or input dimension,
  $M$ a mode count, and $Q$ a pole count.
- Corresponding calligraphic symbols denote index sets, such as
  $\mathcal{M}$ for modal indices and $\mathcal{Q}$ for pole indices.
- Equations use SI units unless a model states otherwise.
- Time derivatives are written explicitly as $\mathrm{d}(\cdot)/\mathrm{d}t$.
- Current injection terms are written as positive into buses.
- The derivative of a variable has a negative sign in its own equation, as in
  $0 = -\mathrm{d}x/\mathrm{d}t + f(x)$.
- $\mathrm{j}$ denotes the imaginary unit and is not used as an index.
- Per-unit power signals use the system power base. Convert to the device
  rating inside its equations. The field signals `efd` and `ifd` of a
  [Machine](Component/Source/Machine/README.md) use the exciter base.
- A monitor reads live variables or computes a value from them. The work
  vectors `f`, `w` and `h` belong to the last residual evaluation.

## Assembly

`BusBase` and `Component` implement `Model::Evaluator` independently.
A bus owns one voltage and one current balance per phase. A device owns
its internal variables and equations, including any operator memory states.

Vector | Contents
------ | --------
`y`, `yp` | Internal variables and their time derivatives
`w` | Bus voltages, voltage derivatives and signal inputs
`f` | One residual per internal variable
`h` | Current injections into bus balances

`SystemModel` binds the vectors and resolves the ports. Before evaluating
residuals or Jacobians it gathers `w`. It sums `h` into the bus rows of `f`.
Use the bound indices for assembly and tests. The vector order is internal
to the system.

Each terminal can independently read voltages, read their derivatives and
inject currents. A current in one phase can depend on the voltage derivative
of another. `tagDifferentiable` tags variables whose derivatives enter the
assembled residual. EMT does not require Hessenberg form.

A [signal](../Signals/README.md) exposes one or more internal variables
to any number of readers of the same width. Readers receive values only.
An open input retains its state-file value until an
[event](../../../application/EMT/README.md#events) changes it.
`openInput(name)` identifies its offset and width in the system's `w`.
[Controllers](Component/Controller/README.md) use this mechanism for
reference changes. For a switch command, the device also declares the local
series currents.
Each phase opens when IDA finds that phase's current zero.

The Jacobian is $F_y + \alpha F_{y'}$. Each device keeps its COO entries
in the same order until rebinding, including entries that evaluate to zero.
The system sums repeated entries at the same row and column.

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

`applyState` checks that each bus and device has finite values and that
connected ports agree before replacing the previous values. Constructors check
the dimensions and retain the values. `SystemModel::initialize` resets time to
zero. Each component restores its own variables and history from its saved
values and the saved voltages of its buses. Initialization order is immaterial.

The system checks every residual. If an equation contains only differential
variables and no time derivatives, its time derivative must also vanish.
For example, at a bus with only inductive currents, both the currents and
their rates of change must sum to zero.

## Modeling checklist

- List parameters, ports, monitors and initial values in `MyModelData.hpp`.
  Define `MYMODEL_MANIFEST` in enum order. Document each state field under
  **Initial Values** in the model README.
- Derive the model in `MyModel.hpp` from
  `Device<scalar_type, index_type, MyModel, MyModelData>` and expose its
  `MANIFEST`. Declare the internal variables and their equations in the same
  order.
- Declare the offsets of the quantities used at each bus port. A local
  phase map can repeat a terminal phase for multiple conductors, as in
  [LineLumped](Component/Line/LineLumped/README.md#model-ports).
  Declare the offset and width of each signal input in `w` and output in `y`.
- Define `verify`, `initialize`, `evaluateInternalResidual` and, for devices
  with injections, `evaluateCouplingResidual` in `MyModelImpl.hpp`. The
  system gathers inputs, sums injections and checks the initial residual.
- For runtime dimensions, implement `evaluateJacobian` with `evaluatePartials`
  in `MyModel.cpp`. A linear model can reuse its partials until rebinding.
- For fixed dimensions, declare `InternalVariablesT`, `ExternalVariablesT`
  and `CouplingTermsT` as enums with underlying type `size_t` in vector order.
  Use `Utilities::EmptyEnum` for an empty block. Include
  [ComponentEnzyme.hpp](ComponentEnzyme.hpp) in `MyModelEnzyme.cpp`, call
  `evaluateEnzymePartials` and link `GridKit::enzyme` privately. Write each
  kernel output once and use `Math` functions to select between variables.
  Unroll fixed phase loops as in [Transformer](Component/Transformer/TransformerImpl.hpp)
  so Enzyme can determine the sparsity pattern.
- Recompute nonlinear partials at every evaluation. In both paths, call
  `constructCoo()` to combine the partials with the current solver coefficient.
- A model with a [Delay](Operators/Shift/Delay/README.md) also defines
  `hasHistory`, `setHistoryTolerance`, `acceptStep`, `nextArrival` and
  `applyArrival`. Recompute the partials when a step exceeds the delay
  and when the next step no longer does.
- Register built-in devices in the `ComponentRegistry` constructor in
  `SystemModel.cpp`. Test the equations and Jacobian at a nontrivial state
  in `tests/UnitTests/EMT`. Guard Enzyme-only models and their tests with
  `GRIDKIT_ENABLE_ENZYME`. See [Pll](Operators/Reference/Pll/PllEnzyme.cpp).

An application can register a model through
[ComponentRegistry.hpp](ComponentRegistry.hpp) before reading a case.
The case names the class given by its manifest.

```cpp
using Registry = GridKit::EMT::ComponentRegistry<double, size_t>;
Registry::instance().add<MyModel<double, size_t>>();
```

For a case built in C++, append `deviceData(MYMODEL_MANIFEST, data)` to
`SystemModelData::device`. See the [LoadZ implementation](Component/Load/LoadZ/LoadZImpl.hpp)
and the [custom capacitor test](../../../tests/UnitTests/EMT/VariableCapacitor.hpp).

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
