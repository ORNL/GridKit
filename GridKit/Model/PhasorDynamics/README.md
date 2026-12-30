# Phasor dynamics

This directory contains an implementation of a system model using phasor
dynamics.

## Residual assembly

The solver owns one row per internal variable. Each device reads its internal
variables `y_`, derivatives `yp_` and external variables `w_`. It writes its
internal residuals `f_` and coupling terms `h_`.

`y_indices_` and `f_indices_` give the global columns and rows. `setIndices()`
maps each `w_indices_` entry to its source and each `h_indices_` entry to its
destination. Fixed inputs use `INVALID_INDEX`. A computed signal has its own
index beyond the solver variables. The system applies the chain rule to
eliminate these indices when assembling the Jacobian.

Each device has one explicit constructor taking `const ModelDataT&`. Set
`size_`, `w_size_`, and `h_size_` from the model's `InternalVariables`,
`ExternalVariables`, and `CouplingTerms` enums with `Utilities::enum_size`.
Use an empty enum for a zero-length vector. Then call `initializeParameters`,
`setDerivedParams`, and `initializeMonitor` in that order where applicable.

Use `y`, `yp`, `w`, `f`, `h` order when binding vectors and declaring local
pointers. Declare only the pointers the function uses. Define fixed
indices once in the model header as private `static constexpr` members in
enum order. When two vectors share a name, qualify the index with the
vector, as in `Y_IR` and `H_IR`.

In the model Data file, list signal inputs before outputs and keep each
manifest table in the same order as its enum.

A branch has no internal equations. Its `BranchCouplingTerms` entries
`IR1`, `II1`, `IR2`, and `II2` identify the two current pairs in `h_`.
The branch adds each pair through its bus port in `scatter()`. A signal
outlet can publish the same current without including other devices at that bus.

The root system allocates contiguous vectors. `Component::bind()` binds
devices and subsystems to their parent's storage. Inputs and coupling
residuals have independent offsets and add no solver equations.

`SystemModel::evaluateResidual()` runs three stages across the hierarchy.

1. `gather()` reads each device's bus voltages and signals into its slice of `w_`.
2. Each device's `evaluateResidual()` reads the gathered inputs and writes its
   own `f_` and `h_`. Buses read the completed current sums and initialize
   their balances.
3. `scatter()` adds the entries of `h_` through the connected ports in device
   and port order.

Allocation orders devices by their computed signal inputs. Devices at the
same level can gather and evaluate independently. Each level finishes before
its consumers gather. Initialization and accumulation retain device order.

When evaluating a device directly, call `gather()` before `evaluateResidual()`.
Read `getCouplingResidual()` to inspect its contributions, or call `scatter()`
to add them to the connected balances. Call the root's `allocate()` after
changing connections.

## Modeling checklist

In current GridKit architecture each component model is implemented in six
files:
- `MyModel.cpp`: Basic compilation unit for the case when model does not
                 provide Jacobian.
- `MyModel.hpp`: Component model declaration.
- `MyModelData.hpp`: Definitions of model data including model parameters,
                     model connection ports and model outputs (monitored
                     variables), and its `MYMODEL_MANIFEST` holding their units,
                     symbols and descriptions.
- `MyModelDependencyTracking.cpp`: Compilation unit for Jacobian evaluation
                                   using dependency tracking data type (a.k.a
                                   tapeless automatic differentiation).
- `MyModelEnzyme.cpp`: Compilation unit for Jacobian evaluation with Enzyme.
- `MyModelImpl.hpp`: Actual model implementation.

In essence, a component model developer needs to implement model data
structures in `MyModelData.hpp` file and model equations in `MyModelImpl.hpp`
file. The remaining four files are just supporting infrastructure for
compilation and testing.

We recommend developers follow these steps when adding new component models:
1. Create a subdirectory within appropriate model family directory.
2. Create a README file in markdown format that contains all information
   needed to implement the model. Model READMEs use the following section
   order.
    1. Model title and a one- or two-sentence purpose
    2. `Notes` (optional)
    3. `Block Diagram` (optional)
    4. `Model Parameters`
       - `Parameter Validation`
       - `Model Derived Parameters`
    5. `Model Ports` lists each port's name, direction, and connection requirements.
    6. `Model Variables`
       - `Internal Variables`
         - `Differential`
         - `Algebraic`
       - `External Variables`
         - `Differential`
         - `Algebraic`
    7. `Model Equations`
       - `Internal Equations`
         - `Differential`
         - `Algebraic`
       - `External Equations`
    8. `Initialization`
       - `Initial Values` lists the [state file](STATE.md) fields in
         `<Model>InitialValues` order. Use one row per field with the columns
         `Symbol`, `Units`, `JSON`, `Description`, and `Default`.
       - `Input Initialization` (when applicable)
       - `Internal Initialization` (when applicable)
       - `Output Initialization` (when applicable)
       - `Initialization Validation` (when applicable)
    9. `Monitors`
    10. `Testing` (optional)
3. Create all six `MyModel*.*pp` implementation files and `CMakeLists.txt`
   file, which specifies build requirements (files to compile, files to
   include, libraries to link and location to install to). Ensure the code
   builds correctly.
    - You may want to start with a "dummy" implementation first to make sure
      the build and installation works correctly before proceeding to the
      implementation.
4. Create unit tests in `tests/UnitTests/PhasorDynamics` directory. The
   implementation consists of `MyModelTests.hpp` with implementation of
   individual unit tests, the test driver in `runMyModelTests.cpp`, and
   `CMakeLists.txt` with build and installation configuration of tests. Unit
   test should be include:
    1. Constructor tests (smoke tests).
    2. Residual evaluation test (substitute variables in the residual that
       check all computations in the residual function; avoid zeros and ones
       as inputs).
    3. Jacobian evaluation test (Enzyme generated Jacobian must match Jacobian
       created using dependency tracking variables).
    4. Initialization test (verify that component correctly sets initial
       values).
    5. Combined initialization and residual evaluation test (initialization
       should ensure residual evaluates to zero within prescribed tolerance).
5. Once model is tested, add it to the system composer. This requires following steps:
    1. Include `MyModel.hpp` in `ComponentLibrary.hpp` so `MyModel` is visible to
       `SystemModel`. Add its `visit` call to `ComponentLibrary::forEach`.
    2. Add the `MyModelData` vector to `SystemModelData.hpp` and pair it with its
       manifest in `visitDeviceData`.
    3. Modify `SystemModel.hpp` so that `MyModel` components can be connected by the
       system composer.
    4. Recommended: If applicable, add a smoke test to
       `tests/UnitTests/PhasorDynamics/SystemSingleComponentTests.hpp` for the
       basic construction of `MyModel` through `SystemModel`.
6. Recommended: Create an example in `examples/PhasorDynamics` using the new component.

## Input file parser

Aside from all of the modeling aspects, one additional part of
note is the experimental JSON parsing functionality which can take in a JSON
object (described in `INPUT_FORMAT.md`) and yields a system model. This
is implemented with the [nlohmann/json](https://github.com/nlohmann/json)
parser by adding a `from_json` function for each data structure of note
with the signature `void from_json(const nlohmann::json&, SomeType&)`.

The API reference for the `nlohmann::json` type passed in can be found
[here](https://json.nlohmann.me/api/basic_json) (as well as for the rest
of the library using the navigation on that page). Documentation for some
particular methods of note on this type are here:

- `.at`: https://json.nlohmann.me/api/basic_json/at/
- `.items`: https://json.nlohmann.me/api/basic_json/items/
- `.get_to`: https://json.nlohmann.me/api/basic_json/get_to/

One final thing to note is that the existing parsing code avoids the use
of the `operator[]` implementation on `nlohmann::json` due its lack of
bounds checking. Prefer the use of `.at`.
