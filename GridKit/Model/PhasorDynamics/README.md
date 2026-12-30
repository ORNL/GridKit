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
`setDerivedParameters`, and `initializeMonitor` in that order where applicable.

Use `y`, `yp`, `w`, `f`, `h` order when binding vectors and declaring local
pointers. Declare only the pointers the function uses. Define fixed
indices once in the model header as private `static constexpr` members in
enum order. When two vectors share a name, qualify the index with the
vector, as in `Y_IR` and `H_IR`.

The equations omit the vectors they do not read. A static model omits `yp`
from its internal residual. Coupling terms that read only internal variables
omit `yp` and `w`. `Component` evaluates an out-of-service device, so the
model equations contain no service status.

When using `gatherInputs` and `setInputIndices`, place signal inputs first
in `ExternalVariables`, in `SignalInputs` order. Initialize their `w_` slots
from the device state. A disconnected input keeps this value.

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
its consumers gather. Each device
initializes from its own [state](STATE.md) and bus voltages. Connected inputs
are read during `gather()`. Accumulation retains device order.

When evaluating a device directly, call `gather()` before `evaluateResidual()`.
Read `getCouplingResidual()` to inspect its contributions, or call `scatter()`
to add them to the connected balances. Call the root's `allocate()` after
changing connections.

## Modeling checklist

Each model has six C++ files.

| File | Contents |
|------|----------|
| `MyModelData.hpp` | Data enums, parameters, ports, initial values and manifest |
| `MyModel.hpp` | Component declaration and vector indices |
| `MyModelImpl.hpp` | Initialization, equations, monitors and model-specific calculations |
| `MyModel.cpp` | Plain instantiations |
| `MyModelDependencyTracking.cpp` | Dependency tracking and CSR assembly |
| `MyModelEnzyme.cpp` | Sparse derivatives and COO assembly |

Declare the destructor in the model header and define it in `MyModelImpl.hpp`
where the variable monitor type is complete. Use the same residual functions
for direct evaluation and differentiation. See [TGOV1D](Governor/TGOV1D/Tgov1dImpl.hpp)
and its [Enzyme instantiation](Governor/TGOV1D/Tgov1dEnzyme.cpp).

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
3. Add the model directory to the family `CMakeLists.txt`. In the model
   directory call `gridkit_add_phasor_model(target MyModel SIGNALS)`. Omit
   `SIGNALS` for a model with only bus ports.
4. Add tests in `tests/UnitTests/PhasorDynamics`. Register the
   `runMyModelTests.cpp` driver in `CMakeLists.txt` and put the tests in
   `MyModelTests.hpp`. Check construction, initial values, the residual at
   rest and individual rows away from equilibrium. Compare Enzyme and
   dependency-tracking Jacobians.
5. Register the model.
    1. Expose the model's manifest as `static constexpr const auto& manifest`
       and take the data type's `View` in the constructor.
    2. Instantiate `deviceEntry` alongside the model in its plain, Enzyme and
       dependency-tracking sources. See [Genrou.cpp](SynchronousMachine/GENROU/Genrou.cpp).
    3. Forward declare the model and add its entry to the table in
       `DeviceLibraryImpl.hpp`. Table order determines system vector order.
    4. Exercise the model in `tests/UnitTests/PhasorDynamics/ModelLibrary.case.json`
       and supply its operating point in `ModelLibrary.state.json`.
6. If useful, add an example in `examples/PhasorDynamics`.

## Building a case in C++

`SystemModelData::devices` stores devices in case order. Each manifest defines
the slots for that class. Use the model's enums to set fields and select
monitors. Each model checks its required fields and supplies defaults for
optional fields.

```cpp
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/GenrouData.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>

int main()
{
  using namespace GridKit::PhasorDynamics;

  SystemModelData<> data;
  auto machine = data.add(GENROU_MANIFEST, "G1");
  machine.set(GenrouBuses::bus, 1);
  machine.set(GenrouParameters::H, 3.0);
  machine.monitor(GenrouMonitorableVariables::speed);
}
```

To reuse standalone `GenrouData`, call `data.add(GENROU_MANIFEST, genrou_data)`.
To read a device, use `GENROU_MANIFEST.view(data.devices.at(0))`. The view
borrows the device's fields. Finish adding devices before taking a view.

## Input file parser

[SystemModelDataJSONParser.hpp](SystemModelDataJSONParser.hpp) reads the
[case file](INPUT_FORMAT.md) with [nlohmann/json](https://json.nlohmann.me/api/basic_json/).
The case, state and monitor readers resolve field names against the same
manifest. System construction calls the factory for each device and connects
its bus and signal ports.

Use [`.at()`](https://json.nlohmann.me/api/basic_json/at/) for required
fields so missing keys are reported.
