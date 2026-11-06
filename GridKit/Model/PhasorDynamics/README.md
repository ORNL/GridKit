# Phasor dynamics

This directory contains an implementation of a system model using phasor
dynamics.

## Residual form

The native implementation is the fully implicit form
$F(t, y, \dot{y}) = 0$. All efforts are made to keep models Hessenberg
compliant, with $F = f(t, y) - M \dot{y}$ and $M$ the 0/1 diagonal given by
`tag()`. Differential equations are written as `-x_dot + rhs`, and algebraic
equations don't depend on $\dot{y}$. `HessenbergFormTests.hpp` checks this for
each component, so new models should add a case there.

Solvers based on the Hessenberg form call `setHessenbergForm(true)` on the
system model before `allocate()`. The system then evaluates $f$ and
$\partial f / \partial y$, and the solver applies $M$. IDA can also form $F$
from $f$ itself, with `Ida::setHessenbergForm(true)` (the `hessenberg_form`
study option).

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
    5. `Model Ports`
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
       - `Input Initialization` (when applicable)
       - `Internal Initialization` (when applicable)
       - `Output Initialization` (when applicable)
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
    2. Modify `SystemModelDataJSONParser.hpp` so that `MyModel` is recognized by the
       parser.
    3. Modify `SystemModelData.hpp` so that `MyModelData` is visible to the system
       model. Also add the new vector to the device type lists in
       `Partition/PartitionPlacement.cpp`.
    4. Modify `SystemModel.hpp` so that `MyModel` components can be connected by the
       system composer.
    5. Recommended: If applicable, add a smoke test to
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
