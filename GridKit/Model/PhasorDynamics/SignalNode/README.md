# SignalNode

Signal nodes provide scalar connection points between phasor-dynamics
components. Components attach external inputs to signal nodes and assign
internal outputs to signal nodes through `SignalPorts`.

A linked signal node references a component variable or a system input.
Use `addSignalInput` before allocation to drive an unassigned signal with a
function of time in seconds.

```cpp
using GridKit::Utilities::Interpolation;
const auto voltage = GridKit::Utilities::readCSV("voltage.csv");
sys.addSignalInput(3, Interpolation::pchip(voltage.at("t"), voltage.at("vr_history")));
sys.addSignalInput(4, [](double t) { return 0.01 * std::sin(t); });
sys.allocate();
```

The system evaluates each input at the requested time, including during solver
retries. Components can read these inputs but cannot change their initial values.

## Model Parameters

Symbol      | Units | JSON        | Description                           | Typical Value | Note
------------|-------|-------------|---------------------------------------|---------------|-----
`signal_id` | [-]   | `signal_id` | Unique identifier for the signal node |               |

### Parameter Validation

None.

### Model Derived Parameters

None.

## Model Ports

None.

## Model Variables

### Internal Variables

#### Differential

None.

#### Algebraic

None.

### External Variables

#### Differential

None.

#### Algebraic

None.

## Model Equations

### Internal Equations

#### Differential

None.

#### Algebraic

None.

### External Equations

None.

## Initialization

None.

## Monitors

None.
