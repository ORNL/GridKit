# SignalConnector

Signal connectors provide scalar and vector connections between model
components. Components attach external inputs to signal connectors and assign
internal outputs to signal connectors through `SignalPorts`.

The source owns the variables and their global indices. A vector outlet links
a contiguous block of both. An inlet requests the indices for its expected
width when the system assembles its input map.

## Model Parameters

Symbol      | Units | JSON        | Description                           | Typical Value | Note
------------|-------|-------------|---------------------------------------|---------------|-----
`signal_id` | [-]   | `signal_id` | Unique identifier for the signal connector |               |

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
