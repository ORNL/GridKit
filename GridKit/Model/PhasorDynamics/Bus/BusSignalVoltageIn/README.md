# BusSignalVoltageIn

`BusSignalVoltageIn` is the mirror image of `BusSignalVoltageOut`. Its
voltage is read directly from input signals, and the sum of current
injections from components attached to it is published on output signals.
The bus stores no voltage of its own and has no unknowns and no equations.

## Notes

- Signal ports must be connected before `allocate()` is called. The signal outlets
  are linked to the current sums in `allocate()`.
- Both voltage inlets are mandatory. `verify()` reports an error if a
  voltage inlet is not connected or not linked, or if a
  connected outlet is not linked. Reading the voltage through an unlinked inlet
  throws. No default voltage is ever used.
- The current sums are complete only after all attached components have
  evaluated their residuals. Consumers of `ir` and `ii` must be evaluated
  after them. Within one system the Jacobian includes the derivatives of
  all contributions to the published sums.
- Current entering the bus has positive sign.

## Model Parameters

Same as `Bus`.

## Model Ports

Name | Port   | Description
-----|--------|------------
`vr` | Input  | Required real bus voltage $V_r$
`vi` | Input  | Required imaginary bus voltage $V_i$
`ir` | Output | Sum of real current injections $I_r$
`ii` | Output | Sum of imaginary current injections $I_i$

All signals use per-unit values.

## Model Variables

### Internal Variables

None.

### External Variables

#### Algebraic

Symbol | Units  | Description                                   | Note
-------|--------|-----------------------------------------------|-----
$V_r$  | [p.u.] | Bus voltage, real component from port `vr`      |
$V_i$  | [p.u.] | Bus voltage, imaginary component from port `vi` |

## Model Equations

### Internal Equations

None. The published outputs are

```math
\begin{aligned}
I_r &= \sum_{d \in \mathcal{D}} I_{r,d} \\
I_i &= \sum_{d \in \mathcal{D}} I_{i,d}
\end{aligned}
```

where $\mathcal{D}$ is the set of devices attached directly to the bus.
`Vr()` and `Vi()` return the connected signal value by reference.

## Initialization

### Initial Values

Symbol | Units  | JSON | Description           | Default
-------|--------|------|-----------------------|--------
$V_r$  | [p.u.] | `Vr` | Real bus voltage      |
$V_i$  | [p.u.] | `Vi` | Imaginary bus voltage |

### Input Initialization

The `vr` and `vi` signals supply the voltage. The bus ignores the stored
`Vr` and `Vi` values and resets the current sums to zero.

## Monitors

Same as `Bus`.

## Testing

Unit tests in `tests/UnitTests/PhasorDynamics/BusSignalVoltageInTests.hpp`
cover construction, voltage inputs, current output accumulation and reset,
verification of unlinked inputs, and dependency-tracking derivatives.
