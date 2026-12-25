# Battery Model

`Battery` represents a constant voltage behind a resistance between two DC
buses.

## Block Diagram

None.

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$E$ | [V] | `E` | Open-circuit voltage | Required, positive
$R$ | [ohm] | `R` | Internal resistance | Required, positive

### Parameter Validation

```math
E, R > 0
```

### Model Derived Parameters

None.

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$v_+$, $i$ | `vpos` | Bus | [V], [A] | Positive terminal | Scalar
$v_-$, $-i$ | `vneg` | Bus | [V], [A] | Negative terminal | Scalar

## Submodels

None.

### Submodel Validation

None.

### Submodel Wiring

None.

## Model Variables

### Internal Variables

#### Differential

None.

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$i$ | [A] | Current out of the positive terminal |

### External Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$v_+$ | [V] | Voltage of the positive terminal | Bus voltage
$v_-$ | [V] | Voltage of the negative terminal | Bus voltage

#### Algebraic

None.

## Model Equations

### Internal Equations

#### Differential

None.

#### Algebraic

```math
0 = -R i + E - (v_+ - v_-)
```

### External Equations

```math
\begin{aligned}
i_+ &\leftarrow i \\
i_- &\leftarrow -i
\end{aligned}
```

## Initialization

Supply `i` as a constant that satisfies the internal equation.

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`i` | [A] | Current out of the positive terminal |
