# DcDc Model

`DcDc` represents a half-bridge DC-DC converter with an inductor on its low
side. The upper switch connects the inductor to the positive rail and the
lower switch to the negative rail. The low side is referenced to the negative
rail, and power flows in both directions.

## Block Diagram

None.

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$R$ | [ohm] | `R` | Inductor resistance | Nonnegative
$L$ | [H] | `L` | Inductance | Required, positive

### Parameter Validation

```math
L > 0, \qquad R \ge 0
```

### Model Derived Parameters

None.

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$v_+$, $i_+$ | `vpos` | Bus | [V], [A] | Positive rail of the DC link | Scalar
$v_-$, $i_-$ | `vneg` | Bus | [V], [A] | Negative rail of the DC link | Scalar
$v_\mathrm{low}$, $i_\mathrm{low}$ | `vlow` | Bus | [V], [A] | Low side | Scalar
$d$ | `duty` | Input | [-] | Duty ratio of the upper switch | Scalar
$i$ | `i` | Output | [A] | Inductor current toward the switches | Optional connection

The duty ratio may come from
[DcPowerControl](../../Controller/DcPowerControl/README.md).

## Submodels

Symbol | Description | Type | Order | JSON | Inputs | Outputs
------ | ----------- | ---- | ----- | ---- | ------ | -------
$\mathbf{p}$ | Pulse-width modulation | [PWM](../../../Operators/Modulation/PWM/README.md) | $0$ | `pwm` | $\mathbb{R}$ | $\mathbb{R}$

### Submodel Validation

None.

### Submodel Wiring

```math
s \leftarrow \mathbf{p}[2d - 1]
```

## Model Variables

### Internal Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$i$ | [A] | Inductor current toward the switches |

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$s$ | [-] | Switching function of the upper switch |

### External Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$v_+$ | [V] | Voltage of the positive rail | Bus voltage
$v_-$ | [V] | Voltage of the negative rail | Bus voltage
$v_\mathrm{low}$ | [V] | Voltage of the low side | Bus voltage

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$d$ | [-] | Duty ratio of the upper switch | Signal input

## Model Equations

### Internal Equations

#### Differential

```math
0 = -L\dfrac{\mathrm{d}i}{\mathrm{d}t} - R i + v_\mathrm{low} - v_- - s(v_+ - v_-)
```

#### Algebraic

```math
0 = -s + p(2d - 1, t)
```

### External Equations

```math
\begin{aligned}
i_+ &\leftarrow s\,i \\
i_- &\leftarrow (1 - s)\,i \\
i_\mathrm{low} &\leftarrow -i
\end{aligned}
```

## Initialization

Supply `duty` and `i` as constants. The switching function at the initial time
sets the slope of `i` and the currents that the rails must balance.

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`i` | [A] | Inductor current toward the switches |
`s` | [-] | Switching function of the upper switch |
