# DcPowerControl Model

`DcPowerControl` regulates the power from the low side of a
[DcDc](../../Converter/DcDc/README.md) by its duty ratio.

## Block Diagram

None.

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$T_p$ | [s] | `Tp` | Power measurement time constant | Required, positive
$K_P$ | [-] | `Kp` | Proportional gain | Required, positive
$K_I$ | [1/s] | `Ki` | Integral gain | Required, positive

### Parameter Validation

```math
T_p, K_P, K_I > 0
```

### Model Derived Parameters

None.

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$v_\mathrm{low}$ | `vlow` | Bus | [V] | Reads the low side of the converter | Adds no current
$v_-$ | `vneg` | Bus | [V] | Reads the negative rail of the DC link | Adds no current
$i$ | `i` | Input | [A] | Current from the low side | Scalar
$p^\mathrm{ref}$ | `pref` | Input | [p.u.] | Power order from the low side on the system base | Scalar
$d$ | `duty` | Output | [-] | Duty ratio of the upper switch | Optional connection

## Submodels

None.

### Submodel Validation

None.

### Submodel Wiring

None.

## Model Variables

### Internal Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$p$ | [p.u.] | Measured power from the low side |
$x$ | [-] | Integral state |

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$d$ | [-] | Duty ratio of the upper switch |

### External Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$v_\mathrm{low}$ | [V] | Voltage of the low side | Bus voltage
$v_-$ | [V] | Voltage of the negative rail | Bus voltage

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$i$ | [A] | Current from the low side | Signal input
$p^\mathrm{ref}$ | [p.u.] | Power order from the low side on the system base | Signal input

## Model Equations

The limit uses the shared [clamp](../../../../../CommonMath.md#clamp).

### Internal Equations

#### Differential

```math
\begin{aligned}
0 &= -\dfrac{\mathrm{d}p}{\mathrm{d}t}
     + \dfrac{1}{T_p}\left(\dfrac{1}{S^\mathrm{base}}(v_\mathrm{low} - v_-)i - p\right) \\
0 &= -\dfrac{\mathrm{d}x}{\mathrm{d}t} + \dfrac{K_I}{K_P}(d - x)
\end{aligned}
```

#### Algebraic

```math
0 = -d + \min\left(\max\left(x + K_P(p - p^\mathrm{ref}),\; 0\right),\; 1\right)
```

### External Equations

None.

## Initialization

Supply all signal inputs and `duty`, at zero power error.

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`p` | [p.u.] | Measured power from the low side on the system base |
`x` | [-] | Integral state |
`duty` | [-] | Duty ratio of the upper switch |
