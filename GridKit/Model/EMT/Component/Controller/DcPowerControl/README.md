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
$K_I$ | $[\mathrm{s}^{-1}]$ | `Ki` | Integral gain | Required, positive

### Parameter Validation

```math
\begin{aligned}
T_p &> 0 \\
K_P, K_I &> 0
\end{aligned}
```

### Model Derived Parameters

None.

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$v_\mathrm{low}$ | `vlow` | Bus | [V] | Reads the low side of the converter | Adds no current
$v_-$ | `vneg` | Bus | [V] | Reads the negative rail of the DC link | Adds no current
$i$ | `i` | Input | [A] | Current from the low side | Optional connection
$p^\mathrm{ref}$ | `pref` | Input | [p.u.] | Power order from the low side on the system base | Optional connection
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
$p$ | [p.u.] | Measured power from the low side on the system base |
$x$ | [-] | Integral state |

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$d$ | [-] | Duty ratio of the upper switch |

### External Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$v_\mathrm{low}$ | [V] | Voltage of the low side | A residual uses $\mathrm{d}v_\mathrm{low}/\mathrm{d}t$
$v_-$ | [V] | Voltage of the negative rail | A residual uses $\mathrm{d}v_-/\mathrm{d}t$

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$v_\mathrm{low}$ | [V] | Voltage of the low side | No residual uses $\mathrm{d}v_\mathrm{low}/\mathrm{d}t$
$v_-$ | [V] | Voltage of the negative rail | No residual uses $\mathrm{d}v_-/\mathrm{d}t$
$i$ | [A] | Current from the low side | Signal input
$p^\mathrm{ref}$ | [p.u.] | Power order from the low side on the system base | Signal input

## Model Equations

### Internal Equations

#### Differential

With the system power base $S^\mathrm{sys}$ [VA],

```math
\begin{aligned}
0 &= -\dfrac{\mathrm{d}p}{\mathrm{d}t}
     + \dfrac{1}{T_p}\left(\dfrac{1}{S^\mathrm{sys}}(v_\mathrm{low} - v_-)i - p\right) \\
0 &= -\dfrac{\mathrm{d}x}{\mathrm{d}t} + \dfrac{K_I}{K_P}(d - x)
\end{aligned}
```

#### Algebraic

A higher duty ratio reduces the power from the low side. The limit uses the
shared [clamp](../../../../../CommonMath.md#clamp):

```math
0 = -d + \text{clamp}\left(x + K_P(p - p^\mathrm{ref});\; 0, 1\right)
```

### External Equations

None.

## Initialization

### Initial Values

Symbol | Units | JSON | Description | Default
------ | ----- | ---- | ----------- | -------
$i$ | [A] | `i` | Current from the low side | Required
$p^\mathrm{ref}$ | [p.u.] | `pref` | Power order from the low side on the system base | Required
$d$ | [-] | `duty` | Duty ratio of the upper switch | Required

### Initialization Validation

Supply `i`, `pref` and `duty` as constants. The measured power is that of the
low side and must equal `pref`, and the integral state starts at `duty`.

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`p` | [p.u.] | Measured power from the low side on the system base |
`x` | [-] | Integral state |
`duty` | [-] | Duty ratio of the upper switch | Output
