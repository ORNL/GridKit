# Mppt Model

`Mppt` tracks the maximum power point of a
[PvArray](../../Source/PvArray/README.md). The ripple of the converter gives
the slope of the power against the voltage, which moves the voltage reference.

## Block Diagram

None.

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$T_p$ | [s] | `Tp` | Voltage and power measurement time constant | Required, positive
$V_\epsilon$ | [V] | `Veps` | Voltage ripple below which the slope of the power is attenuated | Required, positive
$K_m$ | [V$^2$/s] | `Km` | Tracking gain | Required, positive
$K_P$ | [p.u./V] | `Kp` | Voltage proportional gain | Required, positive
$K_I$ | [p.u./(V s)] | `Ki` | Voltage integral gain | Required, positive

### Parameter Validation

```math
T_p, V_\epsilon, K_m, K_P, K_I > 0
```

### Model Derived Parameters

None.

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$v_+$ | `vpos` | Bus | [V] | Reads the positive terminal of the array | Adds no current
$v_-$ | `vneg` | Bus | [V] | Reads the negative terminal of the array | Adds no current
$i$ | `i` | Input | [A] | Current of the array | Scalar
$p^\mathrm{ref}$ | `pref` | Output | [p.u.] | Power order on the system base | Optional connection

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
$v$ | [V] | Measured voltage of the array |
$p$ | [p.u.] | Measured power of the array |
$v^\mathrm{ref}$ | [V] | Voltage reference |
$x$ | [p.u.] | Integral state |

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$p^\mathrm{ref}$ | [p.u.] | Power order |

### External Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$v_+$ | [V] | Voltage of the positive terminal | Bus voltage
$v_-$ | [V] | Voltage of the negative terminal | Bus voltage

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$i$ | [A] | Current of the array | Signal input

## Model Equations

```math
\begin{aligned}
\Delta v &= v_+ - v_- - v \\
\Delta p &= \dfrac{1}{S^\mathrm{base}}(v_+ - v_-)i - p
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
0 &= -\dfrac{\mathrm{d}v}{\mathrm{d}t} + \dfrac{1}{T_p}\Delta v \\
0 &= -\dfrac{\mathrm{d}p}{\mathrm{d}t} + \dfrac{1}{T_p}\Delta p \\
0 &= -\dfrac{\mathrm{d}v^\mathrm{ref}}{\mathrm{d}t} + \dfrac{K_m\,\Delta p\,\Delta v}{\Delta v^2 + V_\epsilon^2} \\
0 &= -\dfrac{\mathrm{d}x}{\mathrm{d}t} + K_I(v - v^\mathrm{ref})
\end{aligned}
```

#### Algebraic

```math
0 = -p^\mathrm{ref} + x + K_P(v - v^\mathrm{ref})
```

### External Equations

None.

## Initialization

Supply `i` and `pref`. The voltage reference starts at the voltage of the array.

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`v` | [V] | Measured voltage of the array |
`p` | [p.u.] | Measured power of the array on the system base |
`vref` | [V] | Voltage reference |
`x` | [p.u.] | Integral state |
`pref` | [p.u.] | Power order on the system base |
