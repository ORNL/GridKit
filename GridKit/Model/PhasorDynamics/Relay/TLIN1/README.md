# TLIN1

TLIN1 is a definite-time underfrequency or undervoltage relay that trips a
line.

## Notes

- `V1` is in per unit for both measured signals.
- The source does not define the values of `Flag`, so it must be 0.
- If the pickup clears before the trip, the timer resets. A trip is permanent.
- The connections of `trip` select the breakers that open, such as `trip1` and
  `trip2` of a [Branch](../../Branch/README.md).

## Block Diagram

![TLIN1 relay block diagram](../../../../../docs/Figures/PhasorDynamics/TLIN1/diagram.png)

Figure 1: TLIN1 relay model. Figure courtesy of the
[PowerWorld TLIN1 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Line%20Relays%20TLIN1.htm).

## Model Parameters

Symbol            | Units     | JSON    | Description                    | Typical Value | Note
------------------|-----------|---------|--------------------------------|---------------|-------------------------
$I_\mathrm{in}$   | [integer] | `Input` | Input signal                   | 1             | 0: frequency, 1: voltage
$I_\mathrm{flag}$ | [integer] | `Flag`  | Mode flag                      | 0             | Must be 0
$T_\mathrm{filt}$ | [s]       | `Tf`    | Input transducer time constant | 0.05          |
$V_1$             | [p.u.]    | `V1`    | Pickup level                   | 0.8           |
$T_1$             | [s]       | `T1`    | Pickup time                    | 0.5           |
$T_\mathrm{B}$    | [s]       | `Tcb1`  | Breaker time                   | 0.05          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{filt}, T_1, T_\mathrm{B}\} \\
  I_\mathrm{in} &\in \{0, 1\} \\
  I_\mathrm{flag} &= 0 \\
  0 &< V_1 < 1
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  s_V &= \begin{cases} 1 & I_\mathrm{in} = 1 \\
  0 & \text{otherwise} \end{cases} \\
  T_r &= 5 \times 10^{-3} \\
  T_s &= 5 \times 10^{-3}
\end{aligned}
```

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|-----------------------------------------------------------
`bus`  | Bus    | Known | Terminal bus voltage
`freq` | Input  | Known | Bus frequency, absolute per unit; required if `Input` is 0
`trip` | Output | Known | Trip command; required

## Model Variables

### Internal Variables

#### Differential

Symbol            | Units  | Description                         | Note
------------------|--------|-------------------------------------|-------------------------
$u_\mathrm{filt}$ | [p.u.] | Filtered voltage or frequency       |
$x$               | [-]    | Normalized timer                    |
$s$               | [-]    | Trip command                        | Before the breaker time
$x_\mathrm{B}$    | [-]    | Normalized breaker timer            |
$s_\mathrm{B}$    | [-]    | Trip command after the breaker time | Published through `trip`

#### Algebraic

None.

### External Variables

#### Differential

None.

#### Algebraic

Symbol | Units  | Description                           | Note
-------|--------|---------------------------------------|-------------------
$V_r$  | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$  | [p.u.] | Terminal voltage, imaginary component | Bus input
$f$    | [p.u.] | Bus frequency, absolute per unit      | Signal port `freq`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`latch`](../../../../CommonMath.md#latch), [`sigmoid`](../../../../CommonMath.md#logistic-function).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  u &= s_V E_C + (1 - s_V)f \\
  d &= \dfrac{1}{V_1^2 - 1}(u_\mathrm{filt}^2 - V_1^2) \\
  p &= \sigma(d) \\
  f_x &= \dfrac{p}{T_1} - \dfrac{1}{T_r}(1 - p)x \\
  f_\mathrm{B} &= \dfrac{s}{T_\mathrm{B}} - \dfrac{1}{T_r}(1 - s)x_\mathrm{B}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{u}_\mathrm{filt} + \dfrac{1}{T_\mathrm{filt}}(u - u_\mathrm{filt}) \\
  0 &= -\dot{x} + \text{antiwindup}(x, f_x;\, 0, 1) \\
  0 &= -\dot{s} + \dfrac{1}{T_s}\text{latch}(s, \sigma(x - 1), 0) \\
  0 &= -\dot{x}_\mathrm{B} + \text{antiwindup}(x_\mathrm{B}, f_\mathrm{B};\, 0, 1) \\
  0 &= -\dot{s}_\mathrm{B} + \dfrac{1}{T_s}\text{latch}(s_\mathrm{B}, \sigma(x_\mathrm{B} - 1), 0)
\end{aligned}
```

#### Algebraic

None.

### External Equations

None.

## Initialization

### Initial Values

Symbol         | Units  | JSON   | Description                      | Default
---------------|--------|--------|----------------------------------|--------
$s_\mathrm{B}$ | [-]    | `trip` | Trip command                     |
$f$            | [p.u.] | `freq` | Bus frequency, absolute per unit | 1.0

### Input Initialization

```math
\begin{aligned}
  V_r, V_i &\leftarrow \text{terminal bus voltage}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  u_\mathrm{filt} &\leftarrow u \\
  x &\leftarrow 0 \\
  s &\leftarrow 0 \\
  x_\mathrm{B} &\leftarrow 0
\end{aligned}
```

## Monitors

Monitor | Units  | Description                   | Note
--------|--------|-------------------------------|------------------
`trip`  | [-]    | Trip command                  | $s_\mathrm{B}$
`ufilt` | [p.u.] | Filtered voltage or frequency | $u_\mathrm{filt}$
`x`     | [-]    | Normalized timer              | $x$
