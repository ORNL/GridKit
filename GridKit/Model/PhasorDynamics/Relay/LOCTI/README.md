# LOCTI

LOCTI is an inverse-time overcurrent relay that trips a line. A table of five
points defines the trip time and an optional directional element supervises the
pickup.

## Notes

- The current into the line is the negative of `ir` and `ii`, which are
  positive into the bus as published by a [Branch](../../Branch/README.md).
- The connections of `bus`, `ir`, and `ii` select the relay end. `direct` of 1
  or 2 enables the directional element at that end.
- `CharAng` is the parameter of the PowerWorld model DIRECLEN. The directional
  element has no voltage memory.
- The connections of `trip` select the branches that open, so `t3trip` must be
  0.
- A trip is permanent.

## Block Diagram

![LOCTI relay block diagram](../../../../../docs/Figures/PhasorDynamics/LOCTI/diagram.png)

Figure 1: LOCTI relay model. Figure courtesy of the
[PowerWorld LOCTI model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Line%20Relays%20LOCTI.htm).

## Model Parameters

Symbol              | Units     | JSON               | Description                               | Typical Value | Note
--------------------|-----------|--------------------|-------------------------------------------|---------------|--------------------------------
$n_\mathrm{mon}$    | [integer] | `Monitor`          | Monitor flag                              | 1             | 0: alarm only, 1: relay trips
$I_\mathrm{pickup}$ | [p.u.]    | `ThresholdCurrent` | Pickup current                            | 5.0           | System base
$T_\mathrm{dm}$     | [-]       | `Tdm`              | Time dial multiplier                      | 1.0           |
$T_\mathrm{B}$      | [s]       | `BreakerTime`      | Breaker time                              | 0.05          |
$M_1$               | [-]       | `M1`               | Multiple of the pickup current at point 1 | 1.5           |
$T_{\mathrm{m}1}$   | [s]       | `Tm1`              | Trip time at point 1                      | 16.0          |
$M_2$               | [-]       | `M2`               | Multiple of the pickup current at point 2 | 2.0           |
$T_{\mathrm{m}2}$   | [s]       | `Tm2`              | Trip time at point 2                      | 7.0           |
$M_3$               | [-]       | `M3`               | Multiple of the pickup current at point 3 | 3.0           |
$T_{\mathrm{m}3}$   | [s]       | `Tm3`              | Trip time at point 3                      | 3.0           |
$M_4$               | [-]       | `M4`               | Multiple of the pickup current at point 4 | 5.0           |
$T_{\mathrm{m}4}$   | [s]       | `Tm4`              | Trip time at point 4                      | 1.3           |
$M_5$               | [-]       | `M5`               | Multiple of the pickup current at point 5 | 10.0          |
$T_{\mathrm{m}5}$   | [s]       | `Tm5`              | Trip time at point 5                      | 0.7           |
$t_r$               | [s]       | `ResetTime`        | Reset time at zero current                | 20.0          |
$n_\mathrm{3w}$     | [integer] | `t3trip`           | Three-winding transformer trip flag       | 0             | Must be 0
$n_\mathrm{dir}$    | [integer] | `direct`           | Directional element flag                  | 0             | 0: none, 1: From end, 2: To end
$\theta_D$          | [deg]     | `CharAng`          | Characteristic angle                      | 60.0          | Current lags the voltage

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{B}, T_{\mathrm{m}k}\} \\
  n_\mathrm{mon} &\in \{0, 1\} \\
  I_\mathrm{pickup} &> 0 \\
  T_\mathrm{dm} &> 0 \\
  1 &< M_1 < M_2 < M_3 < M_4 < M_5 \\
  t_r &> 0 \\
  n_\mathrm{3w} &= 0 \\
  n_\mathrm{dir} &\in \{0, 1, 2\}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  s_A &= \begin{cases} 1 & n_\mathrm{mon} = 1 \\
  0 & \text{otherwise} \end{cases} \\
  s_D &= \begin{cases} 1 & n_\mathrm{dir} \ne 0 \\
  0 & \text{otherwise} \end{cases} \\
  \phi_D &= \dfrac{\pi}{180}\theta_D \\
  M_0 &= 1 \\
  T_{\mathrm{m}0} &= 3600 \\
  k_M &= 100 \\
  \delta_x &= 10^{-2} \\
  \epsilon_S &= 10^{-6} \\
  T_r &= 5 \times 10^{-3} \\
  T_s &= 5 \times 10^{-3}
\end{aligned}
```

$k_M$ scales the multiple of the pickup current in the curve. The reset stops
over the last $\delta_x$ of the travel.

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|------------------------------------------------
`bus`  | Bus    | Known | Terminal bus voltage
`ir`   | Input  | Known | Measured current, real component; required
`ii`   | Input  | Known | Measured current, imaginary component; required
`trip` | Output | Known | Trip command; required

## Model Variables

### Internal Variables

#### Differential

Symbol         | Units | Description                         | Note
---------------|-------|-------------------------------------|------------------------
$x$            | [-]   | Normalized relay travel             |
$s$            | [-]   | Trip command                        | Before the breaker time
$x_\mathrm{B}$ | [-]   | Normalized breaker timer            |
$s_\mathrm{B}$ | [-]   | Trip command after the breaker time | Before the monitor flag

#### Algebraic

None.

### External Variables

#### Differential

None.

#### Algebraic

Symbol | Units  | Description                           | Note
-------|--------|---------------------------------------|----------------------------------------
$V_r$  | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$  | [p.u.] | Terminal voltage, imaginary component | Bus input
$I_r$  | [p.u.] | Measured current, real component      | Signal port `ir`; positive into the bus
$I_i$  | [p.u.] | Measured current, imaginary component | Signal port `ii`; positive into the bus

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`latch`](../../../../CommonMath.md#latch), [`linseg`](../../../../CommonMath.md#linear-segment), [`sigmoid`](../../../../CommonMath.md#logistic-function).

$P$ and $Q$ are the power from the bus into the line.

```math
\begin{aligned}
  P &= -(V_r I_r + V_i I_i) \\
  Q &= -(V_i I_r - V_r I_i) \\
  S &= \sqrt{P^2 + Q^2 + \epsilon_S^2} \\
  d_D &= \dfrac{1}{S}(P\cos\phi_D + Q\sin\phi_D) \\
  p_D &= 1 - s_D\left[1 - \sigma(d_D)\right] \\
  d &= \dfrac{p_D}{I_\mathrm{pickup}^2}(I_r^2 + I_i^2) - 1 \\
  p &= \sigma(d) \\
  M &= \sqrt{1 + p\,d} \\
  T_M &= T_{\mathrm{m}0} + \sum_{k=0}^{4} \text{linseg}(k_M M;\, k_M M_k, k_M M_{k+1}, T_{\mathrm{m},k+1} - T_{\mathrm{m}k}) \\
  f_x &= \dfrac{1}{T_\mathrm{dm}}\left[\dfrac{p}{T_M} + \dfrac{1}{t_r}(1 - p)d\dfrac{x}{\sqrt{x^2 + \delta_x^2}}\right] \\
  f_\mathrm{B} &= \dfrac{s}{T_\mathrm{B}} - \dfrac{1}{T_r}(1 - s)x_\mathrm{B}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x} + (1 - s)\,\text{antiwindup}(x, f_x;\, 0, 1) \\
  0 &= -\dot{s} + \dfrac{1}{T_s}\text{latch}(s, \sigma(x - 1), 0) \\
  0 &= -\dot{x}_\mathrm{B} + \text{antiwindup}(x_\mathrm{B}, f_\mathrm{B};\, 0, 1) \\
  0 &= -\dot{s}_\mathrm{B} + \dfrac{1}{T_s}\text{latch}(s_\mathrm{B}, \sigma(x_\mathrm{B} - 1), 0)
\end{aligned}
```

#### Algebraic

None.

### External Equations

```math
s_\mathrm{trip} = s_A s_\mathrm{B}
```

## Initialization

### Initial Values

Symbol            | Units  | JSON   | Description                           | Default
------------------|--------|--------|---------------------------------------|--------
$s_\mathrm{trip}$ | [-]    | `trip` | Trip command                          |
$I_r$             | [p.u.] | `ir`   | Measured current, real component      | 0.0
$I_i$             | [p.u.] | `ii`   | Measured current, imaginary component | 0.0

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
  x &\leftarrow 0 \\
  s &\leftarrow 0 \\
  x_\mathrm{B} &\leftarrow 0 \\
  s_\mathrm{B} &\leftarrow s_\mathrm{trip}
\end{aligned}
```

## Monitors

Monitor | Units  | Description                          | Note
--------|--------|--------------------------------------|-----------------------
`trip`  | [-]    | Trip command                         | $s_\mathrm{trip}$
`alarm` | [-]    | Trip command before the monitor flag | $s_\mathrm{B}$
`im`    | [p.u.] | Measured current magnitude           | $\sqrt{I_r^2 + I_i^2}$
`x`     | [-]    | Normalized relay travel              | $x$
