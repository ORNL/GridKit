# OOSLEN

OOSLEN is an out-of-step relay that trips a line. It times the travel of the
apparent impedance through three circle, lens, or tomato zones.

## Notes

- The current into the line is the negative of `ir` and `ii`, which are
  positive into the bus as published by a [Branch](../../Branch/README.md).
- The source does not order the zones. Zone 3 is taken as the outer zone and
  zone 1 as the inner zone.
- Inward travel trips in zone 1 after the times of zones 3, 2, and 1. Outward
  travel trips in zone 3 after the times of zones 1, 2, and 3.
- `Type` 0 and 1 time a zone without its inner zone, 10 and 11 the whole zone.
- The sequence resets when the impedance leaves zone 3. A trip is permanent.
- The connections of `trip` select the branches that open.

## Block Diagram

![OOSLEN relay block diagram](../../../../../docs/Figures/PhasorDynamics/OOSLEN/diagram.png)

Figure 1: OOSLEN relay model. Figure courtesy of the
[PowerWorld OOSLEN model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Line%20Relays%20OOSLEN.htm).

## Model Parameters

Symbol            | Units     | JSON     | Description             | Typical Value | Note
------------------|-----------|----------|-------------------------|---------------|--------------------------------------------
$n_\mathrm{mon}$  | [integer] | `NoTrip` | No-trip flag            | 0             | Positive: alarm only
$n_\mathrm{typ}$  | [integer] | `Type`   | Sequence type           | 0             | 0, 10: outward travel, 1, 11: inward travel
$T_\mathrm{B}$    | [s]       | `Tcb`    | Breaker time            | 0.05          |
$\theta_1$        | [deg]     | `Ang1`   | Angle of zone 1         | 80.0          |
$Z_{\mathrm{f}1}$ | [p.u.]    | `Rf1`    | Forward reach of zone 1 | 0.06          | System base
$Z_{\mathrm{r}1}$ | [p.u.]    | `Rr1`    | Reverse reach of zone 1 | 0.02          | System base; positive for backward reach
$Z_{\mathrm{w}1}$ | [p.u.]    | `Wt1`    | Total width of zone 1   | 0.06          | System base; 0: circle
$T_1$             | [s]       | `T1`     | Pickup time of zone 1   | 0.02          |
$\theta_2$        | [deg]     | `Ang2`   | Angle of zone 2         | 80.0          |
$Z_{\mathrm{f}2}$ | [p.u.]    | `Rf2`    | Forward reach of zone 2 | 0.09          | System base
$Z_{\mathrm{r}2}$ | [p.u.]    | `Rr2`    | Reverse reach of zone 2 | 0.04          | System base; positive for backward reach
$Z_{\mathrm{w}2}$ | [p.u.]    | `Wt2`    | Total width of zone 2   | 0.10          | System base; 0: circle
$T_2$             | [s]       | `T2`     | Pickup time of zone 2   | 0.03          |
$\theta_3$        | [deg]     | `Ang3`   | Angle of zone 3         | 80.0          |
$Z_{\mathrm{f}3}$ | [p.u.]    | `Rf3`    | Forward reach of zone 3 | 0.12          | System base
$Z_{\mathrm{r}3}$ | [p.u.]    | `Rr3`    | Reverse reach of zone 3 | 0.06          | System base; positive for backward reach
$Z_{\mathrm{w}3}$ | [p.u.]    | `Wt3`    | Total width of zone 3   | 0.15          | System base; 0: circle
$T_3$             | [s]       | `T3`     | Pickup time of zone 3   | 0.03          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{B}, T_k\} \\
  n_\mathrm{typ} &\in \{0, 1, 10, 11\} \\
  Z_{\mathrm{f}k} + Z_{\mathrm{r}k} &> 0 \\
  Z_{\mathrm{w}k} &\ge 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  s_A &= \begin{cases} 1 & n_\mathrm{mon} \le 0 \\
  0 & \text{otherwise} \end{cases} \\
  s_O &= \begin{cases} 1 & n_\mathrm{typ} \in \{0, 10\} \\
  0 & \text{otherwise} \end{cases} \\
  s_W &= \begin{cases} 1 & n_\mathrm{typ} \in \{10, 11\} \\
  0 & \text{otherwise} \end{cases} \\
  \phi_k &= \dfrac{\pi}{180}\theta_k \\
  r_k &= \dfrac{1}{2}(Z_{\mathrm{f}k} + Z_{\mathrm{r}k}) \\
  c_k &= \dfrac{1}{2}(Z_{\mathrm{f}k} - Z_{\mathrm{r}k}) \\
  \kappa_k &= \begin{cases} \dfrac{1}{2Z_{\mathrm{w}k}}(Z_{\mathrm{w}k}^2 - 4r_k^2) & Z_{\mathrm{w}k} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  \epsilon_S &= 10^{-6} \\
  T_r &= 5 \times 10^{-3} \\
  T_s &= 5 \times 10^{-3}
\end{aligned}
```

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
---------------|-------|-------------------------------------|----------------------------------------
$x_k$          | [-]   | Normalized timer k                  | k = 1, 2, 3
$y_1$          | [-]   | First step of the sequence          | Zone 1 with $s_O = 1$, otherwise zone 3
$y_2$          | [-]   | Second step of the sequence         | Zone 2
$s$            | [-]   | Trip command                        | Before the breaker time
$x_\mathrm{B}$ | [-]   | Normalized breaker timer            |
$s_\mathrm{B}$ | [-]   | Trip command after the breaker time | Before the no-trip flag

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

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`latch`](../../../../CommonMath.md#latch), [`sigmoid`](../../../../CommonMath.md#logistic-function).

$P$ and $Q$ are the power from the bus into the line. $A_k$ and $N_k$ are the
components of the apparent impedance along and normal to the angle of the zone,
multiplied by the squared current.

```math
\begin{aligned}
  P &= -(V_r I_r + V_i I_i) \\
  Q &= -(V_i I_r - V_r I_i) \\
  E_C^2 &= V_r^2 + V_i^2 \\
  I_m^2 &= I_r^2 + I_i^2 \\
  A_k &= P\cos\phi_k + Q\sin\phi_k \\
  N_k &= Q\cos\phi_k - P\sin\phi_k \\
  D_k &= E_C^2 + c_k^2 I_m^2 - 2c_k A_k \\
  d_k &= \dfrac{1}{D_k + r_k^2 I_m^2 + \epsilon_S}\left(r_k^2 I_m^2 - D_k + \kappa_k\sqrt{N_k^2 + \epsilon_S^2} - \epsilon_S\right) \\
  p_k &= \sigma(d_k) \\
  q_1 &= p_1 \\
  q_2 &= p_2\left[1 - (1 - s_W)p_1\right] \\
  q_3 &= p_3\left[1 - (1 - s_W)p_2\right] \\
  f_k &= \dfrac{q_k}{T_k} - \dfrac{1}{T_r}(1 - q_k)x_k \\
  z_k &= \sigma(x_k - 1) \\
  a_1 &= s_O z_1 + (1 - s_O)z_3 \\
  a_2 &= y_1 z_2(1 - s_O p_1) \\
  a &= y_2\left[s_O z_3(1 - p_2) + (1 - s_O)z_1\right] \\
  f_\mathrm{B} &= \dfrac{s}{T_\mathrm{B}} - \dfrac{1}{T_r}(1 - s)x_\mathrm{B}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_k + \text{antiwindup}(x_k, f_k;\, 0, 1) \quad k = 1, 2, 3 \\
  0 &= -\dot{y}_1 + \dfrac{1}{T_s}\text{latch}(y_1, a_1, 1 - p_3) \\
  0 &= -\dot{y}_2 + \dfrac{1}{T_s}\text{latch}(y_2, a_2, 1 - p_3) \\
  0 &= -\dot{s} + \dfrac{1}{T_s}\text{latch}(s, a, 0) \\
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
  x_k &\leftarrow 0 \\
  y_1, y_2 &\leftarrow 0 \\
  s &\leftarrow 0 \\
  x_\mathrm{B} &\leftarrow 0 \\
  s_\mathrm{B} &\leftarrow s_\mathrm{trip}
\end{aligned}
```

## Monitors

Monitor      | Units | Description                          | Note
-------------|-------|--------------------------------------|------------------
`trip`       | [-]   | Trip command                         | $s_\mathrm{trip}$
`alarm`      | [-]   | Trip command before the no-trip flag | $s_\mathrm{B}$
`x1` to `x3` | [-]   | Normalized timer k                   | $x_k$
