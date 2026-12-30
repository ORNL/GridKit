# TIOCRS

TIOCRS is an inverse-time overcurrent relay that trips a line. The trip time
follows an IEEE, IEC, or IAC curve. An optional directional element and an
optional load encroachment element supervise the pickup.

## Notes

- The current into the line is the negative of `ir` and `ii`, which are
  positive into the bus as published by a [Branch](../../Branch/README.md).
- The connections of `bus`, `ir`, and `ii` select the relay end. `direct` of 1
  or 2 enables the directional element at that end.
- `CharAng` is the parameter of the PowerWorld model DIRECLEN. The directional
  element has no voltage memory.
- `func` to `NLAR` are the parameters of the PowerWorld model RELODEN. The
  angles are counterclockwise from the positive resistance axis, so `NLAF` is
  negative and `NLAR` exceeds `PLAR`.
- The connections of `trip` select the branches that open, so `t3trip` must be
  0.
- One timer covers the relay travel, $0 \le x \le 1$, and the breaker time,
  $1 \le x \le 2$. A trip is permanent.

## Block Diagram

![TIOCRS relay block diagram](../../../../../docs/Figures/PhasorDynamics/TIOCRS/diagram.png)

Figure 1: TIOCRS relay model. Figure courtesy of the
[WECC TIOCRS model specification](https://www.wecc.org/sites/default/files/documents/meeting/2024/Directional-Overcurrent-Relay-Model-Spec-2013-10-03.pdf).

## Model Parameters

Symbol               | Units     | JSON               | Description                         | Typical Value | Note
---------------------|-----------|--------------------|-------------------------------------|---------------|--------------------------------------
$V_\mathrm{base}$    | [kV]      | `kv`               | Nominal bus voltage                 | 230.0         |
$n_\mathrm{mon}$     | [integer] | `Monitor`          | Monitor flag                        | 1             | 0: alarm only, 1: relay trips
$n_\mathrm{crv}$     | [integer] | `CurveType`        | Curve type                          | 1             | 1: IEEE C37.112, 2: IEC 255-4, 3: IAC
$I_\mathrm{th}$      | [A]       | `ThresholdCurrent` | Pickup current                      | 2000.0        |
$T_\mathrm{B}$       | [s]       | `BreakerTime`      | Breaker time                        | 0.05          |
$T_\mathrm{dm}$      | [-]       | `Tdm`              | Time dial multiplier                | 1.0           |
$t_r$                | [s]       | `ResetTime`        | Reset time at zero current          | 21.6          |
$\alpha$             | [-]       | `p`                | Curve exponent                      | 2.0           | Curve types 1 and 2
$A$                  | [s]       | `A`                | Curve coefficient A                 | 19.61         |
$B$                  | [s]       | `B`                | Curve coefficient B                 | 0.491         | Curve types 1 and 3
$C$                  | [-]       | `C`                | Curve coefficient C                 | 0.0           | Curve type 3
$D$                  | [s]       | `D`                | Curve coefficient D                 | 0.0           | Curve type 3
$E$                  | [s]       | `E`                | Curve coefficient E                 | 0.0           | Curve type 3
$n_\mathrm{3w}$      | [integer] | `t3trip`           | Three-winding transformer trip flag | 0             | Must be 0
$n_\mathrm{dir}$     | [integer] | `direct`           | Directional element flag            | 0             | 0: none, 1: From end, 2: To end
$\theta_D$           | [deg]     | `CharAng`          | Characteristic angle                | 60.0          | Current lags the voltage
$n_\mathrm{le}$      | [integer] | `func`             | Load encroachment flag              | 0             | 2 and 3: used, 0 and 1: not used
$Z_\mathrm{F}$       | [Ohm]     | `Rf`               | Forward load impedance              | 100.0         | Primary value
$Z_\mathrm{R}$       | [Ohm]     | `Rr`               | Reverse load impedance              | 100.0         | Primary value
$\theta_\mathrm{PF}$ | [deg]     | `PLAF`             | Positive forward load angle         | 30.0          |
$\theta_\mathrm{NF}$ | [deg]     | `NLAF`             | Negative forward load angle         | -30.0         |
$\theta_\mathrm{PR}$ | [deg]     | `PLAR`             | Positive reverse load angle         | 150.0         |
$\theta_\mathrm{NR}$ | [deg]     | `NLAR`             | Negative reverse load angle         | 210.0         |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{B}\} \\
  V_\mathrm{base} &> 0 \\
  n_\mathrm{mon} &\in \{0, 1\} \\
  n_\mathrm{crv} &\in \{1, 2, 3\} \\
  I_\mathrm{th} &> 0 \\
  T_\mathrm{dm} &> 0 \\
  t_r &> 0 \\
  A, \alpha &> 0 \quad \text{if } n_\mathrm{crv} \le 2 \\
  B &\ge 0 \quad \text{if } n_\mathrm{crv} = 1 \\
  C &< 1 \quad \text{if } n_\mathrm{crv} = 3 \\
  T_M &> 0 \quad \text{if } n_\mathrm{crv} = 3, \text{ for } 1 \le M \le M^{\max} \\
  n_\mathrm{3w} &= 0 \\
  n_\mathrm{dir} &\in \{0, 1, 2\} \\
  n_\mathrm{le} &\in \{0, 1, 2, 3\} \\
  Z_\mathrm{F}, Z_\mathrm{R} &> 0 \\
  0 &\le \theta_\mathrm{PF} - \theta_\mathrm{NF} \le 180 \\
  0 &\le \theta_\mathrm{NR} - \theta_\mathrm{PR} \le 180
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
  s_L &= \begin{cases} 1 & n_\mathrm{le} \ge 2 \\
  0 & \text{otherwise} \end{cases} \\
  s_\mathrm{IEEE} &= \begin{cases} 1 & n_\mathrm{crv} = 1 \\
  0 & \text{otherwise} \end{cases} \\
  s_\mathrm{IAC} &= \begin{cases} 1 & n_\mathrm{crv} = 3 \\
  0 & \text{otherwise} \end{cases} \\
  I_\mathrm{pickup} &= \dfrac{\sqrt{3}\,V_\mathrm{base}}{10^3 S^\mathrm{sys}}I_\mathrm{th} \\
  z_j &= \dfrac{S^\mathrm{sys}}{V_\mathrm{base}^2}Z_j \quad j \in \{\mathrm{F}, \mathrm{R}\} \\
  \phi_j &= \dfrac{\pi}{180}\theta_j \quad j \in \{D, \mathrm{PF}, \mathrm{NF}, \mathrm{PR}, \mathrm{NR}\} \\
  M^{\max} &= 30 \\
  \delta_x &= 10^{-2} \\
  \epsilon_S &= 10^{-6} \\
  T_s &= 5 \times 10^{-3}
\end{aligned}
```

The reset stops over the last $\delta_x$ of the travel.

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

Symbol | Units | Description      | Note
-------|-------|------------------|-------------------------
$x$    | [-]   | Normalized timer |
$s$    | [-]   | Trip command     | Published through `trip`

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

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`latch`](../../../../CommonMath.md#latch), [`min`](../../../../CommonMath.md#minimum), [`sigmoid`](../../../../CommonMath.md#logistic-function).

$P$ and $Q$ are the power from the bus into the line.

```math
\begin{aligned}
  P &= -(V_r I_r + V_i I_i) \\
  Q &= -(V_i I_r - V_r I_i) \\
  S &= \sqrt{P^2 + Q^2 + \epsilon_S^2} \\
  d_D &= \dfrac{1}{S}(P\cos\phi_D + Q\sin\phi_D) \\
  p_D &= 1 - s_D\left[1 - \sigma(d_D)\right] \\
  I_m^2 &= I_r^2 + I_i^2 \\
  E_C^2 &= V_r^2 + V_i^2 \\
  d_j &= \dfrac{1}{E_C^2 + z_j^2 I_m^2 + \epsilon_S}(E_C^2 - z_j^2 I_m^2) \quad j \in \{\mathrm{F}, \mathrm{R}\} \\
  p_\mathrm{F} &= \sigma(d_\mathrm{F})\,\sigma\left(\dfrac{1}{S}(P\sin\phi_\mathrm{PF} - Q\cos\phi_\mathrm{PF})\right)\sigma\left(\dfrac{1}{S}(Q\cos\phi_\mathrm{NF} - P\sin\phi_\mathrm{NF})\right) \\
  p_\mathrm{R} &= \sigma(d_\mathrm{R})\,\sigma\left(\dfrac{1}{S}(Q\cos\phi_\mathrm{PR} - P\sin\phi_\mathrm{PR})\right)\sigma\left(\dfrac{1}{S}(P\sin\phi_\mathrm{NR} - Q\cos\phi_\mathrm{NR})\right) \\
  p_L &= s_L\left[1 - (1 - p_\mathrm{F})(1 - p_\mathrm{R})\right] \\
  d &= \dfrac{1}{I_\mathrm{pickup}^2}p_D(1 - p_L)I_m^2 - 1 \\
  p &= \sigma(d) \\
  M &= \text{min}(\sqrt{1 + p\,d}, M^{\max}) \\
  K &= M^\alpha - 1 \\
  v &= \dfrac{1}{M - s_\mathrm{IAC}C} \\
  T_M &= A + s_\mathrm{IEEE}B K + s_\mathrm{IAC}(B v + D v^2 + E v^3) \\
  r &= \dfrac{1}{T_M}\left[(1 - s_\mathrm{IAC})K + s_\mathrm{IAC}\right] \\
  z &= \sigma(x - 1) \\
  f_x &= \dfrac{1}{T_\mathrm{dm}}(1 - z)\left[p\,r + \dfrac{1}{t_r}(1 - p)d\dfrac{x}{\sqrt{x^2 + \delta_x^2}}\right] + \dfrac{z}{T_\mathrm{B}} \\
  a &= \sigma(x - 2)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x} + \text{antiwindup}(x, f_x;\, 0, 2) \\
  0 &= -\dot{s} + \dfrac{1}{T_s}\text{latch}(s, s_A a, 0)
\end{aligned}
```

#### Algebraic

None.

### External Equations

None.

## Initialization

### Initial Values

Symbol | Units  | JSON   | Description                           | Default
-------|--------|--------|---------------------------------------|--------
$s$    | [-]    | `trip` | Trip command                          | 0.0
$I_r$  | [p.u.] | `ir`   | Measured current, real component      | 0.0
$I_i$  | [p.u.] | `ii`   | Measured current, imaginary component | 0.0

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
  x &\leftarrow 0
\end{aligned}
```

## Monitors

Monitor | Units  | Description                          | Note
--------|--------|--------------------------------------|-----------------------
`trip`  | [-]    | Trip command                         | $s$
`alarm` | [-]    | Trip command before the monitor flag | $a$
`im`    | [p.u.] | Measured current magnitude           | $\sqrt{I_r^2 + I_i^2}$
`x`     | [-]    | Normalized timer                     | $x$
