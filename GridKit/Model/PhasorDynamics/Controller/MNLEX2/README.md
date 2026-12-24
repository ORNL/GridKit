# MNLEX2

MNLEX2 is a minimum-excitation limiter that acts when the operating point of
the machine leaves a circle in the plane of active and reactive power, with a
rate feedback of its own output.

## Notes

- $V_\mathrm{uel}$ is positive when limiting and suits a summing junction. An
  inactive limiter publishes 0.
- The limiter error $e_U$, `PQSIG` in Fig. 1, is positive outside the permitted
  region.
- The circle has its center at $Q = Q_o E_C^2$ and the radius $R E_C^2$.

## Block Diagram

![MNLEX2 limiter block diagram](../../../../../docs/Figures/PhasorDynamics/MNLEX2/diagram.png)

Figure 1: MNLEX2 limiter model. Figure courtesy of the
[PowerWorld MNLEX2 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Under%20Excitation%20Limiter%20MNLEX2.htm).

## Model Parameters

Symbol            | Units  | JSON     | Description                                | Typical Value | Note
------------------|--------|----------|--------------------------------------------|---------------|------------------
$S^\mathrm{rate}$ | [MVA]  | `mva`    | Machine power base                         | 100.0         | Machine rating
$K_\mathrm{F2}$   | [s]    | `Kf2`    | Rate feedback gain                         | 0.0           |
$T_\mathrm{F2}$   | [s]    | `Tf2`    | Rate feedback time constant                | 1.0           |
$K_M$             | [p.u.] | `Km`     | Limiter gain                               | 0.15          |
$T_M$             | [s]    | `Tm`     | Limiter time constant                      | 0.1           |
$V_M^{\max}$      | [p.u.] | `Melmax` | Maximum limiter output                     | 0.2           |
$Q_o$             | [p.u.] | `Qo`     | Reactive power at the center of the circle | 1.5           | At 1 p.u. voltage
$R$               | [p.u.] | `Radius` | Radius of the circle                       | 1.9           | At 1 p.u. voltage

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{F2}, T_M\} \\
  S^\mathrm{rate} &> 0 \\
  K_\mathrm{F2} &\ge 0 \\
  K_M &> 0 \\
  V_M^{\max} &> 0 \\
  R &> 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{rate}}
\end{aligned}
```

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|--------------------------------------------------------
`bus`  | Bus    | Known | Terminal bus voltage
`ir`   | Input  | Known | Machine terminal current, real component; required
`ii`   | Input  | Known | Machine terminal current, imaginary component; required
`vuel` | Output | Known | Under-excitation limiter output; required

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description         | Note
-------|--------|---------------------|------------------------
$x_M$  | [p.u.] | Limiter lag state   | Limited lag in Fig. 1
$x_F$  | [p.u.] | Rate feedback state | Rate feedback in Fig. 1

#### Algebraic

Symbol           | Units  | Description    | Note
-----------------|--------|----------------|-------------------------
$V_\mathrm{uel}$ | [p.u.] | Limiter output | Published through `vuel`

### External Variables

#### Differential

None.

#### Algebraic

Symbol | Units  | Description                                   | Note
-------|--------|-----------------------------------------------|------------------------------
$V_r$  | [p.u.] | Terminal voltage, real component              | Bus input
$V_i$  | [p.u.] | Terminal voltage, imaginary component         | Bus input
$I_r$  | [p.u.] | Machine terminal current, real component      | Signal port `ir`; system base
$I_i$  | [p.u.] | Machine terminal current, imaginary component | Signal port `ii`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  P_T &= k_\mathrm{base}(V_r I_r + V_i I_i) \\
  \Delta Q &= k_\mathrm{base}(V_i I_r - V_r I_i) - Q_o E_C^2 \\
  R_C &= R E_C^2 \\
  e_U &= \Delta Q^2 + P_T^2 - R_C^2 \\
  V_F &= \dfrac{K_\mathrm{F2}}{T_\mathrm{F2}}(V_\mathrm{uel} - x_F)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_M + \text{antiwindup}\left(x_M, \dfrac{1}{T_M}\left[K_M(e_U - V_F) - x_M\right];\, 0, V_M^{\max}\right) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_\mathrm{F2}}(V_\mathrm{uel} - x_F)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_\mathrm{uel} + \text{clamp}(x_M;\, 0, V_M^{\max})
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol           | Units  | JSON   | Description                                   | Default
-----------------|--------|--------|-----------------------------------------------|--------
$V_\mathrm{uel}$ | [p.u.] | `vuel` | Under-excitation limiter output               |
$I_r$            | [p.u.] | `ir`   | Machine terminal current, real component      | 0.0
$I_i$            | [p.u.] | `ii`   | Machine terminal current, imaginary component | 0.0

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
  \Delta Q &\leftarrow k_\mathrm{base}(V_i I_r - V_r I_i) - Q_o E_C^2 \\
  P_T &\leftarrow k_\mathrm{base}(V_r I_r + V_i I_i) \\
  R_C &\leftarrow R E_C^2 \\
  e_U &\leftarrow \Delta Q^2 + P_T^2 - R_C^2 \\
  x_F &\leftarrow V_\mathrm{uel} \\
  V_F &\leftarrow 0 \\
  x_M &\leftarrow \min\left(\max\left(K_M(e_U - V_F), -0.15\right), V_M^{\max} + 0.15\right)
\end{aligned}
```

## Monitors

Monitor | Units  | Description       | Note
--------|--------|-------------------|-----------------
`vuel`  | [p.u.] | Limiter output    | $V_\mathrm{uel}$
`xm`    | [p.u.] | Limiter lag state | $x_M$
