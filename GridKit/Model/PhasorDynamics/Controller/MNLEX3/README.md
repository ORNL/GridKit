# MNLEX3

MNLEX3 is a minimum-excitation limiter that acts when the reactive component of
the terminal current falls below a straight line in the active component, with
a rate feedback of the field voltage.

## Notes

- $V_\mathrm{uel}$ is positive when limiting and suits a summing junction. An
  inactive limiter publishes 0.
- $Q$ in the block diagram of Fig. 1 is positive when absorbed by the machine,
  which agrees with the characteristic drawn beside it. $I_Q$ here is positive
  when overexcited.

## Block Diagram

![MNLEX3 limiter block diagram](../../../../../docs/Figures/PhasorDynamics/MNLEX3/diagram.png)

Figure 1: MNLEX3 limiter model. Figure courtesy of the
[PowerWorld MNLEX3 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Under%20Excitation%20Limiter%20MNLEX3.htm).

## Model Parameters

Symbol            | Units  | JSON     | Description                                             | Typical Value | Note
------------------|--------|----------|---------------------------------------------------------|---------------|---------------------------
$S^\mathrm{rate}$ | [MVA]  | `mva`    | Machine power base                                      | 100.0         | Machine rating
$K_\mathrm{F2}$   | [s]    | `Kf2`    | Rate feedback gain                                      | 0.0           |
$T_\mathrm{F2}$   | [s]    | `Tf2`    | Rate feedback time constant                             | 1.0           |
$K_M$             | [p.u.] | `Km`     | Limiter gain                                            | 0.5           |
$T_M$             | [s]    | `Tm`     | Limiter time constant                                   | 0.1           |
$V_M^{\max}$      | [p.u.] | `Melmax` | Maximum limiter output                                  | 0.2           |
$Q_o$             | [p.u.] | `Qo`     | Reactive component on the line at zero active component | -0.4          | Negative when underexcited
$B$               | [p.u.] | `B`      | Slope of the line                                       | 0.2           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{F2}, T_M\} \\
  S^\mathrm{rate} &> 0 \\
  K_\mathrm{F2} &\ge 0 \\
  K_M &> 0 \\
  V_M^{\max} &> 0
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
`efd`  | Input  | Known | Machine field voltage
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
-----------------|--------|----------------|---------------------------------------------------------
$e_U$            | [p.u.] | Limiter error  | `PQSIG` in Fig. 1; positive outside the permitted region
$V_\mathrm{uel}$ | [p.u.] | Limiter output | Published through `vuel`

### External Variables

#### Differential

None.

#### Algebraic

Symbol          | Units  | Description                                   | Note
----------------|--------|-----------------------------------------------|--------------------------------------------------
$V_r$           | [p.u.] | Terminal voltage, real component              | Bus input
$V_i$           | [p.u.] | Terminal voltage, imaginary component         | Bus input
$I_r$           | [p.u.] | Machine terminal current, real component      | Signal port `ir`; system base
$I_i$           | [p.u.] | Machine terminal current, imaginary component | Signal port `ii`; system base
$E_\mathrm{fd}$ | [p.u.] | Machine field voltage                         | Signal port `efd`; Required when `Kf2` is nonzero

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  I_P &= \dfrac{k_\mathrm{base}}{E_C}(V_r I_r + V_i I_i) \\
  I_Q &= \dfrac{k_\mathrm{base}}{E_C}(V_i I_r - V_r I_i) \\
  V_F &= \dfrac{K_\mathrm{F2}}{T_\mathrm{F2}}(E_\mathrm{fd} - x_F)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_M + \text{antiwindup}\left(x_M, \dfrac{1}{T_M}\left[K_M(e_U - V_F) - x_M\right];\, 0, V_M^{\max}\right) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_\mathrm{F2}}(E_\mathrm{fd} - x_F)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_U + Q_o + B I_P - I_Q \\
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
$E_\mathrm{fd}$  | [p.u.] | `efd`  | Machine field voltage                         | 0.0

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
  I_P &\leftarrow \dfrac{k_\mathrm{base}}{E_C}(V_r I_r + V_i I_i) \\
  I_Q &\leftarrow \dfrac{k_\mathrm{base}}{E_C}(V_i I_r - V_r I_i) \\
  e_U &\leftarrow Q_o + B I_P - I_Q \\
  x_F &\leftarrow E_\mathrm{fd} \\
  V_F &\leftarrow 0 \\
  x_M &\leftarrow \min\left(\max\left(K_M(e_U - V_F), -0.15\right), V_M^{\max} + 0.15\right)
\end{aligned}
```

## Monitors

Monitor | Units  | Description    | Note
--------|--------|----------------|-----------------
`vuel`  | [p.u.] | Limiter output | $V_\mathrm{uel}$
`eu`    | [p.u.] | Limiter error  | $e_U$
