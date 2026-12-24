# MNLEX1

MNLEX1 is a minimum-excitation limiter that acts when the field current is low
for the active component of the terminal current, with a rate feedback of the
field voltage.

## Notes

- $V_\mathrm{uel}$ is positive when limiting and suits a summing junction. An
  inactive limiter publishes 0 apart from the rate feedback, which is 0 in
  steady state.
- The characteristic is $I_\mathrm{fd} = K I_P$. A $K$ above the synchronous
  reactance keeps the machine inside its steady-state stability limit.

## Block Diagram

![MNLEX1 limiter block diagram](../../../../../docs/Figures/PhasorDynamics/MNLEX1/diagram.png)

Figure 1: MNLEX1 limiter model. Figure courtesy of the
[PowerWorld MNLEX1 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Under%20Excitation%20Limiter%20MNLEX1.htm).

## Model Parameters

Symbol            | Units  | JSON     | Description                               | Typical Value | Note
------------------|--------|----------|-------------------------------------------|---------------|---------------
$S^\mathrm{rate}$ | [MVA]  | `mva`    | Machine power base                        | 100.0         | Machine rating
$K_\mathrm{F2}$   | [s]    | `Kf2`    | Rate feedback gain                        | 0.0           |
$T_\mathrm{F2}$   | [s]    | `Tf2`    | Rate feedback time constant               | 1.0           |
$K_M$             | [p.u.] | `Km`     | Limiter gain                              | 0.5           |
$T_M$             | [s]    | `Tm`     | Limiter time constant                     | 0.1           |
$V_M^{\max}$      | [p.u.] | `Melmax` | Maximum limiter signal                    | 0.2           |
$K$               | [p.u.] | `K`      | Slope of the field-current characteristic | 2.0           |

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
  K &> 0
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
`ifd`  | Input  | Known | Machine field current; required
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
$I_\mathrm{fd}$ | [p.u.] | Machine field current                         | Signal port `ifd`
$E_\mathrm{fd}$ | [p.u.] | Machine field voltage                         | Signal port `efd`; Required when `Kf2` is nonzero

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  I_P &= \dfrac{k_\mathrm{base}}{E_C}(V_r I_r + V_i I_i) \\
  V_F &= \dfrac{K_\mathrm{F2}}{T_\mathrm{F2}}(E_\mathrm{fd} - x_F)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_M + \text{antiwindup}\left(x_M, \dfrac{1}{T_M}(K_M e_U - x_M);\, 0, V_M^{\max}\right) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_\mathrm{F2}}(E_\mathrm{fd} - x_F)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_U + I_P - \dfrac{1}{K} I_\mathrm{fd} \\
  0 &= -V_\mathrm{uel} + \text{clamp}(x_M;\, 0, V_M^{\max}) - V_F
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
$I_\mathrm{fd}$  | [p.u.] | `ifd`  | Machine field current                         | 0.0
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
  e_U &\leftarrow I_P - \dfrac{1}{K} I_\mathrm{fd} \\
  x_M &\leftarrow \min(\max(K_M e_U, -0.15), V_M^{\max} + 0.15) \\
  x_F &\leftarrow E_\mathrm{fd}
\end{aligned}
```

## Monitors

Monitor | Units  | Description    | Note
--------|--------|----------------|-----------------
`vuel`  | [p.u.] | Limiter output | $V_\mathrm{uel}$
`eu`    | [p.u.] | Limiter error  | $e_U$
