# UEL1

UEL1 is the IEEE 421.5 under-excitation limiter with a circular characteristic
in the plane of active and reactive power, a PI controller, and two lead-lag
stages.

## Notes

- An inactive limiter publishes the larger of $V_\mathrm{UI}^{\min}$ and
  $V_\mathrm{UL}^{\min}$. The smooth output limit is exact when the two are at
  least 0.2 apart and is 0.003 above them when they are equal.

## Block Diagram

![UEL1 limiter block diagram](../../../../../docs/Figures/PhasorDynamics/UEL1/diagram.png)

Figure 1: UEL1 limiter model. Figure courtesy of the
[PowerWorld UEL1 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Under%20Excitation%20Limiter%20UEL1.htm).

## Model Parameters

Symbol                 | Units    | JSON     | Description                       | Typical Value | Note
-----------------------|----------|----------|-----------------------------------|---------------|---------------
$S^\mathrm{rate}$      | [MVA]    | `mva`    | Machine power base                | 100.0         | Machine rating
$K_\mathrm{UR}$        | [p.u.]   | `Kur`    | Radius setting                    | 1.95          |
$K_\mathrm{UC}$        | [p.u.]   | `Kuc`    | Center setting                    | 1.38          |
$K_\mathrm{UF}$        | [p.u.]   | `Kuf`    | Excitation-system stabilizer gain | 0.0           |
$V_\mathrm{UR}^{\max}$ | [p.u.]   | `Vurmax` | Maximum radius signal             | 5.8           |
$V_\mathrm{UC}^{\max}$ | [p.u.]   | `Vucmax` | Maximum center signal             | 5.8           |
$K_\mathrm{UI}$        | [p.u./s] | `Kui`    | Integral gain                     | 0.0           |
$K_\mathrm{UL}$        | [p.u.]   | `Kul`    | Proportional gain                 | 100.0         |
$V_\mathrm{UI}^{\max}$ | [p.u.]   | `Vuimax` | Maximum PI controller output      | 18.0          |
$V_\mathrm{UI}^{\min}$ | [p.u.]   | `Vuimin` | Minimum PI controller output      | -18.0         |
$T_\mathrm{U1}$        | [s]      | `Tu1`    | First lead time constant          | 0.0           |
$T_\mathrm{U2}$        | [s]      | `Tu2`    | First lag time constant           | 0.05          |
$T_\mathrm{U3}$        | [s]      | `Tu3`    | Second lead time constant         | 0.0           |
$T_\mathrm{U4}$        | [s]      | `Tu4`    | Second lag time constant          | 0.0           |
$V_\mathrm{UL}^{\max}$ | [p.u.]   | `Vulmax` | Maximum limiter output            | 18.0          |
$V_\mathrm{UL}^{\min}$ | [p.u.]   | `Vulmin` | Minimum limiter output            | -18.0         |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{U2}, T_\mathrm{U4}\} \\
  S^\mathrm{rate} &> 0 \\
  K_\mathrm{UR}, K_\mathrm{UI}, K_\mathrm{UL}, T_\mathrm{U1}, T_\mathrm{U3} &\ge 0 \\
  K_\mathrm{UL} + K_\mathrm{UI} &> 0 \\
  V_\mathrm{UI}^{\min} &< V_\mathrm{UI}^{\max} \\
  V_\mathrm{UL}^{\min} &< V_\mathrm{UL}^{\max}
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
`vf`   | Input  | Known | Excitation-system stabilizer signal
`vuel` | Output | Known | Under-excitation limiter output; required

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description                  | Note
----------------|--------|------------------------------|------------------
$x_\mathrm{UI}$ | [p.u.] | PI controller integral state | State 1 in Fig. 1
$x_1$           | [p.u.] | First lead-lag state         | State 2 in Fig. 1
$x_2$           | [p.u.] | Second lead-lag state        | State 3 in Fig. 1

#### Algebraic

Symbol           | Units  | Description                  | Note
-----------------|--------|------------------------------|--------------------------------------
$e_U$            | [p.u.] | Limiter error                | Positive outside the permitted region
$V_\mathrm{UI}$  | [p.u.] | Limited PI controller output |
$V_\mathrm{uel}$ | [p.u.] | Limiter output               | Published through `vuel`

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
$V_F$  | [p.u.] | Excitation-system stabilizer signal           | Signal port `vf`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag), [`min`](../../../../CommonMath.md#minimum).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_{\mathrm{UC},r} &= K_\mathrm{UC} V_r + k_\mathrm{base} I_i \\
  V_{\mathrm{UC},i} &= K_\mathrm{UC} V_i - k_\mathrm{base} I_r \\
  V_\mathrm{UC} &= \text{min}\left(\sqrt{V_{\mathrm{UC},r}^2 + V_{\mathrm{UC},i}^2}, V_\mathrm{UC}^{\max}\right) \\
  V_\mathrm{UR} &= \text{min}(K_\mathrm{UR} E_C, V_\mathrm{UR}^{\max}) \\
  u_\mathrm{PI} &= K_\mathrm{UL} e_U + x_\mathrm{UI} \\
  V_\mathrm{L1} &= \text{leadlag}(V_\mathrm{UI}, x_1; T_\mathrm{U1}, T_\mathrm{U2})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_\mathrm{UI} + K_\mathrm{UI}\,\text{antiwindup}(u_\mathrm{PI}, e_U;\, V_\mathrm{UI}^{\min}, V_\mathrm{UI}^{\max}) \\
  0 &= -\dot{x}_1 + \dfrac{1}{T_\mathrm{U2}}(V_\mathrm{UI} - x_1) \\
  0 &= -\dot{x}_2 + \dfrac{1}{T_\mathrm{U4}}(V_\mathrm{L1} - x_2)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_U + V_\mathrm{UC} - V_\mathrm{UR} - K_\mathrm{UF} V_F \\
  0 &= -V_\mathrm{UI} + \text{clamp}(u_\mathrm{PI};\, V_\mathrm{UI}^{\min}, V_\mathrm{UI}^{\max}) \\
  0 &= -V_\mathrm{uel} + \text{clamp}\left(\text{leadlag}(V_\mathrm{L1}, x_2; T_\mathrm{U3}, T_\mathrm{U4});\, V_\mathrm{UL}^{\min}, V_\mathrm{UL}^{\max}\right)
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
$V_F$            | [p.u.] | `vf`   | Excitation-system stabilizer signal           | 0.0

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
  V_{\mathrm{UC},i} &\leftarrow K_\mathrm{UC} V_i - k_\mathrm{base} I_r \\
  V_{\mathrm{UC},r} &\leftarrow K_\mathrm{UC} V_r + k_\mathrm{base} I_i \\
  V_\mathrm{UC} &\leftarrow \text{min}\left(\sqrt{V_{\mathrm{UC},r}^2 + V_{\mathrm{UC},i}^2}, V_\mathrm{UC}^{\max}\right) \\
  V_\mathrm{UR} &\leftarrow \text{min}(K_\mathrm{UR} E_C, V_\mathrm{UR}^{\max}) \\
  e_U &\leftarrow V_\mathrm{UC} - V_\mathrm{UR} - K_\mathrm{UF} V_F \\
  x_\mathrm{UI} &\leftarrow \begin{cases} \min(V_\mathrm{UI}^{\min}, V_\mathrm{UI}^{\min} - 0.15 - K_\mathrm{UL} e_U) & K_\mathrm{UI} > 0 \\ 0 & K_\mathrm{UI} = 0 \end{cases} \\
  u_\mathrm{PI} &\leftarrow K_\mathrm{UL} e_U + x_\mathrm{UI} \\
  V_\mathrm{UI} &\leftarrow \text{clamp}(u_\mathrm{PI};\, V_\mathrm{UI}^{\min}, V_\mathrm{UI}^{\max}) \\
  x_1 &\leftarrow V_\mathrm{UI} \\
  V_\mathrm{L1} &\leftarrow x_1 \\
  x_2 &\leftarrow V_\mathrm{L1}
\end{aligned}
```

## Monitors

Monitor | Units  | Description                  | Note
--------|--------|------------------------------|-----------------
`vuel`  | [p.u.] | Limiter output               | $V_\mathrm{uel}$
`eu`    | [p.u.] | Limiter error                | $e_U$
`vui`   | [p.u.] | Limited PI controller output | $V_\mathrm{UI}$
