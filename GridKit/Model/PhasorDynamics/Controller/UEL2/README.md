# UEL2

UEL2 is the IEEE 421.5 under-excitation limiter with a straight-line or
multi-segment characteristic in the plane of active and reactive power, a PI
controller, and two lead-lag stages.

## Notes

- An inactive limiter publishes the larger of $V_\mathrm{UI}^{\min}$ and
  $V_\mathrm{UL}^{\min}$. The smooth output limit is exact when the two are at
  least 0.2 apart and is 0.003 above them when they are equal.
- The points of the characteristic are in increasing order of active power.
  Trailing all-zero points are unused, and the characteristic is constant
  beyond its last used point.
- Only the mirrored characteristic for negative active power, `Qquad` = 0, is
  modeled.
- The voltage $u$ of the exponent blocks is at least $u^{\min}$.

## Block Diagram

![UEL2 limiter block diagram](../../../../../docs/Figures/PhasorDynamics/UEL2/diagram.png)

Figure 1: UEL2 limiter model. Figure courtesy of the
[PowerWorld UEL2 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Under%20Excitation%20Limiter%20UEL2.htm).

## Model Parameters

Symbol                 | Units     | JSON     | Description                                  | Typical Value | Note
-----------------------|-----------|----------|----------------------------------------------|---------------|-----------------------------------------------
$S^\mathrm{rate}$      | [MVA]     | `mva`    | Machine power base                           | 100.0         | Machine rating
$K_1$                  | [integer] | `K1`     | Voltage exponent of the active power         | 2             | 0, 1, or 2
$K_2$                  | [integer] | `K2`     | Voltage exponent of the reactive-power limit | 2             | 0, 1, or 2
$I_\mathrm{quad}$      | [integer] | `Qquad`  | Characteristic for negative active power     | 0             | 0: mirror image around the reactive-power axis
$T_\mathrm{UV}$        | [s]       | `Tuv`    | Voltage filter time constant                 | 5.0           |
$T_\mathrm{UP}$        | [s]       | `Tup`    | Active-power filter time constant            | 5.0           |
$T_\mathrm{UQ}$        | [s]       | `Tuq`    | Reactive-power filter time constant          | 0.0           |
$K_\mathrm{UI}$        | [p.u./s]  | `Kui`    | Integral gain                                | 0.5           |
$K_\mathrm{UL}$        | [p.u.]    | `Kul`    | Proportional gain                            | 0.8           |
$V_\mathrm{UI}^{\max}$ | [p.u.]    | `Vuimax` | Maximum PI controller output                 | 0.25          |
$V_\mathrm{UI}^{\min}$ | [p.u.]    | `Vuimin` | Minimum PI controller output                 | 0.0           |
$K_\mathrm{UF}$        | [p.u.]    | `Kuf`    | Excitation-system stabilizer gain            | 0.0           |
$K_\mathrm{FB}$        | [p.u.]    | `Kfb`    | Regulator feedback gain                      | 0.0           |
$T_\mathrm{UL}$        | [s]       | `TuL`    | Regulator feedback time constant             | 0.0           |
$T_\mathrm{U1}$        | [s]       | `Tu1`    | First lead time constant                     | 0.0           |
$T_\mathrm{U2}$        | [s]       | `Tu2`    | First lag time constant                      | 0.0           |
$T_\mathrm{U3}$        | [s]       | `Tu3`    | Second lead time constant                    | 0.0           |
$T_\mathrm{U4}$        | [s]       | `Tu4`    | Second lag time constant                     | 0.0           |
$P_{0}$                | [p.u.]    | `P0`     | Active power of point 0                      | 0.0           |
$Q_{0}$                | [p.u.]    | `Q0`     | Reactive power of point 0                    | -0.31         |
$P_{1}$                | [p.u.]    | `P1`     | Active power of point 1                      | 0.3           |
$Q_{1}$                | [p.u.]    | `Q1`     | Reactive power of point 1                    | -0.31         |
$P_{2}$                | [p.u.]    | `P2`     | Active power of point 2                      | 0.6           |
$Q_{2}$                | [p.u.]    | `Q2`     | Reactive power of point 2                    | -0.28         |
$P_{3}$                | [p.u.]    | `P3`     | Active power of point 3                      | 0.9           |
$Q_{3}$                | [p.u.]    | `Q3`     | Reactive power of point 3                    | -0.21         |
$P_{4}$                | [p.u.]    | `P4`     | Active power of point 4                      | 1.02          |
$Q_{4}$                | [p.u.]    | `Q4`     | Reactive power of point 4                    | 0.0           |
$P_{5}$                | [p.u.]    | `P5`     | Active power of point 5                      | 0.0           |
$Q_{5}$                | [p.u.]    | `Q5`     | Reactive power of point 5                    | 0.0           |
$P_{6}$                | [p.u.]    | `P6`     | Active power of point 6                      | 0.0           |
$Q_{6}$                | [p.u.]    | `Q6`     | Reactive power of point 6                    | 0.0           |
$P_{7}$                | [p.u.]    | `P7`     | Active power of point 7                      | 0.0           |
$Q_{7}$                | [p.u.]    | `Q7`     | Reactive power of point 7                    | 0.0           |
$P_{8}$                | [p.u.]    | `P8`     | Active power of point 8                      | 0.0           |
$Q_{8}$                | [p.u.]    | `Q8`     | Reactive power of point 8                    | 0.0           |
$P_{9}$                | [p.u.]    | `P9`     | Active power of point 9                      | 0.0           |
$Q_{9}$                | [p.u.]    | `Q9`     | Reactive power of point 9                    | 0.0           |
$P_{10}$               | [p.u.]    | `P10`    | Active power of point 10                     | 0.0           |
$Q_{10}$               | [p.u.]    | `Q10`    | Reactive power of point 10                   | 0.0           |
$V_\mathrm{UL}^{\max}$ | [p.u.]    | `VULmax` | Maximum limiter output                       | 0.25          |
$V_\mathrm{UL}^{\min}$ | [p.u.]    | `VULmin` | Minimum limiter output                       | -0.25         |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{UV}, T_\mathrm{UP}, T_\mathrm{UQ}, T_\mathrm{UL}, T_\mathrm{U2}, T_\mathrm{U4}\} \\
  S^\mathrm{rate} &> 0 \\
  K_\mathrm{UI}, K_\mathrm{UL}, T_\mathrm{U1}, T_\mathrm{U3} &\ge 0 \\
  K_1, K_2 &\in \{0, 1, 2\} \\
  I_\mathrm{quad} &= 0 \\
  K_\mathrm{UL} + K_\mathrm{UI} &> 0 \\
  V_\mathrm{UI}^{\min} &< V_\mathrm{UI}^{\max} \\
  V_\mathrm{UL}^{\min} &< V_\mathrm{UL}^{\max} \\
  P_0 &\ge 0 \\
  P_{k-1} &< P_k \quad \text{up to the last used point}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{rate}} \\
  u^{\min} &= 0.01 \\
  (P_k, Q_k) &\leftarrow \left(P_{k-1} + 1, Q_{k-1}\right) \quad \text{for unused points} \\
  s_{ij} &= \begin{cases} 1 & K_i = j \\
  0 & \text{otherwise} \end{cases}, \quad i, j \in \{1, 2\}
\end{aligned}
```

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|--------------------------------------------------------
`bus`  | Bus    | Known | Terminal bus voltage
`ir`   | Input  | Known | Machine terminal current, real component; required
`ii`   | Input  | Known | Machine terminal current, imaginary component; required
`vf`   | Input  | Known | Excitation-system stabilizer signal
`vfb`  | Input  | Known | Regulator feedback signal
`vuel` | Output | Known | Under-excitation limiter output; required

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description                      | Note
----------------|--------|----------------------------------|----------------------------------
$x_\mathrm{UI}$ | [p.u.] | PI controller integral state     | State 1 in Fig. 1
$x_1$           | [p.u.] | First lead-lag state             | State 2 in Fig. 1
$x_2$           | [p.u.] | Second lead-lag state            | State 3 in Fig. 1
$Q_\mathrm{TF}$ | [p.u.] | Filtered reactive power          | State 4 in Fig. 1; component base
$V_\mathrm{TF}$ | [p.u.] | Filtered terminal voltage        | State 5 in Fig. 1
$P_\mathrm{n}$  | [p.u.] | Filtered normalized active power | State 6 in Fig. 1; component base
$x_\mathrm{FB}$ | [p.u.] | Filtered regulator feedback      | State 7 in Fig. 1

#### Algebraic

Symbol           | Units  | Description                              | Note
-----------------|--------|------------------------------------------|-----------------------------------------------
$P_\mathrm{abs}$ | [p.u.] | Magnitude of the normalized active power | Component base
$Q_\mathrm{n}$   | [p.u.] | Normalized reactive-power limit          | Look-up table output in Fig. 1; component base
$e_U$            | [p.u.] | Limiter error                            | Positive outside the permitted region
$V_\mathrm{UI}$  | [p.u.] | Limited PI controller output             |
$V_\mathrm{uel}$ | [p.u.] | Limiter output                           | Published through `vuel`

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
$V_F$           | [p.u.] | Excitation-system stabilizer signal           | Signal port `vf`; Required when `Kuf` is nonzero
$V_\mathrm{FB}$ | [p.u.] | Regulator feedback signal                     | Signal port `vfb`; Required when `Kfb` is nonzero

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag), [`linseg`](../../../../CommonMath.md#linear-segment), [`max`](../../../../CommonMath.md#maximum), [`ramp`](../../../../CommonMath.md#ramp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  P_T &= k_\mathrm{base}(V_r I_r + V_i I_i) \\
  Q_T &= k_\mathrm{base}(V_i I_r - V_r I_i) \\
  u &= \text{max}(V_\mathrm{TF}, u^{\min}) \\
  u^{K_1} &= 1 + s_{11}(u - 1) + s_{12}(u^2 - 1) \\
  u^{K_2} &= 1 + s_{21}(u - 1) + s_{22}(u^2 - 1) \\
  u_\mathrm{PI} &= K_\mathrm{UL} e_U + x_\mathrm{UI} \\
  V_\Sigma &= V_\mathrm{UI} + K_\mathrm{FB} x_\mathrm{FB} \\
  V_\mathrm{L1} &= \text{leadlag}(V_\Sigma, x_1; T_\mathrm{U1}, T_\mathrm{U2})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_\mathrm{UI} + K_\mathrm{UI}\,\text{antiwindup}(u_\mathrm{PI}, e_U;\, V_\mathrm{UI}^{\min}, V_\mathrm{UI}^{\max}) \\
  0 &= -\dot{x}_1 + \dfrac{1}{T_\mathrm{U2}}(V_\Sigma - x_1) \\
  0 &= -\dot{x}_2 + \dfrac{1}{T_\mathrm{U4}}(V_\mathrm{L1} - x_2) \\
  0 &= -\dot{Q}_\mathrm{TF} + \dfrac{1}{T_\mathrm{UQ}}(Q_T - Q_\mathrm{TF}) \\
  0 &= -\dot{V}_\mathrm{TF} + \dfrac{1}{T_\mathrm{UV}}(E_C - V_\mathrm{TF}) \\
  0 &= -\dot{P}_\mathrm{n} + \dfrac{1}{T_\mathrm{UP}}\left(\dfrac{P_T}{u^{K_1}} - P_\mathrm{n}\right) \\
  0 &= -\dot{x}_\mathrm{FB} + \dfrac{1}{T_\mathrm{UL}}(V_\mathrm{FB} - x_\mathrm{FB})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -P_\mathrm{abs} + \text{ramp}(P_\mathrm{n}) + \text{ramp}(-P_\mathrm{n}) \\
  0 &= -Q_\mathrm{n} + Q_0 + \sum_{k=1}^{10} \text{linseg}(P_\mathrm{abs};\, P_{k-1}, P_k, Q_k - Q_{k-1}) \\
  0 &= -e_U + u^{K_2} Q_\mathrm{n} - Q_\mathrm{TF} - K_\mathrm{UF} V_F \\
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
$V_\mathrm{FB}$  | [p.u.] | `vfb`  | Regulator feedback signal                     | 0.0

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
  V_\mathrm{TF} &\leftarrow E_C \\
  Q_T &\leftarrow k_\mathrm{base}(V_i I_r - V_r I_i) \\
  Q_\mathrm{TF} &\leftarrow Q_T \\
  u &\leftarrow \text{max}(V_\mathrm{TF}, u^{\min}) \\
  u^{K_1} &\leftarrow 1 + s_{11}(u - 1) + s_{12}(u^2 - 1) \\
  P_T &\leftarrow k_\mathrm{base}(V_r I_r + V_i I_i) \\
  P_\mathrm{n} &\leftarrow \dfrac{P_T}{u^{K_1}} \\
  x_\mathrm{FB} &\leftarrow V_\mathrm{FB} \\
  P_\mathrm{abs} &\leftarrow \text{ramp}(P_\mathrm{n}) + \text{ramp}(-P_\mathrm{n}) \\
  Q_\mathrm{n} &\leftarrow Q_0 + \sum_{k=1}^{10} \text{linseg}(P_\mathrm{abs};\, P_{k-1}, P_k, Q_k - Q_{k-1}) \\
  u^{K_2} &\leftarrow 1 + s_{21}(u - 1) + s_{22}(u^2 - 1) \\
  e_U &\leftarrow u^{K_2} Q_\mathrm{n} - Q_\mathrm{TF} - K_\mathrm{UF} V_F \\
  x_\mathrm{UI} &\leftarrow \begin{cases} \min(V_\mathrm{UI}^{\min}, V_\mathrm{UI}^{\min} - 0.15 - K_\mathrm{UL} e_U) & K_\mathrm{UI} > 0 \\ 0 & K_\mathrm{UI} = 0 \end{cases} \\
  u_\mathrm{PI} &\leftarrow K_\mathrm{UL} e_U + x_\mathrm{UI} \\
  V_\mathrm{UI} &\leftarrow \text{clamp}(u_\mathrm{PI};\, V_\mathrm{UI}^{\min}, V_\mathrm{UI}^{\max}) \\
  V_\Sigma &\leftarrow V_\mathrm{UI} + K_\mathrm{FB} x_\mathrm{FB} \\
  x_1 &\leftarrow V_\Sigma \\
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
