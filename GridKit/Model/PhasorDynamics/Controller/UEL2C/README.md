# UEL2C

UEL2C is the IEEE 421.5-2016 under-excitation limiter with a straight-line or
multi-segment characteristic in the plane of active and reactive power, a
voltage bias, a fixed or adjustable gain reduction, a PI controller, and two
limited lead-lag stages.

## Notes

- An inactive limiter publishes the largest of $V_\mathrm{UI}^{\min}$,
  $V_{\mathrm{UEL}2}^{\min}$ and $V_{\mathrm{UEL}1}^{\min}$.
- The points of the characteristic are in increasing order of active power.
  Trailing all-zero points are unused, and the characteristic is constant
  beyond its last used point. It is mirrored for negative active power.
- The voltage $u$ of the exponent blocks is at least $u^{\min}$, which also
  bounds the root of $K_\mathrm{adj}$ from below.
- The rules $\text{clamp}_\mathrm{n}$ and $\text{antiwindup}_\mathrm{n}$ are
  defined in [Appendix A](#appendix-a-sharp-limits).

## Block Diagram

![UEL2C limiter block diagram](../../../../../docs/Figures/PhasorDynamics/UEL2C/diagram.png)

Figure 1: UEL2C limiter model. Figure courtesy of the
[PowerWorld UEL2C model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Under%20Excitation%20Limiter%20UEL2C.htm).

## Model Parameters

Symbol                     | Units     | JSON       | Description                                  | Typical Value | Note
---------------------------|-----------|------------|----------------------------------------------|---------------|--------------------------------------------------
$S^\mathrm{rate}$          | [MVA]     | `mva`      | Machine power base                           | 100.0         | Machine rating
$T_\mathrm{UP}$            | [s]       | `Tup`      | Active-power filter time constant            | 5.0           |
$T_\mathrm{UQ}$            | [s]       | `Tuq`      | Reactive-power filter time constant          | 0.0           |
$T_\mathrm{UV}$            | [s]       | `Tuv`      | Voltage filter time constant                 | 5.0           |
$V_\mathrm{bias}$          | [p.u.]    | `Vbias`    | Voltage bias                                 | 1.0           | 1 disables the bias
$K_1$                      | [integer] | `K1`       | Voltage exponent of the active power         | 2             | 0, 1, or 2
$K_2$                      | [integer] | `K2`       | Voltage exponent of the reactive-power limit | 2             | 0, 1, or 2
$K_\mathrm{UF}$            | [p.u.]    | `Kuf`      | Excitation-system stabilizer gain            | 0.0           |
$T_{Q\mathrm{ref}}$        | [s]       | `TQref`    | Reactive-power reference time constant       | 0.0           |
$K_\mathrm{fix}$           | [p.u.]    | `Kfix`     | Fixed gain reduction factor                  | 1.0           |
$T_\mathrm{adj}$           | [s]       | `Tadj`     | Adjustable gain reduction time constant      | 3.0           |
$I_\mathrm{SW1}$           | [integer] | `SW1`      | Gain reduction selector                      | 1             | 1: fixed (position A), 2: adjustable (position B)
$K_\mathrm{UI}$            | [p.u./s]  | `Kui`      | Integral gain                                | 0.5           |
$K_\mathrm{UL}$            | [p.u.]    | `Kul`      | Proportional gain                            | 0.8           |
$V_\mathrm{UI}^{\max}$     | [p.u.]    | `Vuimax`   | Maximum PI controller output                 | 0.25          |
$V_\mathrm{UI}^{\min}$     | [p.u.]    | `Vuimin`   | Minimum PI controller output                 | 0.0           |
$T_\mathrm{U1}$            | [s]       | `Tu1`      | First lead time constant                     | 0.0           |
$T_\mathrm{U2}$            | [s]       | `Tu2`      | First lag time constant                      | 0.0           |
$T_\mathrm{U3}$            | [s]       | `Tu3`      | Second lead time constant                    | 0.0           |
$T_\mathrm{U4}$            | [s]       | `Tu4`      | Second lag time constant                     | 0.0           |
$V_{\mathrm{UEL}1}^{\max}$ | [p.u.]    | `VUELmax1` | Maximum limiter output                       | 0.25          |
$V_{\mathrm{UEL}1}^{\min}$ | [p.u.]    | `VUELmin1` | Minimum limiter output                       | 0.0           |
$V_{\mathrm{UEL}2}^{\max}$ | [p.u.]    | `VUELmax2` | Maximum output of the first lead-lag         | 0.25          |
$V_{\mathrm{UEL}2}^{\min}$ | [p.u.]    | `VUELmin2` | Minimum output of the first lead-lag         | 0.0           |
$K_\mathrm{FB}$            | [p.u.]    | `Kfb`      | Regulator feedback gain                      | 0.0           |
$T_\mathrm{UL}$            | [s]       | `TuL`      | Regulator feedback time constant             | 0.0           |
$X_q$                      | [p.u.]    | `Xq`       | Quadrature-axis synchronous reactance        | 1.7           | Component base
$P_{0}$                    | [p.u.]    | `P0`       | Active power of point 0                      | 0.0           |
$Q_{0}$                    | [p.u.]    | `Q0`       | Reactive power of point 0                    | -0.31         |
$P_{1}$                    | [p.u.]    | `P1`       | Active power of point 1                      | 0.3           |
$Q_{1}$                    | [p.u.]    | `Q1`       | Reactive power of point 1                    | -0.31         |
$P_{2}$                    | [p.u.]    | `P2`       | Active power of point 2                      | 0.6           |
$Q_{2}$                    | [p.u.]    | `Q2`       | Reactive power of point 2                    | -0.28         |
$P_{3}$                    | [p.u.]    | `P3`       | Active power of point 3                      | 0.9           |
$Q_{3}$                    | [p.u.]    | `Q3`       | Reactive power of point 3                    | -0.21         |
$P_{4}$                    | [p.u.]    | `P4`       | Active power of point 4                      | 1.02          |
$Q_{4}$                    | [p.u.]    | `Q4`       | Reactive power of point 4                    | 0.0           |
$P_{5}$                    | [p.u.]    | `P5`       | Active power of point 5                      | 0.0           |
$Q_{5}$                    | [p.u.]    | `Q5`       | Reactive power of point 5                    | 0.0           |
$P_{6}$                    | [p.u.]    | `P6`       | Active power of point 6                      | 0.0           |
$Q_{6}$                    | [p.u.]    | `Q6`       | Reactive power of point 6                    | 0.0           |
$P_{7}$                    | [p.u.]    | `P7`       | Active power of point 7                      | 0.0           |
$Q_{7}$                    | [p.u.]    | `Q7`       | Reactive power of point 7                    | 0.0           |
$P_{8}$                    | [p.u.]    | `P8`       | Active power of point 8                      | 0.0           |
$Q_{8}$                    | [p.u.]    | `Q8`       | Reactive power of point 8                    | 0.0           |
$P_{9}$                    | [p.u.]    | `P9`       | Active power of point 9                      | 0.0           |
$Q_{9}$                    | [p.u.]    | `Q9`       | Reactive power of point 9                    | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{UP}, T_\mathrm{UQ}, T_\mathrm{UV}, T_{Q\mathrm{ref}}, T_\mathrm{adj}, T_\mathrm{U2}, T_\mathrm{U4}, T_\mathrm{UL}\} \\
  S^\mathrm{rate} &> 0 \\
  K_\mathrm{UI}, K_\mathrm{UL}, T_\mathrm{U1}, T_\mathrm{U3} &\ge 0 \\
  K_1, K_2 &\in \{0, 1, 2\} \\
  I_\mathrm{SW1} &\in \{1, 2\} \\
  0 &< V_\mathrm{bias} \le 1 \\
  K_\mathrm{fix}, X_q &> 0 \\
  K_\mathrm{UL} + K_\mathrm{UI} &> 0 \\
  V_\mathrm{UI}^{\min} &< V_\mathrm{UI}^{\max} \\
  V_{\mathrm{UEL}1}^{\min} &< V_{\mathrm{UEL}1}^{\max} \\
  V_{\mathrm{UEL}2}^{\min} &< V_{\mathrm{UEL}2}^{\max} \\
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
  0 & \text{otherwise} \end{cases}, \quad i, j \in \{1, 2\} \\
  s_\mathrm{adj} &= \begin{cases} 1 & I_\mathrm{SW1} = 2 \\
  0 & \text{otherwise} \end{cases}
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

Symbol           | Units  | Description                      | Note
-----------------|--------|----------------------------------|----------------------------------
$V_\mathrm{TF}$  | [p.u.] | Filtered terminal voltage        | State 1 in Fig. 1
$P_\mathrm{n}$   | [p.u.] | Filtered normalized active power | State 2 in Fig. 1; component base
$Q_\mathrm{TF}$  | [p.u.] | Filtered reactive power          | State 3 in Fig. 1; component base
$Q_\mathrm{REF}$ | [p.u.] | Filtered reactive-power limit    | State 4 in Fig. 1; component base
$x_\mathrm{adj}$ | [p.u.] | Adjustable gain reduction        | State 5 in Fig. 1
$x_\mathrm{FB}$  | [p.u.] | Filtered regulator feedback      | State 6 in Fig. 1
$x_\mathrm{UI}$  | [p.u.] | PI controller integral state     | State 7 in Fig. 1
$x_1$            | [p.u.] | First lead-lag state             | State 8 in Fig. 1
$x_2$            | [p.u.] | Second lead-lag state            | State 9 in Fig. 1

#### Algebraic

Symbol           | Units  | Description                              | Note
-----------------|--------|------------------------------------------|----------------------------------------------------------------
$P_\mathrm{abs}$ | [p.u.] | Magnitude of the normalized active power | Component base
$Q_\mathrm{n}$   | [p.u.] | Normalized reactive-power limit          | Look-up table output in Fig. 1; component base
$e_U$            | [p.u.] | Limiter error                            | After the gain reduction; positive outside the permitted region
$V_\mathrm{UI}$  | [p.u.] | Limited PI controller output             |
$V_\mathrm{L1}$  | [p.u.] | Limited output of the first lead-lag     |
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

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag), [`linseg`](../../../../CommonMath.md#linear-segment), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum), [`ramp`](../../../../CommonMath.md#ramp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  P_T &= k_\mathrm{base}(V_r I_r + V_i I_i) \\
  Q_T &= k_\mathrm{base}(V_i I_r - V_r I_i) \\
  u_\mathrm{b} &= \text{max}(V_\mathrm{TF}, 1) + \text{min}\left(\dfrac{V_\mathrm{TF}}{V_\mathrm{bias}}, 1\right) - 1 \\
  u &= \text{max}(u_\mathrm{b}, u^{\min}) \\
  u^{K_1} &= 1 + s_{11}(u - 1) + s_{12}(u^2 - 1) \\
  F_2 &= 1 + s_{21}(u - 1) + s_{22}(u^2 - 1) \\
  Q_X &= \dfrac{1}{X_q} E_C^2 + Q_T \\
  K_\mathrm{adj} &= \dfrac{Q_X}{\sqrt{Q_X^2 + P_T^2 + \left(u^{\min}\right)^2}} \\
  K_U &= K_\mathrm{fix} + s_\mathrm{adj}\left[\text{clamp}_\mathrm{n}(x_\mathrm{adj};\, 0.1, 1) - K_\mathrm{fix}\right] \\
  u_\mathrm{PI} &= K_\mathrm{UL} e_U + x_\mathrm{UI} \\
  V_\Sigma &= V_\mathrm{UI} + K_\mathrm{FB} x_\mathrm{FB} \\
  u_\mathrm{L1} &= \text{leadlag}(V_\Sigma, x_1; T_\mathrm{U1}, T_\mathrm{U2}) \\
  u_\mathrm{L2} &= \text{leadlag}(V_\mathrm{L1}, x_2; T_\mathrm{U3}, T_\mathrm{U4})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_\mathrm{TF} + \dfrac{1}{T_\mathrm{UV}}(E_C - V_\mathrm{TF}) \\
  0 &= -\dot{P}_\mathrm{n} + \dfrac{1}{T_\mathrm{UP}}\left(\dfrac{P_T}{u^{K_1}} - P_\mathrm{n}\right) \\
  0 &= -\dot{Q}_\mathrm{TF} + \dfrac{1}{T_\mathrm{UQ}}(Q_T - Q_\mathrm{TF}) \\
  0 &= -\dot{Q}_\mathrm{REF} + \dfrac{1}{T_{Q\mathrm{ref}}}(F_2 Q_\mathrm{n} - Q_\mathrm{REF}) \\
  0 &= -\dot{x}_\mathrm{adj} + \text{antiwindup}_\mathrm{n}\left(x_\mathrm{adj}, \dfrac{1}{T_\mathrm{adj}}(K_\mathrm{adj} - x_\mathrm{adj});\, 0.1, 1\right) \\
  0 &= -\dot{x}_\mathrm{FB} + \dfrac{1}{T_\mathrm{UL}}(V_\mathrm{FB} - x_\mathrm{FB}) \\
  0 &= -\dot{x}_\mathrm{UI} + K_\mathrm{UI}\,\text{antiwindup}_\mathrm{n}(u_\mathrm{PI}, e_U;\, V_\mathrm{UI}^{\min}, V_\mathrm{UI}^{\max}) \\
  0 &= -\dot{x}_1 + \text{antiwindup}_\mathrm{n}\left(u_\mathrm{L1}, \dfrac{1}{T_\mathrm{U2}}(V_\Sigma - x_1);\, V_{\mathrm{UEL}2}^{\min}, V_{\mathrm{UEL}2}^{\max}\right) \\
  0 &= -\dot{x}_2 + \text{antiwindup}_\mathrm{n}\left(u_\mathrm{L2}, \dfrac{1}{T_\mathrm{U4}}(V_\mathrm{L1} - x_2);\, V_{\mathrm{UEL}1}^{\min}, V_{\mathrm{UEL}1}^{\max}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -P_\mathrm{abs} + \text{ramp}(P_\mathrm{n}) + \text{ramp}(-P_\mathrm{n}) \\
  0 &= -Q_\mathrm{n} + Q_0 + \sum_{k=1}^{9} \text{linseg}(P_\mathrm{abs};\, P_{k-1}, P_k, Q_k - Q_{k-1}) \\
  0 &= -e_U + K_U(Q_\mathrm{REF} - Q_\mathrm{TF} - K_\mathrm{UF} V_F) \\
  0 &= -V_\mathrm{UI} + \text{clamp}_\mathrm{n}(u_\mathrm{PI};\, V_\mathrm{UI}^{\min}, V_\mathrm{UI}^{\max}) \\
  0 &= -V_\mathrm{L1} + \text{clamp}_\mathrm{n}(u_\mathrm{L1};\, V_{\mathrm{UEL}2}^{\min}, V_{\mathrm{UEL}2}^{\max}) \\
  0 &= -V_\mathrm{uel} + \text{clamp}_\mathrm{n}(u_\mathrm{L2};\, V_{\mathrm{UEL}1}^{\min}, V_{\mathrm{UEL}1}^{\max})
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
  u_\mathrm{b} &\leftarrow \text{max}(V_\mathrm{TF}, 1) + \text{min}\left(\dfrac{V_\mathrm{TF}}{V_\mathrm{bias}}, 1\right) - 1 \\
  u &\leftarrow \text{max}(u_\mathrm{b}, u^{\min}) \\
  u^{K_1} &\leftarrow 1 + s_{11}(u - 1) + s_{12}(u^2 - 1) \\
  P_T &\leftarrow k_\mathrm{base}(V_r I_r + V_i I_i) \\
  P_\mathrm{n} &\leftarrow \dfrac{P_T}{u^{K_1}} \\
  x_\mathrm{FB} &\leftarrow V_\mathrm{FB} \\
  P_\mathrm{abs} &\leftarrow \text{ramp}(P_\mathrm{n}) + \text{ramp}(-P_\mathrm{n}) \\
  Q_\mathrm{n} &\leftarrow Q_0 + \sum_{k=1}^{9} \text{linseg}(P_\mathrm{abs};\, P_{k-1}, P_k, Q_k - Q_{k-1}) \\
  F_2 &\leftarrow 1 + s_{21}(u - 1) + s_{22}(u^2 - 1) \\
  Q_\mathrm{REF} &\leftarrow F_2 Q_\mathrm{n} \\
  Q_X &\leftarrow \dfrac{1}{X_q} E_C^2 + Q_T \\
  K_\mathrm{adj} &\leftarrow \dfrac{Q_X}{\sqrt{Q_X^2 + P_T^2 + \left(u^{\min}\right)^2}} \\
  x_\mathrm{adj} &\leftarrow \min\left(\max\left(K_\mathrm{adj}, 0.1\right), 1\right) \\
  K_U &\leftarrow K_\mathrm{fix} + s_\mathrm{adj}\left[\text{clamp}_\mathrm{n}(x_\mathrm{adj};\, 0.1, 1) - K_\mathrm{fix}\right] \\
  e_U &\leftarrow K_U(Q_\mathrm{REF} - Q_\mathrm{TF} - K_\mathrm{UF} V_F) \\
  x_\mathrm{UI} &\leftarrow \begin{cases} V_\mathrm{UI}^{\min} - 0.01 - K_\mathrm{UL} e_U & K_\mathrm{UI} > 0 \\ 0 & K_\mathrm{UI} = 0 \end{cases} \\
  u_\mathrm{PI} &\leftarrow K_\mathrm{UL} e_U + x_\mathrm{UI} \\
  V_\mathrm{UI} &\leftarrow \text{clamp}_\mathrm{n}(u_\mathrm{PI};\, V_\mathrm{UI}^{\min}, V_\mathrm{UI}^{\max}) \\
  x_1 &\leftarrow \text{rest}(V_\mathrm{UI} + K_\mathrm{FB} x_\mathrm{FB}, T_\mathrm{U2};\, V_{\mathrm{UEL}2}^{\min}, V_{\mathrm{UEL}2}^{\max}) \\
  V_\Sigma &\leftarrow V_\mathrm{UI} + K_\mathrm{FB} x_\mathrm{FB} \\
  u_\mathrm{L1} &\leftarrow \text{leadlag}(V_\Sigma, x_1; T_\mathrm{U1}, T_\mathrm{U2}) \\
  V_\mathrm{L1} &\leftarrow \text{clamp}_\mathrm{n}(u_\mathrm{L1};\, V_{\mathrm{UEL}2}^{\min}, V_{\mathrm{UEL}2}^{\max}) \\
  x_2 &\leftarrow \text{rest}(V_\mathrm{L1}, T_\mathrm{U4};\, V_{\mathrm{UEL}1}^{\min}, V_{\mathrm{UEL}1}^{\max})
\end{aligned}
```

A limited state starts within its limits.

## Monitors

Monitor | Units  | Description                  | Note
--------|--------|------------------------------|-----------------
`vuel`  | [p.u.] | Limiter output               | $V_\mathrm{uel}$
`eu`    | [p.u.] | Limiter error                | $e_U$
`vui`   | [p.u.] | Limited PI controller output | $V_\mathrm{UI}$

## Appendix A: Sharp Limits

The limits use the CommonMath rules on arguments scaled by $k_\mathrm{n} = 15$,
which narrows the transition by the same factor. The rule $\text{rest}$ gives the
state at which a limited lag with input $u$ and time constant $T$ is at rest:

```math
\begin{aligned}
  \text{clamp}_\mathrm{n}(x;\, a, b) &= \dfrac{1}{k_\mathrm{n}}\,\text{clamp}(k_\mathrm{n}x;\, k_\mathrm{n}a, k_\mathrm{n}b) \\
  \text{antiwindup}_\mathrm{n}(x, f;\, a, b) &= \dfrac{1}{k_\mathrm{n}}\,\text{antiwindup}(k_\mathrm{n}x, k_\mathrm{n}f;\, k_\mathrm{n}a, k_\mathrm{n}b) \\
  \text{rest}(u, T;\, a, b) &=
    \begin{cases}
      a - 0.01 & u < a - 0.01(1 + T) \\
      b + 0.01 & u > b + 0.01(1 + T) \\
      u & \text{otherwise}
    \end{cases}
\end{aligned}
```
