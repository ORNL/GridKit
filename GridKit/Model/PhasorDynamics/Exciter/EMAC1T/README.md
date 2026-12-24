# EMAC1T

EMAC1T is a modified IEEE AC1 excitation-system model with a lead-lag on the
sensed voltage, two lead-lags ahead of the regulator, and a rate feedback of
the alternator voltage in the exciter field current.

## Notes

None.

## Block Diagram

![EMAC1T exciter block diagram](../../../../../docs/Figures/PhasorDynamics/EMAC1T/diagram.png)

Figure 1: EMAC1T exciter model. Figure courtesy of the
[PowerWorld EMAC1T model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20EMAC1T.htm).

## Model Parameters

Symbol          | Units  | JSON    | Description                                         | Typical Value | Note
----------------|--------|---------|-----------------------------------------------------|---------------|-----
$T_R$           | [s]    | `Tr`    | Voltage transducer time constant                    | 0.0           |
$T_4$           | [s]    | `T4`    | First regulator lead-lag denominator time constant  | 0.0           |
$T_3$           | [s]    | `T3`    | First regulator lead-lag numerator time constant    | 0.0           |
$K_A$           | [p.u.] | `Ka`    | Voltage-regulator gain                              | 400.0         |
$T_A$           | [s]    | `Ta`    | Voltage-regulator time constant                     | 0.02          |
$V_R^{\max}$    | [p.u.] | `Vrmax` | Maximum voltage-regulator output                    | 6.03          |
$V_R^{\min}$    | [p.u.] | `Vrmin` | Minimum voltage-regulator output                    | -5.43         |
$T_E$           | [s]    | `Te`    | Exciter time constant                               | 0.8           |
$K_F$           | [p.u.] | `Kf`    | Rate feedback gain                                  | 0.03          |
$T_F$           | [s]    | `Tf`    | Rate feedback time constant                         | 1.0           |
$K_C$           | [p.u.] | `Kc`    | Rectifier loading factor                            | 0.2           |
$K_D$           | [p.u.] | `Kd`    | Demagnetizing factor                                | 0.38          |
$K_E$           | [p.u.] | `Ke`    | Exciter field resistance constant                   | 1.0           |
$E_1$           | [p.u.] | `E1`    | First saturation voltage point                      | 4.18          |
$S_E(E_1)$      | [p.u.] | `SE1`   | Saturation coefficient at E1                        | 0.1           |
$E_2$           | [p.u.] | `E2`    | Second saturation voltage point                     | 3.14          |
$S_E(E_2)$      | [p.u.] | `SE2`   | Saturation coefficient at E2                        | 0.03          |
$T_6$           | [s]    | `T6`    | Second regulator lead-lag denominator time constant | 0.0           |
$T_5$           | [s]    | `T5`    | Second regulator lead-lag numerator time constant   | 0.0           |
$T_2$           | [s]    | `T2`    | Sensed-voltage lead-lag denominator time constant   | 0.0           |
$T_1$           | [s]    | `T1`    | Sensed-voltage lead-lag numerator time constant     | 0.0           |
$K_\mathrm{FE}$ | [p.u.] | `Kfe`   | Alternator-voltage rate feedback gain               | 0.0           |
$T_\mathrm{FE}$ | [s]    | `Tfe`   | Alternator-voltage rate feedback time constant      | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_4, T_A, T_E, T_F, T_6, T_2, T_\mathrm{FE}\} \\
  T_3, K_C, T_5, T_1 &\ge 0 \\
  K_A &> 0 \\
  V_R^{\min} &< V_R^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

The saturation points are disabled with $S_E(E_1) = S_E(E_2) = 0$ or satisfy

```math
\begin{aligned}
  E_1, E_2 &> 0 \\
  S_E(E_1), S_E(E_2) &\ge 0 \\
  (E_2 - E_1)(S_E(E_2) - S_E(E_1)) &> 0
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
  s_\mathrm{uel} &= \begin{cases} 1 & \text{signal \texttt{vuel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  s_\mathrm{oel} &= \begin{cases} 1 & \text{signal \texttt{voel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  C &= \sqrt{\dfrac{E_2 S_E(E_2)}{E_1 S_E(E_1)}} \\
  S_A &= \dfrac{C E_1 - E_2}{C - 1} \\
  S_B &= \dfrac{E_1 S_E(E_1)}{(E_1 - S_A)^2}
\end{aligned}
```

A zero saturation value at one point places $S_A$ at that point.

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|-------------------------------
`bus`  | Bus    | Known | Terminal bus voltage
`ifd`  | Input  | Known | Machine field current
`vref` | Input  | Known | Voltage-control reference
`vs`   | Input  | Known | Stabilizer input signal
`vuel` | Input  | Known | Under-excitation limiter input
`voel` | Input  | Known | Over-excitation limiter input
`efd`  | Output | Known | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description                            | Note
----------------|--------|----------------------------------------|------------------
$V_E$           | [p.u.] | Alternator voltage behind commutation  | State 1 in Fig. 1
$V_C$           | [p.u.] | Filtered terminal voltage              | State 2 in Fig. 1
$V_R$           | [p.u.] | Voltage-regulator output               | State 3 in Fig. 1
$x_{34}$        | [p.u.] | First regulator lead-lag state         | State 4 in Fig. 1
$x_F$           | [p.u.] | Rate feedback state                    | State 5 in Fig. 1
$x_{12}$        | [p.u.] | Sensed-voltage lead-lag state          | State 6 in Fig. 1
$x_{56}$        | [p.u.] | Second regulator lead-lag state        | State 7 in Fig. 1
$x_\mathrm{FE}$ | [p.u.] | Alternator-voltage rate feedback state | State 8 in Fig. 1

#### Algebraic

Symbol          | Units  | Description                    | Note
----------------|--------|--------------------------------|------------------------
$e_V$           | [p.u.] | Voltage error                  |
$V_\mathrm{FE}$ | [p.u.] | Exciter field-current feedback |
$E_\mathrm{fd}$ | [p.u.] | Field voltage                  | Published through `efd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                           | Note
-----------------|--------|---------------------------------------|-------------------
$V_r$            | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$            | [p.u.] | Terminal voltage, imaginary component | Bus input
$I_\mathrm{fd}$  | [p.u.] | Machine field current                 | Signal port `ifd`
$V_\mathrm{ref}$ | [p.u.] | Voltage-control reference             | Signal port `vref`
$V_S$            | [p.u.] | Stabilizer input signal               | Signal port `vs`
$V_\mathrm{uel}$ | [p.u.] | Under-excitation limiter input        | Signal port `vuel`
$V_\mathrm{oel}$ | [p.u.] | Over-excitation limiter input         | Signal port `voel`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`leadlag`](../../../../CommonMath.md#lead-lag), [`qramp`](../../../../CommonMath.md#quadratic-ramp).

The rectifier loading curve $f(I_N)$ is defined in
[Appendix A](#appendix-a-rectifier-loading).

The lower-limit rule $\text{awmin}$ is defined in
[Appendix B](#appendix-b-lower-limit-antiwindup).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_{12} &= \text{leadlag}(V_C, x_{12}; T_1, T_2) \\
  V_{34} &= \text{leadlag}(e_V, x_{34}; T_3, T_4) \\
  V_{56} &= \text{leadlag}(V_{34}, x_{56}; T_5, T_6) \\
  V_F &= \dfrac{K_F}{T_F}(V_\mathrm{FE} - x_F)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_E + \text{awmin}\left(V_E, \dfrac{1}{T_E}(V_R - V_\mathrm{FE});\, 0\right) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{V}_R + \text{antiwindup}\left(V_R, \dfrac{1}{T_A}(K_A V_{56} - V_R);\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -\dot{x}_{34} + \dfrac{1}{T_4}(e_V - x_{34}) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_F}(V_\mathrm{FE} - x_F) \\
  0 &= -\dot{x}_{12} + \dfrac{1}{T_2}(V_C - x_{12}) \\
  0 &= -\dot{x}_{56} + \dfrac{1}{T_6}(V_{34} - x_{56}) \\
  0 &= -\dot{x}_\mathrm{FE} + \dfrac{1}{T_\mathrm{FE}}(V_E - x_\mathrm{FE})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + V_\mathrm{ref} + V_S + s_\mathrm{uel} V_\mathrm{uel} + s_\mathrm{oel} V_\mathrm{oel} - V_{12} - V_F \\
  0 &= -V_\mathrm{FE} + K_E V_E + S_B\,\text{qramp}(V_E - S_A) + K_D I_\mathrm{fd} + \dfrac{K_\mathrm{FE}}{T_\mathrm{FE}}(V_E - x_\mathrm{FE}) \\
  0 &= -E_\mathrm{fd} + V_E f\!\left(\dfrac{K_C I_\mathrm{fd}}{V_E}\right)
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol           | Units  | JSON   | Description                           | Default
-----------------|--------|--------|---------------------------------------|--------
$E_\mathrm{fd}$  | [p.u.] | `efd`  | Field-voltage output                  |
$I_\mathrm{fd}$  | [p.u.] | `ifd`  | Machine field current                 | 0.0
$V_S$            | [p.u.] | `vs`   | Stabilizer input signal               | 0.0
$V_\mathrm{uel}$ | [p.u.] | `vuel` | Under-excitation limiter input        | 0.0
$V_\mathrm{oel}$ | [p.u.] | `voel` | Over-excitation limiter input         | 0.0
$V_\mathrm{ref}$ | [p.u.] | `vref` | Voltage-control reference             | 0.0
$V_E$            | [p.u.] | `ve`   | Alternator voltage behind commutation |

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
  x_\mathrm{FE} &\leftarrow V_E \\
  V_\mathrm{FE} &\leftarrow K_E V_E + S_B\,\text{qramp}(V_E - S_A) + K_D I_\mathrm{fd} + \dfrac{K_\mathrm{FE}}{T_\mathrm{FE}}(V_E - x_\mathrm{FE}) \\
  x_F &\leftarrow V_\mathrm{FE} \\
  V_C &\leftarrow E_C \\
  x_{12} &\leftarrow V_C \\
  V_{12} &\leftarrow x_{12} \\
  V_F &\leftarrow 0 \\
  e_V &\leftarrow V_\mathrm{ref} + V_S + s_\mathrm{uel} V_\mathrm{uel} + s_\mathrm{oel} V_\mathrm{oel} - V_{12} - V_F \\
  x_{34} &\leftarrow e_V \\
  V_{34} &\leftarrow x_{34} \\
  x_{56} &\leftarrow V_{34} \\
  V_{56} &\leftarrow x_{56} \\
  V_R &\leftarrow \min\left(\max\left(K_A V_{56}, V_R^{\min}\right), V_R^{\max}\right)
\end{aligned}
```

A limited state starts within its limits.

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|----------------
`efd`   | [p.u.] | Field-voltage output                  | $E_\mathrm{fd}$
`ve`    | [p.u.] | Alternator voltage behind commutation | $V_E$
`vr`    | [p.u.] | Voltage-regulator output              | $V_R$
`vfe`   | [p.u.] | Exciter field-current feedback        | $V_\mathrm{FE}$

## Appendix A: Rectifier Loading

```math
\begin{aligned}
  f(I_N) =
    \begin{cases}
      1 & I_N \le 0 \\
      1 - \dfrac{I_N}{\sqrt{3}} & 0 < I_N \le \dfrac{\sqrt{3}}{4} \\
      \sqrt{\dfrac{3}{4} - I_N^2} & \dfrac{\sqrt{3}}{4} < I_N < \dfrac{3}{4} \\
      \sqrt{3}(1 - I_N) & \dfrac{3}{4} \le I_N \le 1 \\
      0 & I_N > 1
    \end{cases}
\end{aligned}
```

The model evaluates this curve with one smooth
[`clamp`](../../../../CommonMath.md#clamp) per mode.

## Appendix B: Lower-Limit Antiwindup

```math
\begin{aligned}
  \text{awmin}(x, f; \ell) =
    \begin{cases}
      f & x > \ell \\
      \text{max}(f, 0) & x \le \ell
    \end{cases}
\end{aligned}
```

The model evaluates this rule as
$\left[\text{above}(x; \ell) + (1 - \text{above}(x; \ell))\,\sigma(f)\right] f$ with the
smooth [`above`](../../../../CommonMath.md#above) and
[$\sigma$](../../../../CommonMath.md#logistic-function).
