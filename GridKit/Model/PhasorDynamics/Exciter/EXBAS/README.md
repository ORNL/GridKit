# EXBAS

EXBAS is the Basler static voltage regulator with a PI stage and a lead-lag,
feeding a DC or AC rotating exciter with rectifier loading.

## Notes

- The PI stage is not limited and winds up while $V_R$ is at a limit.
- $V_E$ has no lower limit.

## Block Diagram

![EXBAS exciter block diagram](../../../../../docs/Figures/PhasorDynamics/EXBAS/diagram.png)

Figure 1: EXBAS exciter model. Figure courtesy of the
[PowerWorld EXBAS model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20EXBAS.htm).

## Model Parameters

Symbol          | Units    | JSON    | Description                        | Typical Value | Note
----------------|----------|---------|------------------------------------|---------------|-----
$T_R$           | [s]      | `Tr`    | Voltage transducer time constant   | 0.0           |
$K_P$           | [p.u.]   | `Kp`    | Regulator proportional gain        | 40.0          |
$K_I$           | [p.u./s] | `Ki`    | Regulator integral gain            | 20.0          |
$K_A$           | [p.u.]   | `Ka`    | Bridge gain                        | 1.0           |
$T_A$           | [s]      | `Ta`    | Bridge time constant               | 0.02          |
$T_B$           | [s]      | `Tb`    | Lead-lag denominator time constant | 0.02          |
$T_C$           | [s]      | `Tc`    | Lead-lag numerator time constant   | 0.2           |
$V_R^{\max}$    | [p.u.]   | `Vrmax` | Maximum bridge output              | 7.3           |
$V_R^{\min}$    | [p.u.]   | `Vrmin` | Minimum bridge output              | 0.0           |
$K_F$           | [p.u.]   | `Kf`    | Rate feedback gain                 | 0.01          |
$T_F$           | [s]      | `Tf`    | Rate feedback time constant        | 1.0           |
$T_\mathrm{F1}$ | [s]      | `Tf1`   | Feedback lead time constant        | 0.0           |
$T_\mathrm{F2}$ | [s]      | `Tf2`   | Feedback lag time constant         | 0.0           |
$K_E$           | [p.u.]   | `Ke`    | Exciter field resistance constant  | 1.0           |
$T_E$           | [s]      | `Te`    | Exciter time constant              | 0.8           |
$K_C$           | [p.u.]   | `Kc`    | Rectifier loading factor           | 0.2           |
$K_D$           | [p.u.]   | `Kd`    | Demagnetizing factor               | 0.38          |
$E_1$           | [p.u.]   | `E1`    | First saturation voltage point     | 4.18          |
$S_E(E_1)$      | [p.u.]   | `SE1`   | Saturation coefficient at E1       | 0.1           |
$E_2$           | [p.u.]   | `E2`    | Second saturation voltage point    | 3.14          |
$S_E(E_2)$      | [p.u.]   | `SE2`   | Saturation coefficient at E2       | 0.03          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_A, T_B, T_F, T_\mathrm{F2}, T_E\} \\
  T_C, T_\mathrm{F1}, K_C &\ge 0 \\
  \lvert K_P\rvert + \lvert K_I\rvert &> 0 \\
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

Symbol          | Units  | Description                        | Note
----------------|--------|------------------------------------|------------------
$V_E$           | [p.u.] | Exciter voltage behind commutation | State 1 in Fig. 1
$V_C$           | [p.u.] | Filtered terminal voltage          | State 2 in Fig. 1
$V_R$           | [p.u.] | Bridge output                      | State 3 in Fig. 1
$x_I$           | [p.u.] | Regulator integral state           | State 4 in Fig. 1
$x_\mathrm{LL}$ | [p.u.] | Lead-lag state                     | State 5 in Fig. 1
$x_\mathrm{FL}$ | [p.u.] | Feedback lead-lag state            | State 6 in Fig. 1
$x_F$           | [p.u.] | Rate feedback state                | State 7 in Fig. 1

#### Algebraic

Symbol          | Units  | Description                    | Note
----------------|--------|--------------------------------|------------------------
$e_V$           | [p.u.] | Voltage error                  |
$e_I$           | [p.u.] | Regulator input                |
$V_\mathrm{PI}$ | [p.u.] | PI regulator output            |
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

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_\mathrm{FL} &= \text{leadlag}(V_R, x_\mathrm{FL}; T_\mathrm{F1}, T_\mathrm{F2}) \\
  V_F &= \dfrac{K_F}{T_F}(V_\mathrm{FL} - x_F)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_E + \dfrac{1}{T_E}(V_R - V_\mathrm{FE}) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{V}_R + \text{antiwindup}\left(V_R, \dfrac{1}{T_A}\left[K_A\,\text{leadlag}(V_\mathrm{PI}, x_\mathrm{LL}; T_C, T_B) - V_R\right];\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -\dot{x}_I + K_I e_I \\
  0 &= -\dot{x}_\mathrm{LL} + \dfrac{1}{T_B}(V_\mathrm{PI} - x_\mathrm{LL}) \\
  0 &= -\dot{x}_\mathrm{FL} + \dfrac{1}{T_\mathrm{F2}}(V_R - x_\mathrm{FL}) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_F}(V_\mathrm{FL} - x_F)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + V_\mathrm{ref} + s_\mathrm{uel} V_\mathrm{uel} + s_\mathrm{oel} V_\mathrm{oel} - V_C \\
  0 &= -e_I + e_V + V_S - V_F \\
  0 &= -V_\mathrm{PI} + K_P e_I + x_I \\
  0 &= -V_\mathrm{FE} + K_E V_E + S_B\,\text{qramp}(V_E - S_A) + K_D I_\mathrm{fd} \\
  0 &= -E_\mathrm{fd} + V_E f\!\left(\dfrac{K_C I_\mathrm{fd}}{V_E}\right)
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol           | Units  | JSON   | Description                        | Default
-----------------|--------|--------|------------------------------------|--------
$E_\mathrm{fd}$  | [p.u.] | `efd`  | Field-voltage output               |
$I_\mathrm{fd}$  | [p.u.] | `ifd`  | Machine field current              | 0.0
$V_S$            | [p.u.] | `vs`   | Stabilizer input signal            | 0.0
$V_\mathrm{uel}$ | [p.u.] | `vuel` | Under-excitation limiter input     | 0.0
$V_\mathrm{oel}$ | [p.u.] | `voel` | Over-excitation limiter input      | 0.0
$V_\mathrm{ref}$ | [p.u.] | `vref` | Voltage-control reference          | 0.0
$V_E$            | [p.u.] | `ve`   | Exciter voltage behind commutation |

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
  V_\mathrm{FE} &\leftarrow K_E V_E + S_B\,\text{qramp}(V_E - S_A) + K_D I_\mathrm{fd} \\
  V_C &\leftarrow E_C \\
  e_V &\leftarrow V_\mathrm{ref} + s_\mathrm{uel} V_\mathrm{uel} + s_\mathrm{oel} V_\mathrm{oel} - V_C \\
  V_R &\leftarrow V_\mathrm{FE} \\
  x_\mathrm{FL} &\leftarrow V_R \\
  V_\mathrm{FL} &\leftarrow x_\mathrm{FL} \\
  x_F &\leftarrow V_\mathrm{FL} \\
  V_F &\leftarrow 0 \\
  e_I &\leftarrow e_V + V_S - V_F \\
  V_\mathrm{PI} &\leftarrow \dfrac{V_R}{K_A} \\
  x_\mathrm{LL} &\leftarrow V_\mathrm{PI} \\
  x_I &\leftarrow V_\mathrm{PI} - K_P e_I
\end{aligned}
```

## Monitors

Monitor | Units  | Description                        | Note
--------|--------|------------------------------------|----------------
`efd`   | [p.u.] | Field-voltage output               | $E_\mathrm{fd}$
`ve`    | [p.u.] | Exciter voltage behind commutation | $V_E$
`vr`    | [p.u.] | Bridge output                      | $V_R$
`vfe`   | [p.u.] | Exciter field-current feedback     | $V_\mathrm{FE}$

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
