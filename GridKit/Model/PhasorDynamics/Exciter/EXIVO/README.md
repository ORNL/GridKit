# EXIVO

EXIVO is the IVO excitation-system model with a voltage transducer lag and a
cascade of three gain and lead-lag stages with limited outputs.

## Notes

- The first two stages have anti-windup limits; the limits of the third act on
  $E_\mathrm{fd}$ alone.
- A zero $A_2$, $A_4$, or $A_6$ makes the stage a proportional-integral block.

## Block Diagram

![EXIVO exciter block diagram](../../../../../docs/Figures/PhasorDynamics/EXIVO/diagram.png)

Figure 1: EXIVO exciter model. Figure courtesy of the
[PowerWorld EXIVO model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20EXIVO.htm).

## Model Parameters

Symbol       | Units  | JSON    | Description                            | Typical Value | Note
-------------|--------|---------|----------------------------------------|---------------|-----
$T_R$        | [s]    | `Tr`    | Voltage transducer time constant       | 0.02          |
$K_1$        | [p.u.] | `K1`    | First stage gain                       | 20.0          |
$A_1$        | [p.u.] | `A1`    | First stage numerator constant         | 1.0           |
$A_2$        | [p.u.] | `A2`    | First stage denominator constant       | 1.0           |
$T_1$        | [s]    | `T1`    | First stage numerator time constant    | 1.0           |
$T_2$        | [s]    | `T2`    | First stage denominator time constant  | 10.0          |
$V_1^{\max}$ | [p.u.] | `VMax1` | First stage maximum output             | 0.8           |
$V_1^{\min}$ | [p.u.] | `VMin1` | First stage minimum output             | -0.8          |
$K_3$        | [p.u.] | `K3`    | Second stage gain                      | 1.0           |
$A_3$        | [p.u.] | `A3`    | Second stage numerator constant        | 1.0           |
$A_4$        | [p.u.] | `A4`    | Second stage denominator constant      | 1.0           |
$T_3$        | [s]    | `T3`    | Second stage numerator time constant   | 0.1           |
$T_4$        | [s]    | `T4`    | Second stage denominator time constant | 0.05          |
$V_3^{\max}$ | [p.u.] | `VMax3` | Second stage maximum output            | 1.0           |
$V_3^{\min}$ | [p.u.] | `VMin3` | Second stage minimum output            | -1.0          |
$K_5$        | [p.u.] | `K5`    | Third stage gain                       | 10.0          |
$A_5$        | [p.u.] | `A5`    | Third stage numerator constant         | 1.0           |
$A_6$        | [p.u.] | `A6`    | Third stage denominator constant       | 1.0           |
$T_5$        | [s]    | `T5`    | Third stage numerator time constant    | 0.0           |
$T_6$        | [s]    | `T6`    | Third stage denominator time constant  | 0.02          |
$V_5^{\max}$ | [p.u.] | `VMax5` | Third stage maximum output             | 6.0           |
$V_5^{\min}$ | [p.u.] | `VMin5` | Third stage minimum output             | -5.0          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_2, T_4, T_6\} \\
  A_2, T_1, A_4, T_3, A_6, T_5 &\ge 0 \\
  K_1, K_3, K_5 &> 0 \\
  A_1, A_3, A_5 &> 0 \\
  V_1^{\min} &< V_1^{\max} \\
  V_3^{\min} &< V_3^{\max} \\
  V_5^{\min} &< V_5^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  s_\mathrm{uel} &= \begin{cases} 1 & \text{signal \texttt{vuel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  s_\mathrm{oel} &= \begin{cases} 1 & \text{signal \texttt{voel} attached} \\ 0 & \text{otherwise} \end{cases}
\end{aligned}
```

## Model Ports

Name   | Port   | Init    | Description
-------|--------|---------|-------------------------------
`bus`  | Bus    | Known   | Terminal bus voltage
`vref` | Input  | Unknown | Voltage-control reference
`vs`   | Input  | Known   | Stabilizer input signal
`vuel` | Input  | Known   | Under-excitation limiter input
`voel` | Input  | Known   | Over-excitation limiter input
`efd`  | Output | Known   | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description               | Note
-------|--------|---------------------------|------------------
$x_1$  | [p.u.] | First stage state         | State 1 in Fig. 1
$V_C$  | [p.u.] | Filtered terminal voltage | State 2 in Fig. 1
$x_3$  | [p.u.] | Second stage state        | State 3 in Fig. 1
$x_5$  | [p.u.] | Third stage state         | State 4 in Fig. 1

#### Algebraic

Symbol          | Units  | Description         | Note
----------------|--------|---------------------|------------------------
$e_V$           | [p.u.] | Voltage error       |
$V_1$           | [p.u.] | First stage output  |
$V_3$           | [p.u.] | Second stage output |
$E_\mathrm{fd}$ | [p.u.] | Field voltage       | Published through `efd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                           | Note
-----------------|--------|---------------------------------------|-------------------
$V_r$            | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$            | [p.u.] | Terminal voltage, imaginary component | Bus input
$V_\mathrm{ref}$ | [p.u.] | Voltage-control reference             | Signal port `vref`
$V_S$            | [p.u.] | Stabilizer input signal               | Signal port `vs`
$V_\mathrm{uel}$ | [p.u.] | Under-excitation limiter input        | Signal port `vuel`
$V_\mathrm{oel}$ | [p.u.] | Over-excitation limiter input         | Signal port `voel`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  y_1 &= x_1 + \dfrac{K_1 T_1}{T_2} e_V \\
  y_3 &= x_3 + \dfrac{K_3 T_3}{T_4} V_1
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_1 + \text{antiwindup}\left(y_1, \dfrac{1}{T_2}\left[K_1\left(A_1 - \dfrac{A_2 T_1}{T_2}\right) e_V - A_2 x_1\right];\, V_1^{\min}, V_1^{\max}\right) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{x}_3 + \text{antiwindup}\left(y_3, \dfrac{1}{T_4}\left[K_3\left(A_3 - \dfrac{A_4 T_3}{T_4}\right) V_1 - A_4 x_3\right];\, V_3^{\min}, V_3^{\max}\right) \\
  0 &= -\dot{x}_5 + \dfrac{1}{T_6}\left[K_5\left(A_5 - \dfrac{A_6 T_5}{T_6}\right) V_3 - A_6 x_5\right]
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + V_\mathrm{ref} + V_S + s_\mathrm{uel} V_\mathrm{uel} + s_\mathrm{oel} V_\mathrm{oel} - V_C \\
  0 &= -V_1 + \text{clamp}(y_1;\, V_1^{\min}, V_1^{\max}) \\
  0 &= -V_3 + \text{clamp}(y_3;\, V_3^{\min}, V_3^{\max}) \\
  0 &= -E_\mathrm{fd} + \text{clamp}\left(x_5 + \dfrac{K_5 T_5}{T_6} V_3;\, V_5^{\min}, V_5^{\max}\right)
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  V_r, V_i &\leftarrow \text{terminal bus voltage} \\
  E_\mathrm{fd} &\leftarrow \text{field voltage} \\
  V_S &\leftarrow \text{stabilizer input signal or 0} \\
  V_\mathrm{uel} &\leftarrow \text{under-excitation limiter input} \\
  V_\mathrm{oel} &\leftarrow \text{over-excitation limiter input}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  y_5 &\leftarrow \text{clamp}^{-1}(E_\mathrm{fd};\, V_5^{\min}, V_5^{\max}) \\
  V_3 &\leftarrow \dfrac{A_6}{A_5 K_5} y_5 \\
  x_5 &\leftarrow y_5 - \dfrac{K_5 T_5}{T_6} V_3 \\
  y_3 &\leftarrow \text{clamp}^{-1}(V_3;\, V_3^{\min}, V_3^{\max}) \\
  V_1 &\leftarrow \dfrac{A_4}{A_3 K_3} y_3 \\
  x_3 &\leftarrow y_3 - \dfrac{K_3 T_3}{T_4} V_1 \\
  y_1 &\leftarrow \text{clamp}^{-1}(V_1;\, V_1^{\min}, V_1^{\max}) \\
  e_V &\leftarrow \dfrac{A_2}{A_1 K_1} y_1 \\
  x_1 &\leftarrow y_1 - \dfrac{K_1 T_1}{T_2} e_V \\
  V_C &\leftarrow E_C
\end{aligned}
```

Initialization rejects $E_\mathrm{fd}$, $V_1$ or $V_3$ outside its limits.

### Output Initialization

```math
\begin{aligned}
  V_\mathrm{ref} &\leftarrow e_V + V_C - V_S - V_\mathrm{uel} - V_\mathrm{oel}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor | Units  | Description          | Note
--------|--------|----------------------|----------------
`efd`   | [p.u.] | Field-voltage output | $E_\mathrm{fd}$
`v1`    | [p.u.] | First stage output   | $V_1$
`v3`    | [p.u.] | Second stage output  | $V_3$
