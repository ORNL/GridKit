# IVOST

IVOST is the IVO power-sensitive stabilizer, a cascade of three gain and
lead-lag stages with limited outputs.

## Notes

- The first two stages have anti-windup limits; the limits of the third act on
  the output alone.
- A stage with a zero numerator constant is a washout. The typical first stage
  is one.

## Block Diagram

![IVOST stabilizer block diagram](../../../../../docs/Figures/PhasorDynamics/IVOST/diagram.png)

Figure 1: IVOST stabilizer model. Figure courtesy of the
[PowerWorld IVOST model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Stabilizer%20IVOST.htm).

## Model Parameters

Symbol            | Units  | JSON    | Description                            | Typical Value | Note
------------------|--------|---------|----------------------------------------|---------------|-----
$S^\mathrm{mach}$ | [MVA]  | `mva`   | Machine power base                     | 100.0         |
$K_1$             | [p.u.] | `K1`    | First stage gain                       | 1.0           |
$A_1$             | [p.u.] | `A1`    | First stage numerator constant         | 0.0           |
$A_2$             | [p.u.] | `A2`    | First stage denominator constant       | 1.0           |
$T_1$             | [s]    | `T1`    | First stage numerator time constant    | 5.0           |
$T_2$             | [s]    | `T2`    | First stage denominator time constant  | 5.0           |
$V_1^{\max}$      | [p.u.] | `VMax1` | First stage maximum output             | 1.0           |
$V_1^{\min}$      | [p.u.] | `VMin1` | First stage minimum output             | -1.0          |
$K_3$             | [p.u.] | `K3`    | Second stage gain                      | 1.0           |
$A_3$             | [p.u.] | `A3`    | Second stage numerator constant        | 1.0           |
$A_4$             | [p.u.] | `A4`    | Second stage denominator constant      | 1.0           |
$T_3$             | [s]    | `T3`    | Second stage numerator time constant   | 0.0           |
$T_4$             | [s]    | `T4`    | Second stage denominator time constant | 0.15          |
$V_3^{\max}$      | [p.u.] | `VMax3` | Second stage maximum output            | 1.0           |
$V_3^{\min}$      | [p.u.] | `VMin3` | Second stage minimum output            | -1.0          |
$K_5$             | [p.u.] | `K5`    | Third stage gain                       | -0.5          |
$A_5$             | [p.u.] | `A5`    | Third stage numerator constant         | 1.0           |
$A_6$             | [p.u.] | `A6`    | Third stage denominator constant       | 1.0           |
$T_5$             | [s]    | `T5`    | Third stage numerator time constant    | 0.0           |
$T_6$             | [s]    | `T6`    | Third stage denominator time constant  | 0.02          |
$V_5^{\max}$      | [p.u.] | `VMax5` | Third stage maximum output             | 0.05          |
$V_5^{\min}$      | [p.u.] | `VMin5` | Third stage minimum output             | -0.05         |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_2, T_4, T_6\} \\
  S^\mathrm{mach} &> 0 \\
  T_1, T_3, T_5 &\ge 0 \\
  A_2, A_4, A_6 &> 0 \\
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
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{mach}}
\end{aligned}
```

## Model Ports

Name     | Port   | Init  | Description
---------|--------|-------|-----------------------------------
`pelec`  | Input  | Known | Machine electrical power; required
`output` | Output | Known | Limited stabilizer signal

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description        | Note
-------|--------|--------------------|----------------------------------
$x_1$  | [p.u.] | First stage state  | State 1 in Fig. 1; component base
$x_2$  | [p.u.] | Second stage state | State 2 in Fig. 1
$x_3$  | [p.u.] | Third stage state  | State 3 in Fig. 1

#### Algebraic

Symbol          | Units  | Description               | Note
----------------|--------|---------------------------|---------------------------
$V_\mathrm{ss}$ | [p.u.] | Limited stabilizer signal | Published through `output`

### External Variables

#### Differential

None.

#### Algebraic

Symbol         | Units  | Description              | Note
---------------|--------|--------------------------|---------------------------------
$P_\mathrm{e}$ | [p.u.] | Machine electrical power | Signal port `pelec`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp).

```math
\begin{aligned}
  y_1 &= x_1 + \dfrac{K_1 T_1}{T_2} k_\mathrm{base} P_\mathrm{e} \\
  V_1 &= \text{clamp}(y_1;\, V_1^{\min}, V_1^{\max}) \\
  y_3 &= x_2 + \dfrac{K_3 T_3}{T_4} V_1 \\
  V_3 &= \text{clamp}(y_3;\, V_3^{\min}, V_3^{\max})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_1 + \text{antiwindup}\left(y_1, \dfrac{1}{T_2}\left[K_1\left(A_1 - \dfrac{A_2 T_1}{T_2}\right) k_\mathrm{base} P_\mathrm{e} - A_2 x_1\right];\, V_1^{\min}, V_1^{\max}\right) \\
  0 &= -\dot{x}_2 + \text{antiwindup}\left(y_3, \dfrac{1}{T_4}\left[K_3\left(A_3 - \dfrac{A_4 T_3}{T_4}\right) V_1 - A_4 x_2\right];\, V_3^{\min}, V_3^{\max}\right) \\
  0 &= -\dot{x}_3 + \dfrac{1}{T_6}\left[K_5\left(A_5 - \dfrac{A_6 T_5}{T_6}\right) V_3 - A_6 x_3\right]
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_\mathrm{ss} + \text{clamp}\left(x_3 + \dfrac{K_5 T_5}{T_6} V_3;\, V_5^{\min}, V_5^{\max}\right)
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  P_\mathrm{e} &\leftarrow \text{machine electrical power}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  y_1 &\leftarrow \dfrac{K_1 A_1}{A_2} k_\mathrm{base} P_\mathrm{e} \\
  x_1 &\leftarrow y_1 - \dfrac{K_1 T_1}{T_2} k_\mathrm{base} P_\mathrm{e} \\
  V_1 &\leftarrow \text{clamp}(y_1;\, V_1^{\min}, V_1^{\max}) \\
  y_3 &\leftarrow \dfrac{K_3 A_3}{A_4} V_1 \\
  x_2 &\leftarrow y_3 - \dfrac{K_3 T_3}{T_4} V_1 \\
  V_3 &\leftarrow \text{clamp}(y_3;\, V_3^{\min}, V_3^{\max}) \\
  x_3 &\leftarrow K_5\left(\dfrac{A_5}{A_6} - \dfrac{T_5}{T_6}\right) V_3 \\
  V_\mathrm{ss} &\leftarrow \text{clamp}\left(\dfrac{K_5 A_5}{A_6} V_3;\, V_5^{\min}, V_5^{\max}\right)
\end{aligned}
```

Initialization rejects $V_1$ or $V_3$ outside its limits.

### Output Initialization

None.

## Monitors

Monitor | Units  | Description               | Note
--------|--------|---------------------------|----------------
`vss`   | [p.u.] | Limited stabilizer signal | $V_\mathrm{ss}$
