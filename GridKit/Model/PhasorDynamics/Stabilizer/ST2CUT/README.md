# ST2CUT

ST2CUT is a dual-input stabilizer with a washout, three lead-lag blocks, an
output limit, and a terminal-voltage cutout.

## Notes

- The input codes `IC1` and `IC2` are replaced by the signals attached to
  `input1` and `input2`, which carry the units and base of the selected signal.
- The cutout thresholds are deviations from the initial terminal voltage. A
  zero threshold disables its side.
- A washout with $T_4$ at its floor $\epsilon_T$ or below passes its input.

## Block Diagram

![ST2CUT stabilizer block diagram](../../../../../docs/Figures/PhasorDynamics/ST2CUT/diagram.png)

Figure 1: ST2CUT stabilizer model. Figure courtesy of the
[PowerWorld ST2CUT model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Stabilizer%20ST2CUT.htm).

## Model Parameters

Symbol          | Units  | JSON    | Description                               | Typical Value | Note
----------------|--------|---------|-------------------------------------------|---------------|-----
$K_1$           | [p.u.] | `K1`    | First input gain                          | 1.0           |
$K_2$           | [p.u.] | `K2`    | Second input gain                         | 0.0           |
$T_1$           | [s]    | `T1`    | First input time constant                 | 0.02          |
$T_2$           | [s]    | `T2`    | Second input time constant                | 0.02          |
$T_3$           | [s]    | `T3`    | Washout numerator time constant           | 10.0          |
$T_4$           | [s]    | `T4`    | Washout denominator time constant         | 10.0          |
$T_5$           | [s]    | `T5`    | First lead-lag numerator time constant    | 0.1           |
$T_6$           | [s]    | `T6`    | First lead-lag denominator time constant  | 0.02          |
$T_7$           | [s]    | `T7`    | Second lead-lag numerator time constant   | 0.1           |
$T_8$           | [s]    | `T8`    | Second lead-lag denominator time constant | 0.02          |
$T_9$           | [s]    | `T9`    | Third lead-lag numerator time constant    | 0.0           |
$T_{10}$        | [s]    | `T10`   | Third lead-lag denominator time constant  | 0.0           |
$L_S^{\max}$    | [p.u.] | `Lsmax` | Maximum stabilizer output                 | 0.1           |
$L_S^{\min}$    | [p.u.] | `Lsmin` | Minimum stabilizer output                 | -0.1          |
$V_\mathrm{CU}$ | [p.u.] | `Vcu`   | Upper cutout threshold                    | 0.0           |
$V_\mathrm{CL}$ | [p.u.] | `Vcl`   | Lower cutout threshold                    | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_1, T_2, T_4, T_6, T_8, T_{10}\} \\
  T_3, T_5, T_7, T_9 &\ge 0 \\
  L_S^{\min} &\le 0 \le L_S^{\max} \\
  V_\mathrm{CL} &< V_\mathrm{CU} \quad \text{if } V_\mathrm{CL}, V_\mathrm{CU} \ne 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  s_W &= \begin{cases} 1 & T_4 > \epsilon_T \\
  0 & T_4 = \epsilon_T \end{cases} \\
  K_W &= 1 + s_W\left(\dfrac{T_3}{T_4} - 1\right) \\
  s_\mathrm{CU} &= \begin{cases} 1 & V_\mathrm{CU} \ne 0 \\
  0 & V_\mathrm{CU} = 0 \end{cases} \\
  s_\mathrm{CL} &= \begin{cases} 1 & V_\mathrm{CL} \ne 0 \\
  0 & V_\mathrm{CL} = 0 \end{cases}
\end{aligned}
```

## Model Ports

Name     | Port   | Init  | Description
---------|--------|-------|---------------------------------
`bus`    | Bus    | Known | Terminal bus voltage
`input1` | Input  | Known | First stabilizer input; required
`input2` | Input  | Known | Second stabilizer input
`output` | Output | Known | Limited stabilizer signal

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description           | Note
-------|--------|-----------------------|----------------------------------
$x_1$  | [p.u.] | Filtered first input  | State 1 in Fig. 1 before the gain
$x_2$  | [p.u.] | Filtered second input | State 2 in Fig. 1 before the gain
$x_3$  | [p.u.] | Washout state         | State 3 in Fig. 1
$x_4$  | [p.u.] | First lead-lag state  | State 4 in Fig. 1
$x_5$  | [p.u.] | Second lead-lag state | State 5 in Fig. 1
$x_6$  | [p.u.] | Third lead-lag state  | State 6 in Fig. 1

#### Algebraic

Symbol          | Units  | Description               | Note
----------------|--------|---------------------------|---------------------------
$V_\mathrm{ss}$ | [p.u.] | Limited stabilizer signal | Published through `output`

### External Variables

#### Differential

None.

#### Algebraic

Symbol | Units  | Description                           | Note
-------|--------|---------------------------------------|---------------------
$V_r$  | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$  | [p.u.] | Terminal voltage, imaginary component | Bus input
$u_1$  | [p.u.] | First stabilizer input                | Signal port `input1`
$u_2$  | [p.u.] | Second stabilizer input               | Signal port `input2`

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`below`](../../../../CommonMath.md#below), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  v_0 &= K_1 x_1 + K_2 x_2 \\
  v_1 &= K_W(v_0 - s_W x_3) \\
  v_2 &= \text{leadlag}(v_1, x_4; T_5, T_6) \\
  v_3 &= \text{leadlag}(v_2, x_5; T_7, T_8) \\
  v_4 &= \text{leadlag}(v_3, x_6; T_9, T_{10}) \\
  c_\mathrm{U} &= 1 + s_\mathrm{CU}\left[\text{below}(E_C - V_\mathrm{TO};\, V_\mathrm{CU}) - 1\right] \\
  c_\mathrm{L} &= 1 + s_\mathrm{CL}\left[\text{above}(E_C - V_\mathrm{TO};\, V_\mathrm{CL}) - 1\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_1 + \dfrac{1}{T_1}(u_1 - x_1) \\
  0 &= -\dot{x}_2 + \dfrac{1}{T_2}(u_2 - x_2) \\
  0 &= -\dot{x}_3 + \dfrac{1}{T_4}(v_0 - x_3) \\
  0 &= -\dot{x}_4 + \dfrac{1}{T_6}(v_1 - x_4) \\
  0 &= -\dot{x}_5 + \dfrac{1}{T_8}(v_2 - x_5) \\
  0 &= -\dot{x}_6 + \dfrac{1}{T_{10}}(v_3 - x_6)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_\mathrm{ss} + c_\mathrm{U} c_\mathrm{L}\,\text{clamp}(v_4;\, L_S^{\min}, L_S^{\max})
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol          | Units  | JSON     | Description               | Default
----------------|--------|----------|---------------------------|--------
$V_\mathrm{ss}$ | [p.u.] | `output` | Limited stabilizer signal |
$u_1$           | [p.u.] | `input1` | First stabilizer input    | 0.0
$u_2$           | [p.u.] | `input2` | Second stabilizer input   | 0.0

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
  x_1 &\leftarrow u_1 \\
  x_2 &\leftarrow u_2 \\
  v_0 &\leftarrow K_1 x_1 + K_2 x_2 \\
  x_3 &\leftarrow v_0 \\
  v_1 &\leftarrow K_W(v_0 - s_W x_3) \\
  x_4 &\leftarrow v_1 \\
  v_2 &\leftarrow x_4 \\
  x_5 &\leftarrow v_2 \\
  v_3 &\leftarrow x_5 \\
  x_6 &\leftarrow v_3 \\
  V_\mathrm{TO} &\leftarrow E_C
\end{aligned}
```

## Monitors

Monitor | Units  | Description               | Note
--------|--------|---------------------------|----------------
`vss`   | [p.u.] | Limited stabilizer signal | $V_\mathrm{ss}$
