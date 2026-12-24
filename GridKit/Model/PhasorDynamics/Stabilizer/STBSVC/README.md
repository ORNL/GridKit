# STBSVC

STBSVC is the WECC supplementary signal for a static var compensator, with a
lag and a lead-lag block on each of two inputs, a washout, and a symmetric
output limit.

## Notes

- The input codes `IC1` and `IC2` are replaced by the signals attached to
  `input1` and `input2`, which carry the units and base of the selected signal.
- A washout with $T_\mathrm{S14}$ at its floor $\epsilon_T$ or below passes its
  input.

## Block Diagram

![STBSVC stabilizer block diagram](../../../../../docs/Figures/PhasorDynamics/STBSVC/diagram.png)

Figure 1: STBSVC stabilizer model. Figure courtesy of the
[PowerWorld STBSVC model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Stabilizer%20STBSVC.htm).

## Model Parameters

Symbol           | Units  | JSON   | Description                               | Typical Value | Note
-----------------|--------|--------|-------------------------------------------|---------------|-----
$K_\mathrm{S1}$  | [p.u.] | `Ks1`  | First input gain                          | 1.0           |
$T_\mathrm{S7}$  | [s]    | `Ts7`  | First input time constant                 | 0.02          |
$T_\mathrm{S8}$  | [s]    | `Ts8`  | First lead-lag numerator time constant    | 0.1           |
$T_\mathrm{S9}$  | [s]    | `Ts9`  | First lead-lag denominator time constant  | 0.05          |
$T_\mathrm{S13}$ | [s]    | `Ts13` | Washout numerator time constant           | 10.0          |
$T_\mathrm{S14}$ | [s]    | `Ts14` | Washout denominator time constant         | 10.0          |
$K_\mathrm{S3}$  | [p.u.] | `Ks3`  | Output gain                               | 0.1           |
$V_\mathrm{SCS}$ | [p.u.] | `Vscs` | Output limit                              | 0.1           |
$K_\mathrm{S2}$  | [p.u.] | `Ks2`  | Second input gain                         | 0.0           |
$T_\mathrm{S10}$ | [s]    | `Ts10` | Second input time constant                | 0.02          |
$T_\mathrm{S11}$ | [s]    | `Ts11` | Second lead-lag numerator time constant   | 0.0           |
$T_\mathrm{S12}$ | [s]    | `Ts12` | Second lead-lag denominator time constant | 0.05          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{S7}, T_\mathrm{S9}, T_\mathrm{S14}, T_\mathrm{S10}, T_\mathrm{S12}\} \\
  T_\mathrm{S8}, T_\mathrm{S13}, V_\mathrm{SCS}, T_\mathrm{S11} &\ge 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  s_W &= \begin{cases} 1 & T_\mathrm{S14} > \epsilon_T \\
  0 & T_\mathrm{S14} = \epsilon_T \end{cases} \\
  K_W &= 1 + s_W\left(\dfrac{T_\mathrm{S13}}{T_\mathrm{S14}} - 1\right)
\end{aligned}
```

## Model Ports

Name     | Port   | Init  | Description
---------|--------|-------|---------------------------------
`input1` | Input  | Known | First stabilizer input; required
`input2` | Input  | Known | Second stabilizer input
`output` | Output | Known | Limited stabilizer signal

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description           | Note
-------|--------|-----------------------|------------------
$x_1$  | [p.u.] | Filtered first input  | State 1 in Fig. 1
$x_2$  | [p.u.] | First lead-lag state  | State 2 in Fig. 1
$x_3$  | [p.u.] | Filtered second input | State 3 in Fig. 1
$x_4$  | [p.u.] | Second lead-lag state | State 4 in Fig. 1
$x_5$  | [p.u.] | Washout state         | State 5 in Fig. 1

#### Algebraic

Symbol          | Units  | Description               | Note
----------------|--------|---------------------------|---------------------------
$V_\mathrm{ss}$ | [p.u.] | Limited stabilizer signal | Published through `output`

### External Variables

#### Differential

None.

#### Algebraic

Symbol | Units  | Description             | Note
-------|--------|-------------------------|---------------------
$u_1$  | [p.u.] | First stabilizer input  | Signal port `input1`
$u_2$  | [p.u.] | Second stabilizer input | Signal port `input2`

## Model Equations

Functions: [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  v_1 &= \text{leadlag}(x_1, x_2; T_\mathrm{S8}, T_\mathrm{S9}) \\
  v_2 &= \text{leadlag}(x_3, x_4; T_\mathrm{S11}, T_\mathrm{S12}) \\
  v_3 &= K_W(v_1 + v_2 - s_W x_5)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_1 + \dfrac{1}{T_\mathrm{S7}}(K_\mathrm{S1} u_1 - x_1) \\
  0 &= -\dot{x}_2 + \dfrac{1}{T_\mathrm{S9}}(x_1 - x_2) \\
  0 &= -\dot{x}_3 + \dfrac{1}{T_\mathrm{S10}}(K_\mathrm{S2} u_2 - x_3) \\
  0 &= -\dot{x}_4 + \dfrac{1}{T_\mathrm{S12}}(x_3 - x_4) \\
  0 &= -\dot{x}_5 + \dfrac{1}{T_\mathrm{S14}}(v_1 + v_2 - x_5)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_\mathrm{ss} + \text{clamp}(K_\mathrm{S3} v_3;\, -V_\mathrm{SCS}, V_\mathrm{SCS})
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

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  x_1 &\leftarrow K_\mathrm{S1} u_1 \\
  x_2 &\leftarrow x_1 \\
  x_3 &\leftarrow K_\mathrm{S2} u_2 \\
  x_4 &\leftarrow x_3 \\
  v_1 &\leftarrow x_2 \\
  v_2 &\leftarrow x_4 \\
  x_5 &\leftarrow v_1 + v_2
\end{aligned}
```

## Monitors

Monitor | Units  | Description               | Note
--------|--------|---------------------------|----------------
`vss`   | [p.u.] | Limited stabilizer signal | $V_\mathrm{ss}$
