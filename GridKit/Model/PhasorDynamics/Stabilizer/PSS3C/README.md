# PSS3C

PSS3C is the IEEE 421.5-2016 stabilizer that adds two washed-out input signals,
usually electrical power and speed deviation, and shapes the sum with two
second-order filters. An output logic needs a minimum electrical power.

## Notes

- The input codes `Ics1` and `Ics2` are replaced by the signals attached to
  `input1` and `input2`, which carry the units and base of the selected signal.
- A washout with $T_{Wk}$ at its floor $\epsilon_T$ or below passes its input.
- A filter with a zero $s^2$ denominator coefficient is a lead-lag block, and
  one with both denominator coefficients zero passes its input.
- The output logic is a smooth switch at one power and has no hysteresis, so
  `PSSDeactivation` must equal `PSSActivation`. Zero disables it and leaves
  `pelec` unused.
- `Xcomp` and `Tcomp` belong to the compensated frequency of input code 7. That
  signal comes from its source.

## Block Diagram

![PSS3C stabilizer block diagram](../../../../../docs/Figures/PhasorDynamics/PSS3C/diagram.png)

Figure 1: PSS3C stabilizer model. Figure courtesy of the
[PowerWorld PSS3C model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Stabilizer%20PSS3C.htm).

## Model Parameters

Symbol                        | Units  | JSON              | Description                                       | Typical Value | Note
------------------------------|--------|-------------------|---------------------------------------------------|---------------|-----
$K_{S1}$                      | [p.u.] | `K1`              | First input gain                                  | -0.3          |
$T_1$                         | [s]    | `T1`              | First input time constant                         | 0.012         |
$T_{W1}$                      | [s]    | `Tw1`             | First input washout time constant                 | 0.3           |
$K_{S2}$                      | [p.u.] | `K2`              | Second input gain                                 | 15.0          |
$T_2$                         | [s]    | `T2`              | Second input time constant                        | 0.012         |
$T_{W2}$                      | [s]    | `Tw2`             | Second input washout time constant                | 0.3           |
$T_{W3}$                      | [s]    | `Tw3`             | Common washout time constant                      | 0.6           |
$A_1$                         | [s]    | `A1`              | First filter numerator coefficient                | 0.359         |
$A_2$                         | [s^2]  | `A2`              | First filter numerator coefficient                | 0.586         |
$A_3$                         | [s]    | `A3`              | First filter denominator coefficient              | 0.429         |
$A_4$                         | [s^2]  | `A4`              | First filter denominator coefficient              | 0.564         |
$A_5$                         | [s]    | `A5`              | Second filter numerator coefficient               | 0.001         |
$A_6$                         | [s^2]  | `A6`              | Second filter numerator coefficient               | 0.0           |
$A_7$                         | [s]    | `A7`              | Second filter denominator coefficient             | 0.031         |
$A_8$                         | [s^2]  | `A8`              | Second filter denominator coefficient             | 0.0           |
$V_S^{\max}$                  | [p.u.] | `Vstmax`          | Maximum stabilizer output                         | 0.1           |
$V_S^{\min}$                  | [p.u.] | `Vstmin`          | Minimum stabilizer output                         | -0.1          |
$P_\mathrm{PSS}^\mathrm{on}$  | [MW]   | `PSSActivation`   | Electrical power above which the output is active | 0.0           |
$P_\mathrm{PSS}^\mathrm{off}$ | [MW]   | `PSSDeactivation` | Electrical power below which the output is zero   | 0.0           |
$T_\mathrm{pg}$               | [s]    | `Tpgfilt`         | Output logic power filter time constant           | 0.05          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_1, T_{W1}, T_2, T_{W2}, T_{W3}, T_\mathrm{pg}\} \\
  A_3, A_4, A_7, A_8, P_\mathrm{PSS}^\mathrm{on}, P_\mathrm{PSS}^\mathrm{off} &\ge 0 \\
  A_{4k-1} &> 0 \quad \text{if } A_{4k} > 0, \; k = 1, 2 \\
  A_{4k-2} &= 0 \quad \text{if } A_{4k} = 0, \; k = 1, 2 \\
  A_{4k-3} &= 0 \quad \text{if } A_{4k-1} = A_{4k} = 0, \; k = 1, 2 \\
  V_S^{\min} &\le 0 \le V_S^{\max} \\
  P_\mathrm{PSS}^\mathrm{off} &= P_\mathrm{PSS}^\mathrm{on}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  s_{Wk} &= \begin{cases} 1 & T_{Wk} > \epsilon_T \\
  0 & T_{Wk} = \epsilon_T \end{cases} \quad k = 1, 2, 3 \\
  s_{k2} &= \begin{cases} 1 & A_{4k} > 0 \\
  0 & A_{4k} = 0 \end{cases} \quad k = 1, 2 \\
  s_{k0} &= \begin{cases} 1 & A_{4k-1} = A_{4k} = 0 \\
  0 & \text{otherwise} \end{cases} \quad k = 1, 2 \\
  r_{k2} &= \begin{cases} \dfrac{1}{A_{4k}} & A_{4k} > 0 \\
  0 & A_{4k} = 0 \end{cases} \quad k = 1, 2 \\
  r_{k1} &= \begin{cases} \dfrac{1}{A_{4k-1}} & A_{4k} = 0, \; A_{4k-1} > 0 \\
  0 & \text{otherwise} \end{cases} \quad k = 1, 2 \\
  s_P &= \begin{cases} 1 & P_\mathrm{PSS}^\mathrm{on} > 0 \\
  0 & P_\mathrm{PSS}^\mathrm{on} = 0 \end{cases} \\
  P^\mathrm{on} &= \dfrac{P_\mathrm{PSS}^\mathrm{on}}{S^\mathrm{sys}}
\end{aligned}
```

## Model Ports

Name     | Port   | Init  | Description
---------|--------|-------|---------------------------------
`input1` | Input  | Known | First stabilizer input; required
`input2` | Input  | Known | Second stabilizer input
`pelec`  | Input  | Known | Machine electrical power
`output` | Output | Known | Limited stabilizer signal

## Model Variables

### Internal Variables

#### Differential

Symbol   | Units    | Description                  | Note
---------|----------|------------------------------|---------------------------------------
$x_1$    | [p.u.]   | Filtered first input         | State 1 in Fig. 1 before the gain
$x_2$    | [p.u.]   | Filtered second input        | State 2 in Fig. 1 before the gain
$x_3$    | [p.u.]   | First input washout state    | State 3 in Fig. 1
$x_4$    | [p.u.]   | Second input washout state   | State 4 in Fig. 1
$x_5$    | [p.u.]   | Common washout state         | State 5 in Fig. 1
$x_6$    | [p.u./s] | First filter internal state  | State 6 in Fig. 1; rate of $x_7$
$x_7$    | [p.u.]   | First filter output state    | State 7 in Fig. 1 before the numerator
$x_8$    | [p.u./s] | Second filter internal state | State 8 in Fig. 1; rate of $x_9$
$x_9$    | [p.u.]   | Second filter output state   | State 9 in Fig. 1 before the numerator
$x_{10}$ | [p.u.]   | Filtered electrical power    | State 10 in Fig. 1; system base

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
$u_1$          | [p.u.] | First stabilizer input   | Signal port `input1`
$u_2$          | [p.u.] | Second stabilizer input  | Signal port `input2`
$P_\mathrm{e}$ | [p.u.] | Machine electrical power | Signal port `pelec`; system base

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`clamp`](../../../../CommonMath.md#clamp).

```math
\begin{aligned}
  v_3 &= K_{S1} x_1 - s_{W1} x_3 \\
  v_4 &= K_{S2} x_2 - s_{W2} x_4 \\
  v_5 &= v_3 + v_4 - s_{W3} x_5 \\
  \delta_7 &= s_{12} x_6 + r_{11}(v_5 - x_7) \\
  \delta_6 &= r_{12}(v_5 - x_7 - A_3 x_6) \\
  v_6 &= x_7 + s_{10}(v_5 - x_7) + A_1 \delta_7 + A_2 \delta_6 \\
  \delta_9 &= s_{22} x_8 + r_{21}(v_6 - x_9) \\
  \delta_8 &= r_{22}(v_6 - x_9 - A_7 x_8) \\
  v_7 &= x_9 + s_{20}(v_6 - x_9) + A_5 \delta_9 + A_6 \delta_8 \\
  g_P &= 1 + s_P\left[\text{above}(x_{10};\, P^\mathrm{on}) - 1\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_1 + \dfrac{1}{T_1}(u_1 - x_1) \\
  0 &= -\dot{x}_2 + \dfrac{1}{T_2}(u_2 - x_2) \\
  0 &= -\dot{x}_3 + \dfrac{1}{T_{W1}}(K_{S1} x_1 - x_3) \\
  0 &= -\dot{x}_4 + \dfrac{1}{T_{W2}}(K_{S2} x_2 - x_4) \\
  0 &= -\dot{x}_5 + \dfrac{1}{T_{W3}}(v_3 + v_4 - x_5) \\
  0 &= -\dot{x}_6 + \delta_6 \\
  0 &= -\dot{x}_7 + \delta_7 \\
  0 &= -\dot{x}_8 + \delta_8 \\
  0 &= -\dot{x}_9 + \delta_9 \\
  0 &= -\dot{x}_{10} + \dfrac{1}{T_\mathrm{pg}}(P_\mathrm{e} - x_{10})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_\mathrm{ss} + g_P\,\text{clamp}(v_7;\, V_S^{\min}, V_S^{\max})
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
$P_\mathrm{e}$  | [p.u.] | `pelec`  | Machine electrical power  | 0.0

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  x_1 &\leftarrow u_1 \\
  x_2 &\leftarrow u_2 \\
  x_3 &\leftarrow K_{S1} x_1 \\
  x_4 &\leftarrow K_{S2} x_2 \\
  v_3 &\leftarrow K_{S1} x_1 - s_{W1} x_3 \\
  v_4 &\leftarrow K_{S2} x_2 - s_{W2} x_4 \\
  x_5 &\leftarrow v_3 + v_4 \\
  x_{10} &\leftarrow P_\mathrm{e} \\
  x_7 &\leftarrow (1 - s_{W3}) x_5 \\
  x_9 &\leftarrow x_7 \\
  x_6 &\leftarrow 0 \\
  x_8 &\leftarrow 0
\end{aligned}
```

## Monitors

Monitor | Units  | Description               | Note
--------|--------|---------------------------|----------------
`vss`   | [p.u.] | Limited stabilizer signal | $V_\mathrm{ss}$
