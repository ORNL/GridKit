# PSS1A

PSS1A is the IEEE single-input stabilizer with a transducer, a washout, a
second-order notch filter, two lead-lag blocks, an output limit, and a voltage
cutout.

## Notes

- The stabilizer input code `Ics` is replaced by the signal attached to
  `input`, which carries the units and base of the selected signal: speed
  deviation, bus frequency deviation, electrical power, accelerating power, bus
  voltage, or its derivative.
- The cutout thresholds are absolute voltages. A zero threshold disables its
  side. The output is zero above `Vcu` and below `Vcl`; Fig. 1 prints `Vcu` in
  both conditions.
- The cutout signal is `vct`, or the terminal voltage when `vct` is unattached.
- A washout with $T_5$ at its floor $\epsilon_T$ or below passes its input. The
  notch filter is a lag with $A_2 = 0$ and passes its input with $A_1 = A_2 =
  0$.

## Block Diagram

![PSS1A stabilizer block diagram](../../../../../docs/Figures/PhasorDynamics/PSS1A/diagram.png)

Figure 1: PSS1A stabilizer model. Figure courtesy of the
[PowerWorld PSS1A model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Stabilizer%20PSS1A.htm).

## Model Parameters

Symbol                | Units  | JSON    | Description                               | Typical Value | Note
----------------------|--------|---------|-------------------------------------------|---------------|-----
$A_1$                 | [s]    | `A1`    | Notch denominator coefficient             | 0.0           |
$A_2$                 | [s^2]  | `A2`    | Notch denominator coefficient             | 0.0           |
$T_1$                 | [s]    | `T1`    | First lead-lag numerator time constant    | 0.25          |
$T_2$                 | [s]    | `T2`    | First lead-lag denominator time constant  | 0.03          |
$T_3$                 | [s]    | `T3`    | Second lead-lag numerator time constant   | 0.25          |
$T_4$                 | [s]    | `T4`    | Second lead-lag denominator time constant | 0.03          |
$T_5$                 | [s]    | `T5`    | Washout time constant                     | 20.0          |
$T_6$                 | [s]    | `T6`    | Transducer time constant                  | 0.02          |
$K_\mathrm{s}$        | [p.u.] | `Ks`    | Stabilizer gain                           | 10.0          |
$L_\mathrm{s}^{\max}$ | [p.u.] | `Lsmax` | Maximum stabilizer output                 | 0.1           |
$L_\mathrm{s}^{\min}$ | [p.u.] | `Lsmin` | Minimum stabilizer output                 | -0.1          |
$V_\mathrm{cu}$       | [p.u.] | `Vcu`   | Upper cutout threshold                    | 0.0           |
$V_\mathrm{cl}$       | [p.u.] | `Vcl`   | Lower cutout threshold                    | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_2, T_4, T_5, T_6\} \\
  A_1, A_2, T_1, T_3, V_\mathrm{cu}, V_\mathrm{cl} &\ge 0 \\
  A_1 &> 0 \quad \text{if } A_2 > 0 \\
  L_\mathrm{s}^{\min} &\le 0 \le L_\mathrm{s}^{\max} \\
  V_\mathrm{cl} &< V_\mathrm{cu} \quad \text{if } V_\mathrm{cu} > 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  s_W &= \begin{cases} 1 & T_5 > \epsilon_T \\
  0 & T_5 = \epsilon_T \end{cases} \\
  s_2 &= \begin{cases} 1 & A_2 > 0 \\
  0 & A_2 = 0 \end{cases} \\
  s_0 &= \begin{cases} 1 & A_1 = A_2 = 0 \\
  0 & \text{otherwise} \end{cases} \\
  r_2 &= \begin{cases} \dfrac{1}{A_2} & A_2 > 0 \\
  0 & A_2 = 0 \end{cases} \\
  r_1 &= \begin{cases} \dfrac{1}{A_1} & A_2 = 0, \; A_1 > 0 \\
  0 & \text{otherwise} \end{cases} \\
  s_\mathrm{cu} &= \begin{cases} 1 & V_\mathrm{cu} > 0 \\
  0 & V_\mathrm{cu} = 0 \end{cases} \\
  s_\mathrm{cl} &= \begin{cases} 1 & V_\mathrm{cl} > 0 \\
  0 & V_\mathrm{cl} = 0 \end{cases} \\
  s_\mathrm{ct} &= \begin{cases} 1 & \text{signal \texttt{vct} attached} \\ 0 & \text{otherwise} \end{cases}
\end{aligned}
```

## Model Ports

Name     | Port   | Init  | Description
---------|--------|-------|---------------------------
`bus`    | Bus    | Known | Terminal bus voltage
`input`  | Input  | Known | Stabilizer input; required
`vct`    | Input  | Known | Cutout signal
`output` | Output | Known | Limited stabilizer signal

## Model Variables

### Internal Variables

#### Differential

Symbol | Units    | Description                 | Note
-------|----------|-----------------------------|--------------
$x_1$  | [p.u.]   | Transducer state            |
$x_2$  | [p.u.]   | Washout state               |
$x_3$  | [p.u./s] | Notch filter internal state | Rate of $x_4$
$x_4$  | [p.u.]   | Notch filter output state   |
$x_5$  | [p.u.]   | First lead-lag state        |
$x_6$  | [p.u.]   | Second lead-lag state       |

#### Algebraic

Symbol          | Units  | Description               | Note
----------------|--------|---------------------------|---------------------------
$V_\mathrm{ss}$ | [p.u.] | Limited stabilizer signal | Published through `output`

### External Variables

#### Differential

None.

#### Algebraic

Symbol          | Units  | Description                           | Note
----------------|--------|---------------------------------------|--------------------
$V_r$           | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$           | [p.u.] | Terminal voltage, imaginary component | Bus input
$u$             | [p.u.] | Stabilizer input                      | Signal port `input`
$V_\mathrm{ct}$ | [p.u.] | Cutout signal                         | Signal port `vct`

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`below`](../../../../CommonMath.md#below), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  v_2 &= K_\mathrm{s} x_1 - s_W x_2 \\
  v_3 &= x_4 + s_0(v_2 - x_4) \\
  v_4 &= \text{leadlag}(v_3, x_5; T_1, T_2) \\
  v_5 &= \text{leadlag}(v_4, x_6; T_3, T_4) \\
  V_c &= E_C + s_\mathrm{ct}(V_\mathrm{ct} - E_C) \\
  c_\mathrm{u} &= 1 + s_\mathrm{cu}\left[\text{below}(V_c;\, V_\mathrm{cu}) - 1\right] \\
  c_\mathrm{l} &= 1 + s_\mathrm{cl}\left[\text{above}(V_c;\, V_\mathrm{cl}) - 1\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_1 + \dfrac{1}{T_6}(u - x_1) \\
  0 &= -\dot{x}_2 + \dfrac{1}{T_5}(K_\mathrm{s} x_1 - x_2) \\
  0 &= -\dot{x}_3 + r_2(v_2 - x_4 - A_1 x_3) \\
  0 &= -\dot{x}_4 + s_2 x_3 + r_1(v_2 - x_4) \\
  0 &= -\dot{x}_5 + \dfrac{1}{T_2}(v_3 - x_5) \\
  0 &= -\dot{x}_6 + \dfrac{1}{T_4}(v_4 - x_6)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_\mathrm{ss} + c_\mathrm{u} c_\mathrm{l}\,\text{clamp}(v_5;\, L_\mathrm{s}^{\min}, L_\mathrm{s}^{\max})
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol          | Units  | JSON     | Description               | Default
----------------|--------|----------|---------------------------|--------
$V_\mathrm{ss}$ | [p.u.] | `output` | Limited stabilizer signal |
$u$             | [p.u.] | `input`  | Stabilizer input          | 0.0
$V_\mathrm{ct}$ | [p.u.] | `vct`    | Cutout signal             | 0.0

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
  x_1 &\leftarrow u \\
  x_2 &\leftarrow K_\mathrm{s} x_1 \\
  x_3 &\leftarrow 0 \\
  x_4, x_5, x_6 &\leftarrow (1 - s_W) x_2 \\
  v_2 &\leftarrow K_\mathrm{s} x_1 - s_W x_2 \\
  v_3 &\leftarrow x_4 + s_0(v_2 - x_4) \\
  x_5 &\leftarrow v_3 \\
  v_4 &\leftarrow x_5 \\
  x_6 &\leftarrow v_4
\end{aligned}
```

## Monitors

Monitor | Units  | Description               | Note
--------|--------|---------------------------|----------------
`vss`   | [p.u.] | Limited stabilizer signal | $V_\mathrm{ss}$
