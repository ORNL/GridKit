# WSCCST

WSCCST is the WSCC power system stabilizer, with a main input signal, a
terminal-voltage signal, a washout, three lead-lag blocks, a voltage boost
signal for transient stability, and a terminal-voltage cutoff.

## Notes

- The input code `Ics` is replaced by the signal attached to `input`, which
  carries the units and base of the selected signal.
- A washout with $T_Q$ at its floor $\epsilon_T$ or below passes its input.
- `Sw1` enables the voltage boost path and `boost` moves its switch. A constant
  position is washed out, so the path acts only when `boost` changes.
- $V_\mathrm{tl}$ is the upper limit of the boost signal, as in the diagram.
- A zero or negative `Vcutoff` disables the cutoff.
- The frequency boost path starts from a timed trigger and is not modeled.
  `Kboost` must be zero, and its parameters `T1` to `T4`, `Dw1`, `Dw2`, `Ddwt`,
  and `Tdelay` are omitted.

## Block Diagram

![WSCCST stabilizer block diagram](../../../../../docs/Figures/PhasorDynamics/WSCCST/diagram.png)

Figure 1: WSCCST stabilizer model. Figure courtesy of the
[PowerWorld WSCCST model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Stabilizer%20WSCCST.htm).

## Model Parameters

Symbol              | Units     | JSON      | Description                                               | Typical Value | Note
--------------------|-----------|-----------|-----------------------------------------------------------|---------------|-------------
$K_{QV}$            | [p.u.]    | `Kqv`     | Voltage deviation gain                                    | 0.0           |
$T_{QV}$            | [s]       | `Tqv`     | Voltage transducer time constant                          | 0.02          |
$K_{QS}$            | [p.u.]    | `Kqs`     | Main input signal gain                                    | 20.0          |
$T_{QS}$            | [s]       | `Tqs`     | Main input signal transducer time constant                | 0.02          |
$T_Q$               | [s]       | `Tq`      | Washout time constant                                     | 10.0          |
$T_{Q1}$            | [s]       | `Tq1`     | First lead-lag denominator time constant                  | 0.025         |
$T_{Q1}'$           | [s]       | `Tpq1`    | First lead-lag numerator time constant                    | 0.15          |
$T_{Q2}$            | [s]       | `Tq2`     | Second lead-lag denominator time constant                 | 0.025         |
$T_{Q2}'$           | [s]       | `Tpq2`    | Second lead-lag numerator time constant                   | 0.15          |
$T_{Q3}$            | [s]       | `Tq3`     | Third lead-lag denominator time constant                  | 0.0           |
$T_{Q3}'$           | [s]       | `Tpq3`    | Third lead-lag numerator time constant                    | 0.0           |
$V_S^{\max}$        | [p.u.]    | `Vsmax`   | Maximum stabilizer output                                 | 0.1           |
$V_\mathrm{cutoff}$ | [p.u.]    | `Vcutoff` | Terminal voltage deviation above which the output is zero | 0.0           |
$V_S^{\min}$        | [p.u.]    | `Vslow`   | Minimum stabilizer output                                 | -0.1          |
$K_\mathrm{boost}$  | [p.u.]    | `Kboost`  | Frequency boost signal                                    | 0.0           | Must be zero
$s_\mathrm{sw}$     | [boolean] | `Sw1`     | Voltage boost switch                                      | `false`       |
$T_{d1}$            | [s]       | `Td1`     | Voltage boost lag time constant                           | 0.1           |
$T_{d2}$            | [s]       | `Td2`     | Voltage boost washout time constant                       | 10.0          |
$V_\mathrm{tl}$     | [p.u.]    | `Vtl`     | Voltage boost upper limit                                 | 0.1           |
$V_K$               | [p.u.]    | `Vk`      | Voltage boost signal magnitude                            | 0.1           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_{QV}, T_{QS}, T_Q, T_{Q1}, T_{Q2}, T_{Q3}, T_{d1}, T_{d2}\} \\
  T_{Q1}', T_{Q2}', T_{Q3}' &\ge 0 \\
  s_\mathrm{sw} &\in \{0, 1\} \\
  V_S^{\min} &\le 0 \le V_S^{\max} \\
  K_\mathrm{boost} &= 0 \\
  V_\mathrm{tl} &> 0 \quad \text{if } s_\mathrm{sw} = 1
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  s_Q &= \begin{cases} 1 & T_Q > \epsilon_T \\
  0 & T_Q = \epsilon_T \end{cases} \\
  s_{d2} &= \begin{cases} 1 & T_{d2} > \epsilon_T \\
  0 & T_{d2} = \epsilon_T \end{cases} \\
  s_C &= \begin{cases} 1 & V_\mathrm{cutoff} > 0 \\
  0 & V_\mathrm{cutoff} \le 0 \end{cases}
\end{aligned}
```

## Model Ports

Name     | Port   | Init  | Description
---------|--------|-------|------------------------------
`bus`    | Bus    | Known | Terminal bus voltage
`input`  | Input  | Known | Stabilizer input; required
`boost`  | Input  | Known | Voltage boost switch position
`output` | Output | Known | Limited stabilizer signal

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description                 | Note
-------|--------|-----------------------------|------------------
$x_1$  | [p.u.] | Voltage transducer state    | State 1 in Fig. 1
$x_2$  | [p.u.] | Filtered input signal       | State 2 in Fig. 1
$x_3$  | [p.u.] | Washout state               | State 3 in Fig. 1
$x_4$  | [p.u.] | First lead-lag state        | State 4 in Fig. 1
$x_5$  | [p.u.] | Second lead-lag state       | State 5 in Fig. 1
$x_6$  | [p.u.] | Third lead-lag state        | State 6 in Fig. 1
$x_7$  | [p.u.] | Voltage boost lag state     |
$x_8$  | [p.u.] | Voltage boost washout state |

#### Algebraic

Symbol          | Units  | Description               | Note
----------------|--------|---------------------------|---------------------------
$V_\mathrm{ss}$ | [p.u.] | Limited stabilizer signal | Published through `output`

### External Variables

#### Differential

None.

#### Algebraic

Symbol | Units  | Description                           | Note
-------|--------|---------------------------------------|---------------------------------------------
$V_r$  | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$  | [p.u.] | Terminal voltage, imaginary component | Bus input
$u$    | [p.u.] | Stabilizer input                      | Signal port `input`
$u_B$  | [-]    | Voltage boost switch position         | Signal port `boost`; zero: open; one: closed

## Model Equations

Functions: [`clamp`](../../../../CommonMath.md#clamp), [`inside`](../../../../CommonMath.md#inside), [`leadlag`](../../../../CommonMath.md#lead-lag), [`min`](../../../../CommonMath.md#minimum).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  v_0 &= x_1 + K_{QS} x_2 \\
  v_1 &= v_0 - s_Q x_3 \\
  v_2 &= \text{leadlag}(v_1, x_4; T_{Q1}', T_{Q1}) \\
  v_3 &= \text{leadlag}(v_2, x_5; T_{Q2}', T_{Q2}) \\
  v_4 &= \text{leadlag}(v_3, x_6; T_{Q3}', T_{Q3}) \\
  v_B &= s_\mathrm{sw}\,\text{min}(x_7 - s_{d2} x_8, V_\mathrm{tl}) \\
  g_C &= 1 + s_C\left[\text{inside}(E_C - V_\mathrm{TO};\, -V_\mathrm{cutoff}, V_\mathrm{cutoff}) - 1\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_1 + \dfrac{1}{T_{QV}}\left[K_{QV}(E_C - V_\mathrm{TO}) - x_1\right] \\
  0 &= -\dot{x}_2 + \dfrac{1}{T_{QS}}(u - x_2) \\
  0 &= -\dot{x}_3 + \dfrac{1}{T_Q}(v_0 - x_3) \\
  0 &= -\dot{x}_4 + \dfrac{1}{T_{Q1}}(v_1 - x_4) \\
  0 &= -\dot{x}_5 + \dfrac{1}{T_{Q2}}(v_2 - x_5) \\
  0 &= -\dot{x}_6 + \dfrac{1}{T_{Q3}}(v_3 - x_6) \\
  0 &= -\dot{x}_7 + \dfrac{1}{T_{d1}}(s_\mathrm{sw} V_K u_B - x_7) \\
  0 &= -\dot{x}_8 + \dfrac{1}{T_{d2}}(x_7 - x_8)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_\mathrm{ss} + g_C\left[\text{clamp}(v_4;\, V_S^{\min}, V_S^{\max}) + v_B\right]
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol          | Units  | JSON     | Description                   | Default
----------------|--------|----------|-------------------------------|--------
$V_\mathrm{ss}$ | [p.u.] | `output` | Limited stabilizer signal     |
$u$             | [p.u.] | `input`  | Stabilizer input              | 0.0
$u_B$           | -      | `boost`  | Voltage boost switch position | 1.0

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
  V_\mathrm{TO} &\leftarrow E_C \\
  x_1 &\leftarrow K_{QV}(E_C - V_\mathrm{TO}) \\
  x_2 &\leftarrow u \\
  v_0 &\leftarrow x_1 + K_{QS} x_2 \\
  x_3 &\leftarrow v_0 \\
  v_1 &\leftarrow v_0 - s_Q x_3 \\
  x_4 &\leftarrow v_1 \\
  v_2 &\leftarrow x_4 \\
  x_5 &\leftarrow v_2 \\
  v_3 &\leftarrow x_5 \\
  x_6 &\leftarrow v_3 \\
  x_7 &\leftarrow s_\mathrm{sw} V_K u_B \\
  x_8 &\leftarrow x_7
\end{aligned}
```

## Monitors

Monitor | Units  | Description               | Note
--------|--------|---------------------------|----------------
`vss`   | [p.u.] | Limited stabilizer signal | $V_\mathrm{ss}$
