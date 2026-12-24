# PSSSB

PSSSB is the IEEE PSS2A dual-input stabilizer with a voltage boost signal for
transient stability and a terminal-voltage cutoff.

## Notes

- The wiring is that of input codes `Ics1` = 1 and `Ics2` = 3, where 1 is the
  speed deviation and 3 the electrical power on machine base. Another signal
  can be wired to `speed` if it is a per-unit deviation, such as the bus
  frequency deviation.
- A washout with $T_{Wk}$ at its floor $\epsilon_T$ or below passes its input.
- The ramp-tracking filter has ten stages. The first $N$ carry the lead $T_8$,
  and stages beyond $M N$ pass their input. $N = 0$ bypasses the filter.
- `Sw1` enables the voltage boost path and `boost` moves its switch. A constant
  position is washed out, so the path acts only when `boost` changes.
- $V_\mathrm{tl}$ is the upper limit of the boost signal, as in the diagram.
- A zero or negative `Vcutoff` disables the cutoff.

## Block Diagram

![PSSSB stabilizer block diagram](../../../../../docs/Figures/PhasorDynamics/PSSSB/diagram.png)

Figure 1: PSSSB stabilizer model. Figure courtesy of the
[PowerWorld PSSSB model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Stabilizer%20PSSSB.htm).

## Model Parameters

Symbol                 | Units     | JSON      | Description                                               | Typical Value | Note
-----------------------|-----------|-----------|-----------------------------------------------------------|---------------|-----
$S^\mathrm{mach}$      | [MVA]     | `mva`     | Machine power base                                        | 100.0         |
$M$                    | [integer] | `M`       | Ramp-tracking filter denominator exponent                 | 5             |
$N$                    | [integer] | `N`       | Ramp-tracking filter exponent                             | 1             |
$T_{W1}$               | [s]       | `Tw1`     | First washout time constant of the speed input            | 10.0          |
$T_{W2}$               | [s]       | `Tw2`     | Second washout time constant of the speed input           | 10.0          |
$T_{W3}$               | [s]       | `Tw3`     | First washout time constant of the power input            | 10.0          |
$T_{W4}$               | [s]       | `Tw4`     | Second washout time constant of the power input           | 0.0           |
$T_6$                  | [s]       | `T6`      | Speed transducer time constant                            | 0.0           |
$T_7$                  | [s]       | `T7`      | Power transducer time constant                            | 10.0          |
$K_{S2}$               | [p.u.]    | `Ks2`     | Power transducer gain                                     | 1.0           |
$K_{S3}$               | [p.u.]    | `Ks3`     | Power gain into the ramp-tracking filter                  | 1.0           |
$K_{S4}$               | [p.u.]    | `Ks4`     | Power gain after the ramp-tracking filter                 | 1.0           |
$T_8$                  | [s]       | `T8`      | Ramp-tracking filter lead time constant                   | 0.5           |
$T_9$                  | [s]       | `T9`      | Ramp-tracking filter lag time constant                    | 0.1           |
$K_{S1}$               | [p.u.]    | `Ks1`     | Stabilizer gain                                           | 20.0          |
$T_1$                  | [s]       | `T1`      | First lead-lag numerator time constant                    | 0.15          |
$T_2$                  | [s]       | `T2`      | First lead-lag denominator time constant                  | 0.025         |
$T_3$                  | [s]       | `T3`      | Second lead-lag numerator time constant                   | 0.15          |
$T_4$                  | [s]       | `T4`      | Second lead-lag denominator time constant                 | 0.025         |
$V_\mathrm{ST}^{\max}$ | [p.u.]    | `Vstmax`  | Maximum stabilizer output                                 | 0.1           |
$V_\mathrm{ST}^{\min}$ | [p.u.]    | `Vstmin`  | Minimum stabilizer output                                 | -0.1          |
$s_\mathrm{sw}$        | [boolean] | `Sw1`     | Voltage boost switch                                      | `false`       |
$T_{d1}$               | [s]       | `Td1`     | Voltage boost lag time constant                           | 0.1           |
$T_{d2}$               | [s]       | `Td2`     | Voltage boost washout time constant                       | 10.0          |
$V_\mathrm{tl}$        | [p.u.]    | `Vtl`     | Voltage boost upper limit                                 | 0.1           |
$V_K$                  | [p.u.]    | `Vk`      | Voltage boost signal magnitude                            | 0.1           |
$V_\mathrm{cutoff}$    | [p.u.]    | `Vcutoff` | Terminal voltage deviation above which the output is zero | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_{W1}, T_{W2}, T_{W3}, T_{W4}, T_6, T_7, T_9, T_2, T_4, T_{d1}, T_{d2}\} \\
  S^\mathrm{mach} &> 0 \\
  T_8, T_1, T_3 &\ge 0 \\
  s_\mathrm{sw} &\in \{0, 1\} \\
  N = 0 \quad &\text{or} \quad M, N \ge 1, \; M N \le 10 \\
  V_\mathrm{ST}^{\min} &\le 0 \le V_\mathrm{ST}^{\max} \\
  V_\mathrm{tl} &> 0 \quad \text{if } s_\mathrm{sw} = 1
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{mach}} \\
  s_{Wk} &= \begin{cases} 1 & T_{Wk} > \epsilon_T \\
  0 & T_{Wk} = \epsilon_T \end{cases} \quad k = 1, \dots, 4 \\
  r_k &= \begin{cases} \dfrac{T_8}{T_9} & k \le N \\
  0 & N < k \le M N \\
  1 & k > M N \end{cases} \quad k = 1, \dots, 10 \\
  s_{d2} &= \begin{cases} 1 & T_{d2} > \epsilon_T \\
  0 & T_{d2} = \epsilon_T \end{cases} \\
  s_C &= \begin{cases} 1 & V_\mathrm{cutoff} > 0 \\
  0 & V_\mathrm{cutoff} \le 0 \end{cases}
\end{aligned}
```

## Model Ports

Name     | Port   | Init  | Description
---------|--------|-------|-----------------------------------
`bus`    | Bus    | Known | Terminal bus voltage
`speed`  | Input  | Known | Machine speed deviation; required
`pelec`  | Input  | Known | Machine electrical power; required
`boost`  | Input  | Known | Voltage boost switch position
`output` | Output | Known | Limited stabilizer signal

## Model Variables

### Internal Variables

#### Differential

Symbol   | Units  | Description                   | Note
---------|--------|-------------------------------|----------------------------------
$x_1$    | [p.u.] | First speed washout state     | State 1 in Fig. 1
$x_2$    | [p.u.] | Second speed washout state    | State 2 in Fig. 1
$x_3$    | [p.u.] | Speed transducer state        | State 3 in Fig. 1
$x_4$    | [p.u.] | First power washout state     | State 4 in Fig. 1; component base
$x_5$    | [p.u.] | Second power washout state    | State 5 in Fig. 1; component base
$x_6$    | [p.u.] | Power transducer state        | State 6 in Fig. 1
$x_7$    | [p.u.] | First lead-lag state          | State 7 in Fig. 1
$x_8$    | [p.u.] | Second lead-lag state         | State 8 in Fig. 1
$x_9$    | [p.u.] | Ramp-tracking filter state 1  | State 9 in Fig. 1
$x_{10}$ | [p.u.] | Ramp-tracking filter state 2  | State 10 in Fig. 1
$x_{11}$ | [p.u.] | Ramp-tracking filter state 3  | State 11 in Fig. 1
$x_{12}$ | [p.u.] | Ramp-tracking filter state 4  | State 12 in Fig. 1
$x_{13}$ | [p.u.] | Ramp-tracking filter state 5  | State 13 in Fig. 1
$x_{14}$ | [p.u.] | Ramp-tracking filter state 6  | State 14 in Fig. 1
$x_{15}$ | [p.u.] | Ramp-tracking filter state 7  | State 15 in Fig. 1
$x_{16}$ | [p.u.] | Ramp-tracking filter state 8  | State 16 in Fig. 1
$x_{17}$ | [p.u.] | Ramp-tracking filter state 9  | State 17 in Fig. 1
$x_{18}$ | [p.u.] | Ramp-tracking filter state 10 | State 18 in Fig. 1
$x_{19}$ | [p.u.] | Voltage boost lag state       | State 19 in Fig. 1
$x_{20}$ | [p.u.] | Voltage boost washout state   | State 20 in Fig. 1

#### Algebraic

Symbol          | Units  | Description                 | Note
----------------|--------|-----------------------------|---------------------------
$V_\mathrm{RT}$ | [p.u.] | Ramp-tracking filter output |
$V_\mathrm{ss}$ | [p.u.] | Limited stabilizer signal   | Published through `output`

### External Variables

#### Differential

None.

#### Algebraic

Symbol         | Units  | Description                           | Note
---------------|--------|---------------------------------------|---------------------------------------------
$V_r$          | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$          | [p.u.] | Terminal voltage, imaginary component | Bus input
$\omega$       | [p.u.] | Machine speed deviation               | Signal port `speed`
$P_\mathrm{e}$ | [p.u.] | Machine electrical power              | Signal port `pelec`; system base
$u_B$          | [-]    | Voltage boost switch position         | Signal port `boost`; zero: open; one: closed

## Model Equations

Functions: [`clamp`](../../../../CommonMath.md#clamp), [`inside`](../../../../CommonMath.md#inside), [`leadlag`](../../../../CommonMath.md#lead-lag), [`min`](../../../../CommonMath.md#minimum).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  v_1 &= \omega - s_{W1} x_1 \\
  v_2 &= v_1 - s_{W2} x_2 \\
  v_3 &= k_\mathrm{base} P_\mathrm{e} - s_{W3} x_4 \\
  v_4 &= v_3 - s_{W4} x_5 \\
  w_0 &= x_3 + K_{S3} x_6 \\
  w_k &= x_{8+k} + r_k(w_{k-1} - x_{8+k}) \quad k = 1, \dots, 10 \\
  v_5 &= K_{S1}(V_\mathrm{RT} - K_{S4} x_6) \\
  v_6 &= \text{leadlag}(v_5, x_7; T_1, T_2) \\
  v_7 &= \text{leadlag}(v_6, x_8; T_3, T_4) \\
  v_B &= s_\mathrm{sw}\,\text{min}(x_{19} - s_{d2} x_{20}, V_\mathrm{tl}) \\
  g_C &= 1 + s_C\left[\text{inside}(E_C - V_\mathrm{TO};\, -V_\mathrm{cutoff}, V_\mathrm{cutoff}) - 1\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_1 + \dfrac{1}{T_{W1}}(\omega - x_1) \\
  0 &= -\dot{x}_2 + \dfrac{1}{T_{W2}}(v_1 - x_2) \\
  0 &= -\dot{x}_3 + \dfrac{1}{T_6}(v_2 - x_3) \\
  0 &= -\dot{x}_4 + \dfrac{1}{T_{W3}}(k_\mathrm{base} P_\mathrm{e} - x_4) \\
  0 &= -\dot{x}_5 + \dfrac{1}{T_{W4}}(v_3 - x_5) \\
  0 &= -\dot{x}_6 + \dfrac{1}{T_7}(K_{S2} v_4 - x_6) \\
  0 &= -\dot{x}_7 + \dfrac{1}{T_2}(v_5 - x_7) \\
  0 &= -\dot{x}_8 + \dfrac{1}{T_4}(v_6 - x_8) \\
  0 &= -\dot{x}_9 + \dfrac{1}{T_9}(w_0 - x_9) \\
  0 &= -\dot{x}_{10} + \dfrac{1}{T_9}(w_1 - x_{10}) \\
  0 &= -\dot{x}_{11} + \dfrac{1}{T_9}(w_2 - x_{11}) \\
  0 &= -\dot{x}_{12} + \dfrac{1}{T_9}(w_3 - x_{12}) \\
  0 &= -\dot{x}_{13} + \dfrac{1}{T_9}(w_4 - x_{13}) \\
  0 &= -\dot{x}_{14} + \dfrac{1}{T_9}(w_5 - x_{14}) \\
  0 &= -\dot{x}_{15} + \dfrac{1}{T_9}(w_6 - x_{15}) \\
  0 &= -\dot{x}_{16} + \dfrac{1}{T_9}(w_7 - x_{16}) \\
  0 &= -\dot{x}_{17} + \dfrac{1}{T_9}(w_8 - x_{17}) \\
  0 &= -\dot{x}_{18} + \dfrac{1}{T_9}(w_9 - x_{18}) \\
  0 &= -\dot{x}_{19} + \dfrac{1}{T_{d1}}(s_\mathrm{sw} V_K u_B - x_{19}) \\
  0 &= -\dot{x}_{20} + \dfrac{1}{T_{d2}}(x_{19} - x_{20})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_\mathrm{RT} + w_{10} \\
  0 &= -V_\mathrm{ss} + g_C\left[\text{clamp}(v_7;\, V_\mathrm{ST}^{\min}, V_\mathrm{ST}^{\max}) + v_B\right]
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol          | Units  | JSON     | Description                   | Default
----------------|--------|----------|-------------------------------|--------
$V_\mathrm{ss}$ | [p.u.] | `output` | Limited stabilizer signal     |
$\omega$        | [p.u.] | `speed`  | Machine speed deviation       | 0.0
$P_\mathrm{e}$  | [p.u.] | `pelec`  | Machine electrical power      | 0.0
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
  x_1 &\leftarrow \omega \\
  v_1 &\leftarrow \omega - s_{W1} x_1 \\
  x_2 &\leftarrow v_1 \\
  v_2 &\leftarrow v_1 - s_{W2} x_2 \\
  x_3 &\leftarrow v_2 \\
  x_4 &\leftarrow k_\mathrm{base} P_\mathrm{e} \\
  v_3 &\leftarrow k_\mathrm{base} P_\mathrm{e} - s_{W3} x_4 \\
  x_5 &\leftarrow v_3 \\
  v_4 &\leftarrow v_3 - s_{W4} x_5 \\
  x_6 &\leftarrow K_{S2} v_4 \\
  w_0 &\leftarrow x_3 + K_{S3} x_6 \\
  x_9 &\leftarrow w_0 \\
  w_k &\leftarrow x_{8+k} + r_k(w_{k-1} - x_{8+k}) \quad k = 1, \dots, 10 \\
  x_{10} &\leftarrow w_1 \\
  x_{11} &\leftarrow w_2 \\
  x_{12} &\leftarrow w_3 \\
  x_{13} &\leftarrow w_4 \\
  x_{14} &\leftarrow w_5 \\
  x_{15} &\leftarrow w_6 \\
  x_{16} &\leftarrow w_7 \\
  x_{17} &\leftarrow w_8 \\
  x_{18} &\leftarrow w_9 \\
  V_\mathrm{RT} &\leftarrow w_{10} \\
  v_5 &\leftarrow K_{S1}(V_\mathrm{RT} - K_{S4} x_6) \\
  x_7 &\leftarrow v_5 \\
  v_6 &\leftarrow x_7 \\
  x_8 &\leftarrow v_6 \\
  x_{19} &\leftarrow s_\mathrm{sw} V_K u_B \\
  x_{20} &\leftarrow x_{19} \\
  V_\mathrm{TO} &\leftarrow E_C
\end{aligned}
```

## Monitors

Monitor | Units  | Description                 | Note
--------|--------|-----------------------------|----------------
`vss`   | [p.u.] | Limited stabilizer signal   | $V_\mathrm{ss}$
`vrt`   | [p.u.] | Ramp-tracking filter output | $V_\mathrm{RT}$
