# PSS7C

PSS7C is the IEEE 421.5-2016 dual-input stabilizer that combines the
ramp-tracking input stage of PSS2C with the canonical integrator chain of
PSS6C. An output logic needs a minimum electrical power.

## Notes

- The wiring is that of input codes `Ics1` = 1 and `Ics2` = 3, where 1 is the
  speed deviation and 3 the electrical power on machine base. Another signal
  can be wired to `speed` if it is a per-unit deviation, such as the bus
  frequency deviation.
- A washout with $T_{Wk}$ at its floor $\epsilon_T$ or below passes its input.
- The ramp-tracking filter has ten stages. The first $N$ carry the lead $T_8$,
  and stages beyond $M N$ pass their input. $N = 0$ bypasses the filter.
- A zero $K_{i3}$ or $K_{i4}$ shortens the canonical chain to two or three
  integrators.
- The typical chain equals two lead-lag blocks with 0.15 s and 0.025 s.
- The output logic is a smooth switch at one power and has no hysteresis, so
  `PSSDeactivation` must equal `PSSActivation`. Zero disables it.
- `Xcomp` and `Tcomp` belong to the compensated frequency of input code 7. That
  signal comes from its source.

## Block Diagram

![PSS7C stabilizer block diagram](../../../../../docs/Figures/PhasorDynamics/PSS7C/diagram.png)

Figure 1: PSS7C stabilizer model. Figure courtesy of the
[PowerWorld PSS7C model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Stabilizer%20PSS7C.htm).

## Model Parameters

Symbol                        | Units     | JSON              | Description                                       | Typical Value | Note
------------------------------|-----------|-------------------|---------------------------------------------------|---------------|-----
$S^\mathrm{mach}$             | [MVA]     | `mva`             | Machine power base                                | 100.0         |
$M$                           | [integer] | `M`               | Ramp-tracking filter denominator exponent         | 5             |
$N$                           | [integer] | `N`               | Ramp-tracking filter exponent                     | 1             |
$K_{S1}$                      | [p.u.]    | `Ks1`             | Stabilizer gain                                   | 20.0          |
$K_{S2}$                      | [p.u.]    | `Ks2`             | Power transducer gain                             | 1.0           |
$K_{S3}$                      | [p.u.]    | `Ks3`             | Power gain into the ramp-tracking filter          | 1.0           |
$T_6$                         | [s]       | `T6`              | Speed transducer time constant                    | 0.0           |
$T_7$                         | [s]       | `T7`              | Power transducer time constant                    | 10.0          |
$T_{W1}$                      | [s]       | `Tw1`             | First washout time constant of the speed input    | 10.0          |
$T_{W2}$                      | [s]       | `Tw2`             | Second washout time constant of the speed input   | 10.0          |
$T_{W3}$                      | [s]       | `Tw3`             | First washout time constant of the power input    | 10.0          |
$T_{W4}$                      | [s]       | `Tw4`             | Second washout time constant of the power input   | 0.0           |
$T_8$                         | [s]       | `T8`              | Ramp-tracking filter lead time constant           | 0.5           |
$T_9$                         | [s]       | `T9`              | Ramp-tracking filter lag time constant            | 0.1           |
$K_0$                         | [p.u.]    | `K0`              | Gain of the chain input                           | 36.0          |
$K_1$                         | [p.u.]    | `K1`              | Gain of the first integrator                      | 6.0           |
$K_2$                         | [p.u.]    | `K2`              | Gain of the second integrator                     | 1.0           |
$K_3$                         | [p.u.]    | `K3`              | Gain of the third integrator                      | 0.0           |
$K_4$                         | [p.u.]    | `K4`              | Gain of the fourth integrator                     | 0.0           |
$K_{i3}$                      | [p.u.]    | `Ki3`             | Third integrator input gain                       | 0.0           |
$K_{i4}$                      | [p.u.]    | `Ki4`             | Fourth integrator input gain                      | 0.0           |
$T_{i1}$                      | [s]       | `Ti1`             | First integrator time constant                    | 0.0125        |
$T_{i2}$                      | [s]       | `Ti2`             | Second integrator time constant                   | 0.05          |
$T_{i3}$                      | [s]       | `Ti3`             | Third integrator time constant                    | 1.0           |
$T_{i4}$                      | [s]       | `Ti4`             | Fourth integrator time constant                   | 1.0           |
$V_\mathrm{SI1}^{\max}$       | [p.u.]    | `Vsi1max`         | Maximum speed input                               | 2.0           |
$V_\mathrm{SI1}^{\min}$       | [p.u.]    | `Vsi1min`         | Minimum speed input                               | -2.0          |
$V_\mathrm{SI2}^{\max}$       | [p.u.]    | `Vsi2max`         | Maximum power input                               | 2.0           |
$V_\mathrm{SI2}^{\min}$       | [p.u.]    | `Vsi2min`         | Minimum power input                               | -2.0          |
$V_\mathrm{ST}^{\max}$        | [p.u.]    | `VSTmax`          | Maximum stabilizer output                         | 0.1           |
$V_\mathrm{ST}^{\min}$        | [p.u.]    | `VSTmin`          | Minimum stabilizer output                         | -0.1          |
$P_\mathrm{PSS}^\mathrm{on}$  | [MW]      | `PSSActivation`   | Electrical power above which the output is active | 0.0           |
$P_\mathrm{PSS}^\mathrm{off}$ | [MW]      | `PSSDeactivation` | Electrical power below which the output is zero   | 0.0           |
$T_\mathrm{pg}$               | [s]       | `Tpgfilt`         | Output logic power filter time constant           | 0.05          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_6, T_7, T_{W1}, T_{W2}, T_{W3}, T_{W4}, T_9, T_\mathrm{pg}\} \\
  S^\mathrm{mach} &> 0 \\
  T_8, K_{i3}, K_{i4}, P_\mathrm{PSS}^\mathrm{on}, P_\mathrm{PSS}^\mathrm{off} &\ge 0 \\
  N = 0 \quad &\text{or} \quad M, N \ge 1, \; M N \le 10 \\
  T_{i1}, T_{i2}, T_{i3}, T_{i4} &> 0 \\
  V_\mathrm{SI1}^{\min} &< V_\mathrm{SI1}^{\max} \\
  V_\mathrm{SI2}^{\min} &< V_\mathrm{SI2}^{\max} \\
  V_\mathrm{ST}^{\min} &\le 0 \le V_\mathrm{ST}^{\max} \\
  P_\mathrm{PSS}^\mathrm{off} &= P_\mathrm{PSS}^\mathrm{on}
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
  s_P &= \begin{cases} 1 & P_\mathrm{PSS}^\mathrm{on} > 0 \\
  0 & P_\mathrm{PSS}^\mathrm{on} = 0 \end{cases} \\
  P^\mathrm{on} &= \dfrac{P_\mathrm{PSS}^\mathrm{on}}{S^\mathrm{mach}}
\end{aligned}
```

## Model Ports

Name     | Port   | Init  | Description
---------|--------|-------|-----------------------------------
`speed`  | Input  | Known | Machine speed deviation; required
`pelec`  | Input  | Known | Machine electrical power; required
`output` | Output | Known | Limited stabilizer signal

## Model Variables

### Internal Variables

#### Differential

Symbol   | Units    | Description                              | Note
---------|----------|------------------------------------------|-----------------------------------
$x_1$    | [p.u.]   | First speed washout state                | State 1 in Fig. 1
$x_2$    | [p.u.]   | Speed transducer state                   | State 2 in Fig. 1
$x_3$    | [p.u.]   | Power transducer state                   | State 3 in Fig. 1
$x_4$    | [p.u.]   | Second speed washout state               | State 4 in Fig. 1
$x_5$    | [p.u.]   | First power washout state                | State 5 in Fig. 1; component base
$x_6$    | [p.u. s] | First integrator of the canonical chain  | State 6 in Fig. 1 times $T_{i1}$
$x_7$    | [p.u. s] | Second integrator of the canonical chain | State 7 in Fig. 1 times $T_{i2}$
$x_8$    | [p.u. s] | Third integrator of the canonical chain  | State 8 in Fig. 1 times $T_{i3}$
$x_9$    | [p.u. s] | Fourth integrator of the canonical chain | State 9 in Fig. 1 times $T_{i4}$
$x_{10}$ | [p.u.]   | Second power washout state               | State 10 in Fig. 1; component base
$x_{11}$ | [p.u.]   | Ramp-tracking filter state 1             | State 11 in Fig. 1
$x_{12}$ | [p.u.]   | Ramp-tracking filter state 2             | State 12 in Fig. 1
$x_{13}$ | [p.u.]   | Ramp-tracking filter state 3             | State 13 in Fig. 1
$x_{14}$ | [p.u.]   | Ramp-tracking filter state 4             | State 14 in Fig. 1
$x_{15}$ | [p.u.]   | Ramp-tracking filter state 5             | State 15 in Fig. 1
$x_{16}$ | [p.u.]   | Ramp-tracking filter state 6             | State 16 in Fig. 1
$x_{17}$ | [p.u.]   | Ramp-tracking filter state 7             | State 17 in Fig. 1
$x_{18}$ | [p.u.]   | Ramp-tracking filter state 8             | State 18 in Fig. 1
$x_{19}$ | [p.u.]   | Ramp-tracking filter state 9             | State 19 in Fig. 1
$x_{20}$ | [p.u.]   | Ramp-tracking filter state 10            | State 20 in Fig. 1
$x_{21}$ | [p.u.]   | Filtered electrical power                | State 21 in Fig. 1; component base

#### Algebraic

Symbol          | Units  | Description                 | Note
----------------|--------|-----------------------------|---------------------------
$V_\mathrm{RT}$ | [p.u.] | Ramp-tracking filter output |
$V_\mathrm{ss}$ | [p.u.] | Limited stabilizer signal   | Published through `output`

### External Variables

#### Differential

None.

#### Algebraic

Symbol         | Units  | Description              | Note
---------------|--------|--------------------------|---------------------------------
$\omega$       | [p.u.] | Machine speed deviation  | Signal port `speed`
$P_\mathrm{e}$ | [p.u.] | Machine electrical power | Signal port `pelec`; system base

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`clamp`](../../../../CommonMath.md#clamp).

```math
\begin{aligned}
  c_1 &= \text{clamp}(\omega;\, V_\mathrm{SI1}^{\min}, V_\mathrm{SI1}^{\max}) \\
  c_2 &= \text{clamp}(k_\mathrm{base} P_\mathrm{e};\, V_\mathrm{SI2}^{\min}, V_\mathrm{SI2}^{\max}) \\
  v_1 &= c_1 - s_{W1} x_1 \\
  v_2 &= v_1 - s_{W2} x_4 \\
  v_3 &= c_2 - s_{W3} x_5 \\
  v_4 &= v_3 - s_{W4} x_{10} \\
  w_0 &= x_2 + K_{S3} x_3 \\
  w_k &= x_{10+k} + r_k(w_{k-1} - x_{10+k}) \quad k = 1, \dots, 10 \\
  v_5 &= K_{S1}(V_\mathrm{RT} - x_3) \\
  v_6 &= v_5 - \dfrac{1}{T_{i1}} x_6 - \dfrac{1}{T_{i2}} x_7 - \dfrac{1}{T_{i3}} x_8 - \dfrac{1}{T_{i4}} x_9 \\
  v_7 &= K_0 v_6 + \dfrac{K_1}{T_{i1}} x_6 + \dfrac{K_2}{T_{i2}} x_7 + \dfrac{K_3}{T_{i3}} x_8 + \dfrac{K_4}{T_{i4}} x_9 \\
  g_P &= 1 + s_P\left[\text{above}(x_{21};\, P^\mathrm{on}) - 1\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_1 + \dfrac{1}{T_{W1}}(c_1 - x_1) \\
  0 &= -\dot{x}_2 + \dfrac{1}{T_6}(v_2 - x_2) \\
  0 &= -\dot{x}_3 + \dfrac{1}{T_7}(K_{S2} v_4 - x_3) \\
  0 &= -\dot{x}_4 + \dfrac{1}{T_{W2}}(v_1 - x_4) \\
  0 &= -\dot{x}_5 + \dfrac{1}{T_{W3}}(c_2 - x_5) \\
  0 &= -\dot{x}_6 + v_6 \\
  0 &= -\dot{x}_7 + \dfrac{1}{T_{i1}} x_6 \\
  0 &= -\dot{x}_8 + \dfrac{K_{i3}}{T_{i2}} x_7 \\
  0 &= -\dot{x}_9 + \dfrac{K_{i4}}{T_{i3}} x_8 \\
  0 &= -\dot{x}_{10} + \dfrac{1}{T_{W4}}(v_3 - x_{10}) \\
  0 &= -\dot{x}_{11} + \dfrac{1}{T_9}(w_0 - x_{11}) \\
  0 &= -\dot{x}_{12} + \dfrac{1}{T_9}(w_1 - x_{12}) \\
  0 &= -\dot{x}_{13} + \dfrac{1}{T_9}(w_2 - x_{13}) \\
  0 &= -\dot{x}_{14} + \dfrac{1}{T_9}(w_3 - x_{14}) \\
  0 &= -\dot{x}_{15} + \dfrac{1}{T_9}(w_4 - x_{15}) \\
  0 &= -\dot{x}_{16} + \dfrac{1}{T_9}(w_5 - x_{16}) \\
  0 &= -\dot{x}_{17} + \dfrac{1}{T_9}(w_6 - x_{17}) \\
  0 &= -\dot{x}_{18} + \dfrac{1}{T_9}(w_7 - x_{18}) \\
  0 &= -\dot{x}_{19} + \dfrac{1}{T_9}(w_8 - x_{19}) \\
  0 &= -\dot{x}_{20} + \dfrac{1}{T_9}(w_9 - x_{20}) \\
  0 &= -\dot{x}_{21} + \dfrac{1}{T_\mathrm{pg}}(k_\mathrm{base} P_\mathrm{e} - x_{21})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_\mathrm{RT} + w_{10} \\
  0 &= -V_\mathrm{ss} + g_P\,\text{clamp}(v_7;\, V_\mathrm{ST}^{\min}, V_\mathrm{ST}^{\max})
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol          | Units  | JSON     | Description               | Default
----------------|--------|----------|---------------------------|--------
$V_\mathrm{ss}$ | [p.u.] | `output` | Limited stabilizer signal |
$\omega$        | [p.u.] | `speed`  | Machine speed deviation   | 0.0
$P_\mathrm{e}$  | [p.u.] | `pelec`  | Machine electrical power  | 0.0

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  c_1 &\leftarrow \text{clamp}(\omega;\, V_\mathrm{SI1}^{\min}, V_\mathrm{SI1}^{\max}) \\
  x_1 &\leftarrow c_1 \\
  v_1 &\leftarrow c_1 - s_{W1} x_1 \\
  x_4 &\leftarrow v_1 \\
  v_2 &\leftarrow v_1 - s_{W2} x_4 \\
  x_2 &\leftarrow v_2 \\
  c_2 &\leftarrow \text{clamp}(k_\mathrm{base} P_\mathrm{e};\, V_\mathrm{SI2}^{\min}, V_\mathrm{SI2}^{\max}) \\
  x_5 &\leftarrow c_2 \\
  v_3 &\leftarrow c_2 - s_{W3} x_5 \\
  x_{10} &\leftarrow v_3 \\
  v_4 &\leftarrow v_3 - s_{W4} x_{10} \\
  x_3 &\leftarrow K_{S2} v_4 \\
  w_0 &\leftarrow x_2 + K_{S3} x_3 \\
  x_{11} &\leftarrow w_0 \\
  w_k &\leftarrow x_{10+k} + r_k(w_{k-1} - x_{10+k}) \quad k = 1, \dots, 10 \\
  x_{12} &\leftarrow w_1 \\
  x_{13} &\leftarrow w_2 \\
  x_{14} &\leftarrow w_3 \\
  x_{15} &\leftarrow w_4 \\
  x_{16} &\leftarrow w_5 \\
  x_{17} &\leftarrow w_6 \\
  x_{18} &\leftarrow w_7 \\
  x_{19} &\leftarrow w_8 \\
  x_{20} &\leftarrow w_9 \\
  V_\mathrm{RT} &\leftarrow w_{10} \\
  x_{21} &\leftarrow k_\mathrm{base} P_\mathrm{e} \\
  x_6 &\leftarrow 0 \\
  v_5 &\leftarrow K_{S1}(V_\mathrm{RT} - x_3) \\
  x_7 &\leftarrow \begin{cases} T_{i2} v_5 & K_{i3} = 0 \\ 0 & K_{i3} > 0 \end{cases} \\
  x_8 &\leftarrow \begin{cases} T_{i3} v_5 & K_{i3} > 0, \; K_{i4} = 0 \\ 0 & \text{otherwise} \end{cases} \\
  x_9 &\leftarrow \begin{cases} T_{i4} v_5 & K_{i3} > 0, \; K_{i4} > 0 \\ 0 & \text{otherwise} \end{cases}
\end{aligned}
```

## Monitors

Monitor | Units  | Description                 | Note
--------|--------|-----------------------------|----------------
`vss`   | [p.u.] | Limited stabilizer signal   | $V_\mathrm{ss}$
`vrt`   | [p.u.] | Ramp-tracking filter output | $V_\mathrm{RT}$
