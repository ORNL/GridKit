# BPAEA

BPAEA is the BPA type EA excitation-system model, a DC commutator exciter with
a continuously acting two-stage voltage regulator and rate feedback of the
field voltage.

## Notes

- `vs` is $V_\mathrm{STB}$ in Fig. 1.
- PowerWorld lists no parameter names for this model. The names follow the
  labels of Fig. 1.
- Fig. 1 does not define $S_E$. It is given by two points, as in the other
  exciters.

## Block Diagram

![BPAEA exciter block diagram](../../../../../docs/Figures/PhasorDynamics/BPAEA/diagram.png)

Figure 1: BPAEA exciter model. Figure courtesy of the
[PowerWorld BPAEA model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20BPA%20EA.htm).

## Model Parameters

Symbol          | Units  | JSON    | Description                       | Typical Value | Note
----------------|--------|---------|-----------------------------------|---------------|-----
$T_R$           | [s]    | `Tr`    | Voltage transducer time constant  | 0.02          |
$K_A$           | [p.u.] | `Ka`    | Voltage-regulator gain            | 40.0          |
$T_A$           | [s]    | `Ta`    | Voltage-regulator time constant   | 0.1           |
$T_\mathrm{A1}$ | [s]    | `Ta1`   | Regulator output time constant    | 0.02          |
$V_R^{\max}$    | [p.u.] | `Vrmax` | Maximum voltage-regulator output  | 1.0           |
$V_R^{\min}$    | [p.u.] | `Vrmin` | Minimum voltage-regulator output  | -1.0          |
$K_E$           | [p.u.] | `Ke`    | Exciter field resistance constant | 0.1           |
$T_E$           | [s]    | `Te`    | Exciter time constant             | 0.5           |
$E_1$           | [p.u.] | `E1`    | First saturation voltage point    | 2.8           |
$S_E(E_1)$      | [p.u.] | `SE1`   | Saturation coefficient at E1      | 0.08          |
$E_2$           | [p.u.] | `E2`    | Second saturation voltage point   | 3.7           |
$S_E(E_2)$      | [p.u.] | `SE2`   | Saturation coefficient at E2      | 0.33          |
$K_F$           | [p.u.] | `Kf`    | Rate feedback gain                | 0.05          |
$T_F$           | [s]    | `Tf`    | Rate feedback time constant       | 0.7           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_A, T_\mathrm{A1}, T_E, T_F\} \\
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
`vref` | Input  | Known | Voltage-control reference
`vs`   | Input  | Known | Stabilizer input signal
`efd`  | Output | Known | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description                        | Note
----------------|--------|------------------------------------|-------------------------------------------
$E_\mathrm{fd}$ | [p.u.] | Field voltage                      | State 1 in Fig. 1; published through `efd`
$V_C$           | [p.u.] | Filtered terminal voltage          | State 2 in Fig. 1
$V_A$           | [p.u.] | Voltage-regulator amplifier output | State 3 in Fig. 1
$V_R$           | [p.u.] | Voltage-regulator output           | State 4 in Fig. 1
$x_F$           | [p.u.] | Rate feedback state                | State 5 in Fig. 1

#### Algebraic

Symbol          | Units  | Description                    | Note
----------------|--------|--------------------------------|-----
$e_V$           | [p.u.] | Voltage error                  |
$V_\mathrm{FE}$ | [p.u.] | Exciter field-current feedback |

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

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`qramp`](../../../../CommonMath.md#quadratic-ramp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_F &= \dfrac{K_F}{T_F}(E_\mathrm{fd} - x_F)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{E}_\mathrm{fd} + \dfrac{1}{T_E}(V_R - V_\mathrm{FE}) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{V}_A + \dfrac{1}{T_A}(K_A e_V - V_A) \\
  0 &= -\dot{V}_R + \text{antiwindup}\left(V_R, \dfrac{1}{T_\mathrm{A1}}(V_A - V_R);\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_F}(E_\mathrm{fd} - x_F)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + V_\mathrm{ref} + V_S - V_C - V_F \\
  0 &= -V_\mathrm{FE} + K_E E_\mathrm{fd} + S_B\,\text{qramp}(E_\mathrm{fd} - S_A)
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol           | Units  | JSON   | Description               | Default
-----------------|--------|--------|---------------------------|--------
$E_\mathrm{fd}$  | [p.u.] | `efd`  | Field-voltage output      |
$V_S$            | [p.u.] | `vs`   | Stabilizer input signal   | 0.0
$V_\mathrm{ref}$ | [p.u.] | `vref` | Voltage-control reference | 0.0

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
  V_\mathrm{FE} &\leftarrow K_E E_\mathrm{fd} + S_B\,\text{qramp}(E_\mathrm{fd} - S_A) \\
  V_C &\leftarrow E_C \\
  x_F &\leftarrow E_\mathrm{fd} \\
  V_F &\leftarrow 0 \\
  e_V &\leftarrow V_\mathrm{ref} + V_S - V_C - V_F \\
  V_A &\leftarrow K_A e_V \\
  V_R &\leftarrow \min\left(\max\left(V_A, V_R^{\min}\right), V_R^{\max}\right)
\end{aligned}
```

A limited state starts within its limits.

## Monitors

Monitor | Units  | Description                    | Note
--------|--------|--------------------------------|----------------
`efd`   | [p.u.] | Field-voltage output           | $E_\mathrm{fd}$
`vr`    | [p.u.] | Voltage-regulator output       | $V_R$
`vfe`   | [p.u.] | Exciter field-current feedback | $V_\mathrm{FE}$
