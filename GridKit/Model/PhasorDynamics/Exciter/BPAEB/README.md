# BPAEB

BPAEB is the BPA type EB excitation-system model of Westinghouse brushless
exciters built before 1967. The rate feedback is taken from the
voltage-regulator output through a lag, and the field voltage is limited.

## Notes

- `vs` is $V_\mathrm{STB}$ in Fig. 1.
- PowerWorld lists no parameter names for this model. The names follow the
  labels of Fig. 1.
- Fig. 1 does not define $S_E$. It is given by two points, as in the other
  exciters.

## Block Diagram

![BPAEB exciter block diagram](../../../../../docs/Figures/PhasorDynamics/BPAEB/diagram.png)

Figure 1: BPAEB exciter model. Figure courtesy of the
[PowerWorld BPAEB model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20BPA%20EB.htm).

## Model Parameters

Symbol                 | Units  | JSON     | Description                       | Typical Value | Note
-----------------------|--------|----------|-----------------------------------|---------------|-----
$T_R$                  | [s]    | `Tr`     | Voltage transducer time constant  | 0.02          |
$K_A$                  | [p.u.] | `Ka`     | Voltage-regulator gain            | 100.0         |
$T_A$                  | [s]    | `Ta`     | Voltage-regulator time constant   | 0.02          |
$T_\mathrm{A1}$        | [s]    | `Ta1`    | Regulator output time constant    | 0.01          |
$V_R^{\max}$           | [p.u.] | `Vrmax`  | Maximum voltage-regulator output  | 7.3           |
$V_R^{\min}$           | [p.u.] | `Vrmin`  | Minimum voltage-regulator output  | -7.3          |
$K_E$                  | [p.u.] | `Ke`     | Exciter field resistance constant | 1.0           |
$T_E$                  | [s]    | `Te`     | Exciter time constant             | 0.8           |
$E_1$                  | [p.u.] | `E1`     | First saturation voltage point    | 4.18          |
$S_E(E_1)$             | [p.u.] | `SE1`    | Saturation coefficient at E1      | 0.1           |
$E_2$                  | [p.u.] | `E2`     | Second saturation voltage point   | 3.14          |
$S_E(E_2)$             | [p.u.] | `SE2`    | Saturation coefficient at E2      | 0.03          |
$E_\mathrm{fd}^{\max}$ | [p.u.] | `Efdmax` | Maximum field voltage             | 5.0           |
$K_F$                  | [p.u.] | `Kf`     | Rate feedback gain                | 0.03          |
$T_F$                  | [s]    | `Tf`     | Rate feedback time constant       | 1.0           |
$T_\mathrm{F1}$        | [s]    | `Tf1`    | Rate feedback input time constant | 0.1           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_A, T_\mathrm{A1}, T_E, T_F, T_\mathrm{F1}\} \\
  K_A &> 0 \\
  V_R^{\min} &< V_R^{\max} \\
  E_\mathrm{fd}^{\max} &> 0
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

Name   | Port   | Init    | Description
-------|--------|---------|-------------------------------
`bus`  | Bus    | Known   | Terminal bus voltage
`vref` | Input  | Unknown | Voltage-control reference
`vs`   | Input  | Known   | Stabilizer input signal
`efd`  | Output | Known   | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol           | Units  | Description                        | Note
-----------------|--------|------------------------------------|------------------
$E_\mathrm{fd}'$ | [p.u.] | Exciter field voltage              | State 1 in Fig. 1
$V_C$            | [p.u.] | Filtered terminal voltage          | State 2 in Fig. 1
$V_A$            | [p.u.] | Voltage-regulator amplifier output | State 3 in Fig. 1
$V_R$            | [p.u.] | Voltage-regulator output           | State 4 in Fig. 1
$x_F$            | [p.u.] | Rate feedback state                | State 5 in Fig. 1
$x_\mathrm{F1}$  | [p.u.] | Rate feedback input state          | State 6 in Fig. 1

#### Algebraic

Symbol          | Units  | Description                    | Note
----------------|--------|--------------------------------|------------------------
$e_V$           | [p.u.] | Voltage error                  |
$V_\mathrm{FE}$ | [p.u.] | Exciter field-current feedback |
$E_\mathrm{fd}$ | [p.u.] | Field voltage                  | Published through `efd`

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

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`qramp`](../../../../CommonMath.md#quadratic-ramp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_F &= \dfrac{K_F}{T_F}(x_\mathrm{F1} - x_F)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{E}_\mathrm{fd}' + \dfrac{1}{T_E}(V_R - V_\mathrm{FE}) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{V}_A + \dfrac{1}{T_A}(K_A e_V - V_A) \\
  0 &= -\dot{V}_R + \text{antiwindup}\left(V_R, \dfrac{1}{T_\mathrm{A1}}(V_A - V_R);\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_F}(x_\mathrm{F1} - x_F) \\
  0 &= -\dot{x}_\mathrm{F1} + \dfrac{1}{T_\mathrm{F1}}(V_R - x_\mathrm{F1})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + V_\mathrm{ref} + V_S - V_C - V_F \\
  0 &= -V_\mathrm{FE} + K_E E_\mathrm{fd}' + S_B\,\text{qramp}(E_\mathrm{fd}' - S_A) \\
  0 &= -E_\mathrm{fd} + \text{clamp}(E_\mathrm{fd}';\, 0, E_\mathrm{fd}^{\max})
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
  V_S &\leftarrow \text{stabilizer input signal or 0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  E_\mathrm{fd}' &\leftarrow \text{clamp}^{-1}(E_\mathrm{fd};\, 0, E_\mathrm{fd}^{\max}) \\
  V_\mathrm{FE} &\leftarrow K_E E_\mathrm{fd}' + S_B\,\text{qramp}(E_\mathrm{fd}' - S_A) \\
  V_R &\leftarrow V_\mathrm{FE} \\
  V_A &\leftarrow V_R \\
  e_V &\leftarrow \dfrac{V_A}{K_A} \\
  x_\mathrm{F1} &\leftarrow V_R \\
  x_F &\leftarrow V_R \\
  V_C &\leftarrow E_C
\end{aligned}
```

Initialization rejects $V_R$ or $E_\mathrm{fd}$ outside its limits.

### Output Initialization

```math
\begin{aligned}
  V_\mathrm{ref} &\leftarrow e_V + V_C - V_S
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor | Units  | Description                    | Note
--------|--------|--------------------------------|----------------
`efd`   | [p.u.] | Field-voltage output           | $E_\mathrm{fd}$
`vr`    | [p.u.] | Voltage-regulator output       | $V_R$
`vfe`   | [p.u.] | Exciter field-current feedback | $V_\mathrm{FE}$
