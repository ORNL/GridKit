# IEET1B

IEET1B is a modified IEEE type 1 excitation-system model. The voltage error,
compounded by the terminal-current magnitude, is limited, and a bias supplies
the steady-state regulator input.

## Notes

- $V_\mathrm{ref}$ is the compounded terminal voltage at rest and the bias is
  the regulator input at rest.
- `Switch` follows Fig. 1; the PowerWorld parameter list has the two values
  interchanged.

## Block Diagram

![IEET1B exciter block diagram](../../../../../docs/Figures/PhasorDynamics/IEET1B/diagram.png)

Figure 1: IEET1B exciter model. Figure courtesy of the
[PowerWorld IEET1B model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20IEET1B.htm).

## Model Parameters

Symbol            | Units     | JSON     | Description                                             | Typical Value | Note
------------------|-----------|----------|---------------------------------------------------------|---------------|---------------------------------------------------
$S^\mathrm{rate}$ | [MVA]     | `mva`    | Machine power base                                      | 100.0         | Machine rating
$T_R$             | [s]       | `Tr`     | Voltage transducer time constant                        | 0.0           |
$V_S^{\max}$      | [p.u.]    | `Vsmax`  | Maximum voltage error                                   | 0.2           |
$V_S^{\min}$      | [p.u.]    | `Vsmin`  | Minimum voltage error                                   | -0.2          |
$K_A$             | [p.u.]    | `Ka`     | Voltage-regulator gain                                  | 50.0          |
$T_\mathrm{A1}$   | [s]       | `Ta1`    | First voltage-regulator time constant                   | 0.05          |
$V_R^{\max}$      | [p.u.]    | `Vrmax`  | Maximum voltage-regulator output                        | 1.0           |
$V_R^{\min}$      | [p.u.]    | `Vrmin`  | Minimum voltage-regulator output                        | -1.0          |
$T_\mathrm{A2}$   | [s]       | `Ta2`    | Second voltage-regulator time constant                  | 0.02          |
$K_\mathrm{F1}$   | [p.u.]    | `KF1`    | Rate feedback gain                                      | 0.05          |
$T_\mathrm{F1}$   | [s]       | `Tf1`    | Rate feedback time constant                             | 0.7           |
$K_E$             | [p.u.]    | `Ke`     | Exciter field resistance line slope margin              | 0.1           | 0: set at initialization for $V_R = V_R^{\max}/10$
$T_E$             | [s]       | `Te`     | Exciter time constant                                   | 0.5           |
$E_1$             | [p.u.]    | `E1`     | First saturation voltage point                          | 2.8           |
$S_E(E_1)$        | [p.u.]    | `SE1`    | Saturation coefficient at E1                            | 0.08          |
$E_2$             | [p.u.]    | `E2`     | Second saturation voltage point                         | 3.7           |
$S_E(E_2)$        | [p.u.]    | `SE2`    | Saturation coefficient at E2                            | 0.33          |
$I_\mathrm{sw}$   | [integer] | `Switch` | Rate feedback source                                    | 1             | 0: regulator output, 1: field voltage
$X_E$             | [p.u.]    | `Xe`     | Compounding reactance of the terminal-current magnitude | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_\mathrm{A1}, T_\mathrm{A2}, T_\mathrm{F1}, T_E\} \\
  S^\mathrm{rate} &> 0 \\
  X_E &\ge 0 \\
  K_A &> 0 \\
  V_R^{\min} &< V_R^{\max} \\
  V_S^{\min} &< 0 < V_S^{\max} \\
  I_\mathrm{sw} &\in \{0, 1\}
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
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{rate}} \\
  s_\mathrm{sw} &= \begin{cases} 1 & I_\mathrm{sw} = 1 \\
  0 & \text{otherwise} \end{cases} \\
  C &= \sqrt{\dfrac{E_2 S_E(E_2)}{E_1 S_E(E_1)}} \\
  S_A &= \dfrac{C E_1 - E_2}{C - 1} \\
  S_B &= \dfrac{E_1 S_E(E_1)}{(E_1 - S_A)^2}
\end{aligned}
```

A zero saturation value at one point places $S_A$ at that point.

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|----------------------------------------------
`bus`  | Bus    | Known | Terminal bus voltage
`ir`   | Input  | Known | Machine terminal current, real component
`ii`   | Input  | Known | Machine terminal current, imaginary component
`vref` | Input  | Known | Voltage-control reference
`bias` | Input  | Known | Steady-state regulator input
`vs`   | Input  | Known | Stabilizer input signal
`efd`  | Output | Known | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol           | Units  | Description                          | Note
-----------------|--------|--------------------------------------|------------------------
$E_\mathrm{fd}$  | [p.u.] | Field voltage                        | Published through `efd`
$V_T$            | [p.u.] | Filtered compounded terminal voltage |
$V_R$            | [p.u.] | Voltage-regulator output             |
$V_\mathrm{reg}$ | [p.u.] | Lagged voltage-regulator output      |
$x_F$            | [p.u.] | Rate feedback state                  |

#### Algebraic

Symbol          | Units  | Description                    | Note
----------------|--------|--------------------------------|-----
$e_V$           | [p.u.] | Limited voltage error          |
$V_\mathrm{FE}$ | [p.u.] | Exciter field-current feedback |

### External Variables

#### Differential

None.

#### Algebraic

Symbol            | Units  | Description                                   | Note
------------------|--------|-----------------------------------------------|------------------------------
$V_r$             | [p.u.] | Terminal voltage, real component              | Bus input
$V_i$             | [p.u.] | Terminal voltage, imaginary component         | Bus input
$I_r$             | [p.u.] | Machine terminal current, real component      | Signal port `ir`; system base
$I_i$             | [p.u.] | Machine terminal current, imaginary component | Signal port `ii`; system base
$V_\mathrm{ref}$  | [p.u.] | Voltage-control reference                     | Signal port `vref`
$V_\mathrm{bias}$ | [p.u.] | Steady-state regulator input                  | Signal port `bias`
$V_S$             | [p.u.] | Stabilizer input signal                       | Signal port `vs`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`qramp`](../../../../CommonMath.md#quadratic-ramp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  I_T &= k_\mathrm{base}\sqrt{I_r^2 + I_i^2} \\
  u_F &= V_\mathrm{reg} + s_\mathrm{sw}(E_\mathrm{fd} - V_\mathrm{reg}) \\
  V_F &= \dfrac{K_\mathrm{F1}}{T_\mathrm{F1}}(u_F - x_F)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{E}_\mathrm{fd} + \dfrac{1}{T_E}(V_\mathrm{reg} - V_\mathrm{FE}) \\
  0 &= -\dot{V}_T + \dfrac{1}{T_R}(E_C + X_E I_T - V_T) \\
  0 &= -\dot{V}_R + \text{antiwindup}\left(V_R, \dfrac{1}{T_\mathrm{A1}}\left[K_A(e_V + V_\mathrm{bias} + V_S - V_F) - V_R\right];\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -\dot{V}_\mathrm{reg} + \dfrac{1}{T_\mathrm{A2}}(V_R - V_\mathrm{reg}) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_\mathrm{F1}}(u_F - x_F)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + \text{clamp}(V_\mathrm{ref} - V_T;\, V_S^{\min}, V_S^{\max}) \\
  0 &= -V_\mathrm{FE} + K_E^\mathrm{eff} E_\mathrm{fd} + S_B\,\text{qramp}(E_\mathrm{fd} - S_A)
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol            | Units  | JSON   | Description                                   | Default
------------------|--------|--------|-----------------------------------------------|--------
$E_\mathrm{fd}$   | [p.u.] | `efd`  | Field-voltage output                          |
$I_r$             | [p.u.] | `ir`   | Machine terminal current, real component      | 0.0
$I_i$             | [p.u.] | `ii`   | Machine terminal current, imaginary component | 0.0
$V_S$             | [p.u.] | `vs`   | Stabilizer input signal                       | 0.0
$V_\mathrm{ref}$  | [p.u.] | `vref` | Voltage-control reference                     | 0.0
$V_\mathrm{bias}$ | [p.u.] | `bias` | Steady-state regulator input                  | 0.0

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
  I_T &\leftarrow k_\mathrm{base}\sqrt{I_r^2 + I_i^2} \\
  V_T &\leftarrow E_C + X_E I_T \\
  e_V &\leftarrow \text{clamp}(V_\mathrm{ref} - V_T;\, V_S^{\min}, V_S^{\max}) \\
  s_E &\leftarrow S_B\,\text{qramp}(E_\mathrm{fd} - S_A) \\
  K_E^\mathrm{eff} &\leftarrow \begin{cases} K_E & K_E \ne 0 \\ \dfrac{1}{E_\mathrm{fd}}\left(\dfrac{V_R^{\max}}{10} - s_E\right) & K_E = 0 \end{cases} \\
  V_\mathrm{FE} &\leftarrow K_E^\mathrm{eff} E_\mathrm{fd} + S_B\,\text{qramp}(E_\mathrm{fd} - S_A) \\
  V_R &\leftarrow V_\mathrm{FE} \\
  V_\mathrm{reg} &\leftarrow V_R \\
  u_F &\leftarrow V_\mathrm{reg} + s_\mathrm{sw}(E_\mathrm{fd} - V_\mathrm{reg}) \\
  x_F &\leftarrow u_F
\end{aligned}
```

## Monitors

Monitor | Units  | Description              | Note
--------|--------|--------------------------|----------------
`efd`   | [p.u.] | Field-voltage output     | $E_\mathrm{fd}$
`vr`    | [p.u.] | Voltage-regulator output | $V_R$
`ev`    | [p.u.] | Limited voltage error    | $e_V$
