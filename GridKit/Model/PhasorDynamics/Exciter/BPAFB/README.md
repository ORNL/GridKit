# BPAFB

BPAFB is the BPA type FB excitation-system model, the WSCC type B (DC2) model
of a DC commutator exciter with load compensation, a lead-lag, a voltage
regulator supplied from the generator terminals, and rate feedback of the field
voltage.

## Notes

- $V_\mathrm{comp}$ is $V_C$ in Fig. 1, and $V_C$ is its filtered value.
- PowerWorld lists no parameter names for this model. The names follow the
  labels of Fig. 1.
- Fig. 1 does not define $S_E$. It is given by two points, as in the other
  exciters.

## Block Diagram

![BPAFB exciter block diagram](../../../../../docs/Figures/PhasorDynamics/BPAFB/diagram.png)

Figure 1: BPAFB exciter model. Figure courtesy of the
[PowerWorld BPAFB model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20BPA%20FB.htm).

## Model Parameters

Symbol            | Units  | JSON    | Description                                                | Typical Value | Note
------------------|--------|---------|------------------------------------------------------------|---------------|---------------
$S^\mathrm{rate}$ | [MVA]  | `mva`   | Machine power base                                         | 100.0         | Machine rating
$R_C$             | [p.u.] | `Rc`    | Load compensation resistance                               | 0.0           |
$X_C$             | [p.u.] | `Xc`    | Load compensation reactance                                | 0.0           |
$T_R$             | [s]    | `Tr`    | Voltage transducer time constant                           | 0.0           |
$T_B$             | [s]    | `Tb`    | Lead-lag denominator time constant                         | 0.0           |
$T_C$             | [s]    | `Tc`    | Lead-lag numerator time constant                           | 0.0           |
$K_A$             | [p.u.] | `Ka`    | Voltage-regulator gain                                     | 300.0         |
$T_A$             | [s]    | `Ta`    | Voltage-regulator time constant                            | 0.01          |
$V_R^{\max}$      | [p.u.] | `Vrmax` | Maximum voltage-regulator output at rated terminal voltage | 4.95          |
$V_R^{\min}$      | [p.u.] | `Vrmin` | Minimum voltage-regulator output at rated terminal voltage | -4.9          |
$K_E$             | [p.u.] | `Ke`    | Exciter field resistance constant                          | 1.0           |
$T_E$             | [s]    | `Te`    | Exciter time constant                                      | 1.33          |
$E_1$             | [p.u.] | `E1`    | First saturation voltage point                             | 3.05          |
$S_E(E_1)$        | [p.u.] | `SE1`   | Saturation coefficient at E1                               | 0.279         |
$E_2$             | [p.u.] | `E2`    | Second saturation voltage point                            | 2.29          |
$S_E(E_2)$        | [p.u.] | `SE2`   | Saturation coefficient at E2                               | 0.117         |
$K_F$             | [p.u.] | `Kf`    | Rate feedback gain                                         | 0.1           |
$T_F$             | [s]    | `Tf`    | Rate feedback time constant                                | 0.675         |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_B, T_A, T_E, T_F\} \\
  S^\mathrm{rate} &> 0 \\
  T_C &\ge 0 \\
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
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{rate}} \\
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
`vs`   | Input  | Known | Stabilizer input signal
`efd`  | Output | Known | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description                  | Note
----------------|--------|------------------------------|-------------------------------------------
$E_\mathrm{fd}$ | [p.u.] | Field voltage                | State 1 in Fig. 1; published through `efd`
$V_C$           | [p.u.] | Filtered compensated voltage | State 2 in Fig. 1
$x_\mathrm{LL}$ | [p.u.] | Lead-lag state               | State 3 in Fig. 1
$x_A$           | [p.u.] | Voltage-regulator state      | State 4 in Fig. 1
$x_F$           | [p.u.] | Rate feedback state          | State 5 in Fig. 1

#### Algebraic

Symbol          | Units  | Description                    | Note
----------------|--------|--------------------------------|-----
$e_V$           | [p.u.] | Voltage error                  |
$V_R$           | [p.u.] | Voltage-regulator output       |
$V_\mathrm{FE}$ | [p.u.] | Exciter field-current feedback |

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                                   | Note
-----------------|--------|-----------------------------------------------|------------------------------
$V_r$            | [p.u.] | Terminal voltage, real component              | Bus input
$V_i$            | [p.u.] | Terminal voltage, imaginary component         | Bus input
$I_r$            | [p.u.] | Machine terminal current, real component      | Signal port `ir`; system base
$I_i$            | [p.u.] | Machine terminal current, imaginary component | Signal port `ii`; system base
$V_\mathrm{ref}$ | [p.u.] | Voltage-control reference                     | Signal port `vref`
$V_S$            | [p.u.] | Stabilizer input signal                       | Signal port `vs`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag), [`qramp`](../../../../CommonMath.md#quadratic-ramp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_{\mathrm{comp},r} &= V_r + k_\mathrm{base}(R_C I_r - X_C I_i) \\
  V_{\mathrm{comp},i} &= V_i + k_\mathrm{base}(R_C I_i + X_C I_r) \\
  V_\mathrm{comp} &= \sqrt{V_{\mathrm{comp},r}^2 + V_{\mathrm{comp},i}^2} \\
  V_F &= \dfrac{K_F}{T_F}(E_\mathrm{fd} - x_F)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{E}_\mathrm{fd} + \dfrac{1}{T_E}(V_R - V_\mathrm{FE}) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(V_\mathrm{comp} - V_C) \\
  0 &= -\dot{x}_\mathrm{LL} + \dfrac{1}{T_B}(e_V - x_\mathrm{LL}) \\
  0 &= -\dot{x}_A + \text{antiwindup}\left(x_A, \dfrac{1}{T_A}\left[K_A\,\text{leadlag}(e_V, x_\mathrm{LL}; T_C, T_B) - x_A\right];\, E_C V_R^{\min}, E_C V_R^{\max}\right) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_F}(E_\mathrm{fd} - x_F)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + V_\mathrm{ref} + V_S - V_C - V_F \\
  0 &= -V_R + \text{clamp}(x_A;\, E_C V_R^{\min}, E_C V_R^{\max}) \\
  0 &= -V_\mathrm{FE} + K_E E_\mathrm{fd} + S_B\,\text{qramp}(E_\mathrm{fd} - S_A)
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol           | Units  | JSON   | Description                                   | Default
-----------------|--------|--------|-----------------------------------------------|--------
$E_\mathrm{fd}$  | [p.u.] | `efd`  | Field-voltage output                          |
$I_r$            | [p.u.] | `ir`   | Machine terminal current, real component      | 0.0
$I_i$            | [p.u.] | `ii`   | Machine terminal current, imaginary component | 0.0
$V_S$            | [p.u.] | `vs`   | Stabilizer input signal                       | 0.0
$V_\mathrm{ref}$ | [p.u.] | `vref` | Voltage-control reference                     | 0.0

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
  V_{\mathrm{comp},i} &\leftarrow V_i + k_\mathrm{base}(R_C I_i + X_C I_r) \\
  V_{\mathrm{comp},r} &\leftarrow V_r + k_\mathrm{base}(R_C I_r - X_C I_i) \\
  V_\mathrm{comp} &\leftarrow \sqrt{V_{\mathrm{comp},r}^2 + V_{\mathrm{comp},i}^2} \\
  V_C &\leftarrow V_\mathrm{comp} \\
  x_F &\leftarrow E_\mathrm{fd} \\
  V_F &\leftarrow 0 \\
  e_V &\leftarrow V_\mathrm{ref} + V_S - V_C - V_F \\
  x_\mathrm{LL} &\leftarrow e_V \\
  x_A &\leftarrow \min\left(\max\left(K_A\,x_\mathrm{LL}, E_C V_R^{\min}\right), E_C V_R^{\max}\right) \\
  V_R &\leftarrow \text{clamp}(x_A;\, E_C V_R^{\min}, E_C V_R^{\max})
\end{aligned}
```

A limited state starts within its limits.

## Monitors

Monitor | Units  | Description                    | Note
--------|--------|--------------------------------|----------------
`efd`   | [p.u.] | Field-voltage output           | $E_\mathrm{fd}$
`vr`    | [p.u.] | Voltage-regulator output       | $V_R$
`vfe`   | [p.u.] | Exciter field-current feedback | $V_\mathrm{FE}$
