# BPAFE

BPAFE is the BPA type FE excitation-system model, the WSCC type E (DC3) model
of a DC commutator exciter with load compensation. Its field is set by a
motor-operated rheostat for small voltage errors and by raise and lower
contacts for large ones.

## Notes

- $V_\mathrm{comp}$ is $V_C$ in Fig. 1, and $V_C$ is its filtered value.
- Fig. 1 names State 1 the field voltage before a limit but draws no limit. The
  model has none.
- PowerWorld lists no parameter names for this model. The names follow the
  labels of Fig. 1.
- Fig. 1 does not define $S_E$. It is given by two points, as in the other
  exciters.

## Block Diagram

![BPAFE exciter block diagram](../../../../../docs/Figures/PhasorDynamics/BPAFE/diagram.png)

Figure 1: BPAFE exciter model. Figure courtesy of the
[PowerWorld BPAFE model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20BPA%20FE.htm).

## Model Parameters

Symbol            | Units  | JSON    | Description                                             | Typical Value | Note
------------------|--------|---------|---------------------------------------------------------|---------------|---------------
$S^\mathrm{rate}$ | [MVA]  | `mva`   | Machine power base                                      | 100.0         | Machine rating
$R_C$             | [p.u.] | `Rc`    | Load compensation resistance                            | 0.0           |
$X_C$             | [p.u.] | `Xc`    | Load compensation reactance                             | 0.0           |
$T_R$             | [s]    | `Tr`    | Voltage transducer time constant                        | 0.0           |
$K_V$             | [p.u.] | `Kv`    | Voltage-error threshold of the raise and lower contacts | 0.05          |
$T_\mathrm{RH}$   | [s]    | `Trh`   | Rheostat full-range travel time                         | 60.0          |
$V_R^{\max}$      | [p.u.] | `Vrmax` | Maximum regulator output                                | 5.0           |
$V_R^{\min}$      | [p.u.] | `Vrmin` | Minimum regulator output                                | 0.0           |
$T_E$             | [s]    | `Te`    | Exciter time constant                                   | 0.5           |
$K_E$             | [p.u.] | `Ke`    | Exciter field resistance constant                       | 1.0           |
$E_1$             | [p.u.] | `E1`    | First saturation voltage point                          | 3.375         |
$S_E(E_1)$        | [p.u.] | `SE1`   | Saturation coefficient at E1                            | 0.267         |
$E_2$             | [p.u.] | `E2`    | Second saturation voltage point                         | 3.15          |
$S_E(E_2)$        | [p.u.] | `SE2`   | Saturation coefficient at E2                            | 0.068         |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_E\} \\
  S^\mathrm{rate} &> 0 \\
  T_\mathrm{RH} &> 0 \\
  K_V &> 0 \\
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
`efd`  | Output | Known | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description                  | Note
----------------|--------|------------------------------|-------------------------------------------
$E_\mathrm{fd}$ | [p.u.] | Field voltage                | State 1 in Fig. 1; published through `efd`
$V_C$           | [p.u.] | Filtered compensated voltage | State 2 in Fig. 1
$V_\mathrm{RH}$ | [p.u.] | Rheostat setting             | State 3 in Fig. 1

#### Algebraic

Symbol | Units  | Description                                                   | Note
-------|--------|---------------------------------------------------------------|-----
$V_L$  | [p.u.] | Rheostat setting or minimum output with closed lower contacts |
$V_R$  | [p.u.] | Regulator output                                              |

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

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`below`](../../../../CommonMath.md#below), [`clamp`](../../../../CommonMath.md#clamp), [`qramp`](../../../../CommonMath.md#quadratic-ramp).

```math
\begin{aligned}
  V_{\mathrm{comp},r} &= V_r + k_\mathrm{base}(R_C I_r - X_C I_i) \\
  V_{\mathrm{comp},i} &= V_i + k_\mathrm{base}(R_C I_i + X_C I_r) \\
  V_\mathrm{comp} &= \sqrt{V_{\mathrm{comp},r}^2 + V_{\mathrm{comp},i}^2} \\
  e_V &= V_\mathrm{ref} - V_C \\
  s_\mathrm{R} &= \text{above}(e_V;\, K_V) \\
  s_\mathrm{L} &= \text{below}(e_V;\, -K_V)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{E}_\mathrm{fd} + \dfrac{1}{T_E}\left[V_R - K_E E_\mathrm{fd} - S_B\,\text{qramp}(E_\mathrm{fd} - S_A)\right] \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(V_\mathrm{comp} - V_C) \\
  0 &= -\dot{V}_\mathrm{RH} + \text{antiwindup}\left(V_\mathrm{RH}, \dfrac{V_R^{\max} - V_R^{\min}}{K_V T_\mathrm{RH}}\,\text{clamp}(e_V;\, -K_V, K_V);\, V_R^{\min}, V_R^{\max}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_L + V_\mathrm{RH} + s_\mathrm{L}(V_R^{\min} - V_\mathrm{RH}) \\
  0 &= -V_R + V_L + s_\mathrm{R}(V_R^{\max} - V_L)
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
  V_{\mathrm{comp},i} &\leftarrow V_i + k_\mathrm{base}(R_C I_i + X_C I_r) \\
  V_{\mathrm{comp},r} &\leftarrow V_r + k_\mathrm{base}(R_C I_r - X_C I_i) \\
  V_\mathrm{comp} &\leftarrow \sqrt{V_{\mathrm{comp},r}^2 + V_{\mathrm{comp},i}^2} \\
  V_C &\leftarrow V_\mathrm{comp} \\
  V_R &\leftarrow K_E E_\mathrm{fd} + S_B\,\text{qramp}(E_\mathrm{fd} - S_A) \\
  s_\mathrm{R}, s_\mathrm{L} &\leftarrow \text{above}(0;\, K_V) \\
  V_L &\leftarrow \dfrac{V_R - s_\mathrm{R} V_R^{\max}}{1 - s_\mathrm{R}} \\
  V_\mathrm{RH} &\leftarrow \dfrac{V_L - s_\mathrm{L} V_R^{\min}}{1 - s_\mathrm{L}}
\end{aligned}
```

## Monitors

Monitor | Units  | Description          | Note
--------|--------|----------------------|----------------
`efd`   | [p.u.] | Field-voltage output | $E_\mathrm{fd}$
`vr`    | [p.u.] | Regulator output     | $V_R$
`vrh`   | [p.u.] | Rheostat setting     | $V_\mathrm{RH}$
