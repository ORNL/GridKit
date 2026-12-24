# BPAED

BPAED is the BPA type ED excitation-system model with a saturable current and
potential transformer source. The source voltage, reduced by the field current,
is added to the output of a two-stage voltage regulator.

## Notes

- $V_T'$ of Fig. 1 is taken as the terminal voltage.
- The source voltage of Fig. 1, $V_\mathrm{THEV}\sqrt{1 - A}$ with $A = (0.78
  I_\mathrm{fd} / V_\mathrm{THEV})^2$, is evaluated as $V_X =
  \sqrt{V_\mathrm{THEV}^2 - (0.78 I_\mathrm{fd})^2}$. The mask $s_\mathrm{src}$
  removes the exciter input for $A$ above 1. The monitored $V_B$ is taken ahead
  of this mask.
- PowerWorld lists no parameter names for this model. The names follow the
  labels of Fig. 1.

## Block Diagram

![BPAED exciter block diagram](../../../../../docs/Figures/PhasorDynamics/BPAED/diagram.png)

Figure 1: BPAED exciter model. Figure courtesy of the
[PowerWorld BPAED model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20BPA%20ED.htm).

## Model Parameters

Symbol            | Units  | JSON    | Description                       | Typical Value | Note
------------------|--------|---------|-----------------------------------|---------------|---------------
$S^\mathrm{rate}$ | [MVA]  | `mva`   | Machine power base                | 100.0         | Machine rating
$T_R$             | [s]    | `Tr`    | Voltage transducer time constant  | 0.02          |
$K_A$             | [p.u.] | `Ka`    | Voltage-regulator gain            | 120.0         |
$T_A$             | [s]    | `Ta`    | Voltage-regulator time constant   | 0.15          |
$T_\mathrm{A1}$   | [s]    | `Ta1`   | Regulator output time constant    | 0.02          |
$V_R^{\max}$      | [p.u.] | `Vrmax` | Maximum voltage-regulator output  | 1.2           |
$V_R^{\min}$      | [p.u.] | `Vrmin` | Minimum voltage-regulator output  | -1.2          |
$K_P$             | [p.u.] | `Kp`    | Potential source gain             | 1.7           |
$K_I$             | [p.u.] | `Ki`    | Current source gain               | 1.7           |
$V_B^{\max}$      | [p.u.] | `VbMax` | Maximum exciter input             | 6.0           |
$K_E$             | [p.u.] | `Ke`    | Exciter field resistance constant | 1.0           |
$T_E$             | [s]    | `Te`    | Exciter time constant             | 0.5           |
$K_F$             | [p.u.] | `Kf`    | Rate feedback gain                | 0.05          |
$T_F$             | [s]    | `Tf`    | Rate feedback time constant       | 1.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_A, T_\mathrm{A1}, T_E, T_F\} \\
  S^\mathrm{rate} &> 0 \\
  K_P, K_I &\ge 0 \\
  K_A &> 0 \\
  K_E &> 0 \\
  V_B^{\max} &> 0 \\
  V_R^{\min} &< V_R^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{rate}}
\end{aligned}
```

## Model Ports

Name   | Port   | Init    | Description
-------|--------|---------|----------------------------------------------
`bus`  | Bus    | Known   | Terminal bus voltage
`ir`   | Input  | Known   | Machine terminal current, real component
`ii`   | Input  | Known   | Machine terminal current, imaginary component
`ifd`  | Input  | Known   | Machine field current; required
`vref` | Input  | Unknown | Voltage-control reference
`vs`   | Input  | Known   | Stabilizer input signal
`efd`  | Output | Known   | Field-voltage output; required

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

Symbol | Units  | Description           | Note
-------|--------|-----------------------|-----
$e_V$  | [p.u.] | Voltage error         |
$V_X$  | [p.u.] | Source voltage        |
$V_B$  | [p.u.] | Limited exciter input |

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
$I_\mathrm{fd}$  | [p.u.] | Machine field current                         | Signal port `ifd`
$V_\mathrm{ref}$ | [p.u.] | Voltage-control reference                     | Signal port `vref`
$V_S$            | [p.u.] | Stabilizer input signal                       | Signal port `vs`

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`ramp`](../../../../CommonMath.md#ramp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_F &= \dfrac{K_F}{T_F}(E_\mathrm{fd} - x_F) \\
  V_{\mathrm{THEV},r} &= K_P V_r - K_I k_\mathrm{base} I_i \\
  V_{\mathrm{THEV},i} &= K_P V_i + K_I k_\mathrm{base} I_r \\
  s_\mathrm{src} &= \text{above}\left(V_{\mathrm{THEV},r}^2 + V_{\mathrm{THEV},i}^2;\, (0.78 I_\mathrm{fd})^2\right)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{E}_\mathrm{fd} + \dfrac{1}{T_E}(s_\mathrm{src} V_B - K_E E_\mathrm{fd}) \\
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
  0 &= -V_X + \sqrt{\text{ramp}\left(V_{\mathrm{THEV},r}^2 + V_{\mathrm{THEV},i}^2 - (0.78 I_\mathrm{fd})^2\right)} \\
  0 &= -V_B + \text{clamp}(V_R + V_X;\, 0, V_B^{\max})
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
  I_r &\leftarrow \text{machine terminal current, real component or 0} \\
  I_i &\leftarrow \text{machine terminal current, imaginary component or 0} \\
  I_\mathrm{fd} &\leftarrow \text{machine field current} \\
  V_S &\leftarrow \text{stabilizer input signal or 0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  V_X &\leftarrow \sqrt{\text{ramp}\left(V_{\mathrm{THEV},r}^2 + V_{\mathrm{THEV},i}^2 - (0.78 I_\mathrm{fd})^2\right)} \\
  V_B &\leftarrow \dfrac{K_E E_\mathrm{fd}}{s_\mathrm{src}} \\
  V_R &\leftarrow \text{clamp}^{-1}(V_B;\, 0, V_B^{\max}) - V_X \\
  V_A &\leftarrow V_R \\
  e_V &\leftarrow \dfrac{V_A}{K_A} \\
  x_F &\leftarrow E_\mathrm{fd} \\
  V_C &\leftarrow E_C
\end{aligned}
```

Initialization rejects $A \ge 1$ and $V_B$ or $V_R$ outside its limits.

### Output Initialization

```math
\begin{aligned}
  V_\mathrm{ref} &\leftarrow e_V + V_C - V_S
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor | Units  | Description              | Note
--------|--------|--------------------------|----------------
`efd`   | [p.u.] | Field-voltage output     | $E_\mathrm{fd}$
`vr`    | [p.u.] | Voltage-regulator output | $V_R$
`vb`    | [p.u.] | Limited exciter input    | $V_B$
