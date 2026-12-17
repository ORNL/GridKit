# EXST1-PTI

EXST1-PTI is a static excitation-system model with a voltage transducer, a
lead-lag stage, a voltage regulator, rate feedback, and field-voltage limits
that track terminal voltage and rectifier loading.

## Notes

None.

## Block Diagram

None.

## Model Parameters

Symbol       | Units  | JSON    | Description                                        | Typical Value | Note
-------------|--------|---------|----------------------------------------------------|---------------|-----
$T_R$        | [sec]  | `Tr`    | Time constant for voltage sensing                  | 0.02          |
$V_I^{\max}$ | [p.u.] | `Vimax` | Maximum voltage error                              | 0.2           |
$V_I^{\min}$ | [p.u.] | `Vimin` | Minimum voltage error                              | -0.2          |
$T_C$        | [sec]  | `Tc`    | Numerator time constant of the lead-lag            | 1.0           |
$T_B$        | [sec]  | `Tb`    | Denominator time constant of the lead-lag          | 10.0          |
$K_A$        | [p.u.] | `Ka`    | Voltage regulator gain                             | 200.0         |
$T_A$        | [sec]  | `Ta`    | Voltage regulator time constant                    | 0.02          |
$V_R^{\max}$ | [p.u.] | `Vrmax` | Maximum field voltage per unit of terminal voltage | 5.0           |
$V_R^{\min}$ | [p.u.] | `Vrmin` | Minimum field voltage per unit of terminal voltage | -5.0          |
$K_C$        | [p.u.] | `Kc`    | Rectifier loading factor                           | 0.05          |
$K_F$        | [p.u.] | `Kf`    | Coefficient for feedback                           | 0.0           |
$T_F$        | [sec]  | `Tf`    | Time constant for feedback                         | 1.0           |

Every parameter is optional.
All parameters must be finite.

### Parameter Validation

A valid EXST1-PTI parameter set must satisfy the following conditions:

```math
\begin{aligned}
  K_A &> 0 \\
  T_C &\ge 0 \\
  K_C, K_F &\ge 0 \\
  V_I^{\min} &\le V_I^{\max} \\
  V_R^{\min} &\le V_R^{\max}
\end{aligned}
```

### Model Derived Parameters

Let $\epsilon_T = 10^{-3}\ \mathrm{sec}$. A time constant below $\epsilon_T$ is
raised to that floor in place, so every equation below uses the raised value:

```math
\begin{aligned}
  T_x &\leftarrow \max\!(T_x,\epsilon_T), \quad x\in\{R,B,A,F\}
\end{aligned}
```

## Model Ports

Name   | Port   | Init    | Description
-------|--------|---------|-------------------------------
`bus`  | Bus    | Known   | Terminal bus voltage
`ifd`  | Input  | Known   | Machine field current
`vref` | Input  | Unknown | Voltage-control reference
`vs`   | Input  | Known   | Stabilizer input signal
`vuel` | Input  | Known   | Under-excitation limiter input
`voel` | Input  | Known   | Over-excitation limiter input
`efd`  | Output | Known   | Field-voltage output

`Known` values are seeded before initialization and preserved. `Unknown` inputs
are initialized in attached signal storage or held constant when unattached. The
`efd` output must be assigned.

## Model Variables

### Internal Variables

#### Differential

Symbol            | Units  | Description                | Note
------------------|--------|----------------------------|-----
$V_C$             | [p.u.] | Sensed terminal voltage    |
$x_{\mathrm{LL}}$ | [p.u.] | Lead-lag state             |
$V_A$             | [p.u.] | Voltage regulator output   |
$x_F$             | [p.u.] | Stabilizing feedback state |

#### Algebraic

Symbol            | Units  | Description           | Note
------------------|--------|-----------------------|------------------------
$V_I$             | [p.u.] | Limited voltage error |
$E_{\mathrm{fd}}$ | [p.u.] | Field voltage         | Published through `efd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol             | Units  | Description                           | Note
-------------------|--------|---------------------------------------|-------------------
$V_r$              | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$              | [p.u.] | Terminal voltage, imaginary component | Bus input
$I_{\mathrm{fd}}$  | [p.u.] | Machine field current                 | Signal port `ifd`
$V_{\mathrm{ref}}$ | [p.u.] | Voltage-control reference             | Signal port `vref`
$V_S$              | [p.u.] | Stabilizer input signal               | Signal port `vs`
$V_{\mathrm{uel}}$ | [p.u.] | Under-excitation limiter input        | Signal port `vuel`
$V_{\mathrm{oel}}$ | [p.u.] | Over-excitation limiter input         | Signal port `voel`

## Model Equations

Smooth functions: [`clamp`](../../../../CommonMath.md#clamp).

```math
\begin{aligned}
  V_t &= \sqrt{V_r^2+V_i^2} \\
  E_{\mathrm{fd}}^{\min} &= V_t V_R^{\min} - K_C I_{\mathrm{fd}} \\
  E_{\mathrm{fd}}^{\max} &= V_t V_R^{\max} - K_C I_{\mathrm{fd}} \\
  V_F &= \dfrac{K_F}{T_F}(V_A - x_F) \\
  V_{\mathrm{LL}} &= x_{\mathrm{LL}} + \dfrac{T_C}{T_B}(V_I - x_{\mathrm{LL}})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(V_t - V_C) \\
  0 &= -\dot{x}_{\mathrm{LL}} + \dfrac{1}{T_B}(V_I - x_{\mathrm{LL}}) \\
  0 &= -\dot{V}_A + \dfrac{1}{T_A}(K_A V_{\mathrm{LL}} - V_A) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_F}(V_A - x_F)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_I + \text{clamp}(V_{\mathrm{ref}} + V_S + V_{\mathrm{uel}} + V_{\mathrm{oel}} - V_C - V_F; V_I^{\min}, V_I^{\max}) \\
  0 &= -E_{\mathrm{fd}} + \text{clamp}(V_A; E_{\mathrm{fd}}^{\min}, E_{\mathrm{fd}}^{\max})
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  V_r, V_i &\leftarrow \text{terminal-bus voltage} \\
  I_{\mathrm{fd}} &\leftarrow \text{machine field current} \\
  E_{\mathrm{fd}} &\leftarrow \text{machine field voltage} \\
  V_S &\leftarrow \text{stabilizer signal} \\
  V_{\mathrm{uel}} &\leftarrow \text{under-excitation limiter input} \\
  V_{\mathrm{oel}} &\leftarrow \text{over-excitation limiter input}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero. The limiters use the inverse
smooth [ramp](../../../../CommonMath.md#ramp) $\rho^{-1}$:

```math
\begin{aligned}
  V_C &\leftarrow V_t \\
  V_A &\leftarrow E_{\mathrm{fd}}^{\min} + E_{\mathrm{fd}}^{\max} - E_{\mathrm{fd}} + \rho^{-1}(E_{\mathrm{fd}} - E_{\mathrm{fd}}^{\min}) - \rho^{-1}(E_{\mathrm{fd}}^{\max} - E_{\mathrm{fd}}) \\
  x_F &\leftarrow V_A \\
  V_I &\leftarrow \dfrac{1}{K_A}V_A \\
  x_{\mathrm{LL}} &\leftarrow V_I
\end{aligned}
```

The steady state requires every argument of $\rho^{-1}$ to be positive.

### Output Initialization

```math
\begin{aligned}
  V_{\mathrm{ref}} &\leftarrow V_C - V_S - V_{\mathrm{uel}} - V_{\mathrm{oel}} + V_I^{\min} + V_I^{\max} - V_I + \rho^{-1}(V_I - V_I^{\min}) - \rho^{-1}(V_I^{\max} - V_I)
\end{aligned}
```

## Monitors

Monitor | Units  | Description          | Note
--------|--------|----------------------|------------------
`efd`   | [p.u.] | Field-voltage output | $E_{\mathrm{fd}}$
