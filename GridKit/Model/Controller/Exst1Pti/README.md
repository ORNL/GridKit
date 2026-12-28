# EXST1-PTI

EXST1-PTI is a static excitation-system model with voltage sensing, a lead-lag
stage, a voltage regulator, rate feedback, and field-voltage limits that follow
the terminal voltage and the rectifier loading.

## Model Parameters

Symbol       | Units  | JSON    | Description                                        | Typical Value | Note
-------------|--------|---------|----------------------------------------------------|---------------|-----
$T_R$        | [s]    | `Tr`    | Time constant for voltage sensing                  | 0.02          |
$V_I^{\max}$ | [p.u.] | `Vimax` | Maximum voltage error                              | 0.2           |
$V_I^{\min}$ | [p.u.] | `Vimin` | Minimum voltage error                              | -0.2          |
$T_C$        | [s]    | `Tc`    | Numerator time constant of the lead-lag            | 1.0           |
$T_B$        | [s]    | `Tb`    | Denominator time constant of the lead-lag          | 10.0          |
$K_A$        | [p.u.] | `Ka`    | Voltage regulator gain                             | 200.0         |
$T_A$        | [s]    | `Ta`    | Voltage regulator time constant                    | 0.02          |
$V_R^{\max}$ | [p.u.] | `Vrmax` | Maximum field voltage per unit of terminal voltage | 5.0           |
$V_R^{\min}$ | [p.u.] | `Vrmin` | Minimum field voltage per unit of terminal voltage | -5.0          |
$K_C$        | [p.u.] | `Kc`    | Rectifier loading factor                           | 0.05          |
$K_F$        | [p.u.] | `Kf`    | Coefficient for feedback                           | 0.0           |
$T_F$        | [s]    | `Tf`    | Time constant for feedback                         | 1.0           |

Every parameter is optional.

### Parameter Validation

A valid EXST1-PTI parameter set must satisfy the following conditions:

```math
\begin{aligned}
  K_A &> 0 \\
  T_R, T_C, T_B, T_A, T_F &\ge 0 \\
  K_C, K_F &\ge 0 \\
  V_I^{\min} &\le V_I^{\max} \\
  V_R^{\min} &\le V_R^{\max}
\end{aligned}
```

### Model Derived Parameters

Let $\epsilon_T = 10^{-3}\ \mathrm{s}$. A time constant below $\epsilon_T$ is
raised to that floor in place, so every equation below uses the raised value:

```math
\begin{aligned}
  T_x &\leftarrow \text{max}(T_x, \epsilon_T), \quad x \in \{R, B, A, F\}
\end{aligned}
```

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|----------------------------------
`ec`   | Input  | Known | Terminal-voltage magnitude
`ifd`  | Input  | Known | Field current on the exciter base
`vref` | Input  | Known | Voltage-control reference
`vs`   | Input  | Known | Stabilizer signal
`vuel` | Input  | Known | Under-excitation limiter signal
`voel` | Input  | Known | Over-excitation limiter signal
`efd`  | Output | Known | Field voltage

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

Symbol             | Units  | Description                       | Note
-------------------|--------|-----------------------------------|-------------------
$V_t$              | [p.u.] | Terminal-voltage magnitude        | Signal port `ec`
$I_{\mathrm{fd}}$  | [p.u.] | Field current on the exciter base | Signal port `ifd`
$V_{\mathrm{ref}}$ | [p.u.] | Voltage-control reference         | Signal port `vref`
$V_S$              | [p.u.] | Stabilizer signal                 | Signal port `vs`
$V_{\mathrm{uel}}$ | [p.u.] | Under-excitation limiter signal   | Signal port `vuel`
$V_{\mathrm{oel}}$ | [p.u.] | Over-excitation limiter signal    | Signal port `voel`

## Model Equations

Smooth functions: [`clamp`](../../../CommonMath.md#clamp), [`leadlag`](../../../CommonMath.md#lead-lag), [`max`](../../../CommonMath.md#maximum), [`min`](../../../CommonMath.md#minimum).

Define the field-voltage limits and the stabilizing feedback $V_F$:

```math
\begin{aligned}
  E_{\mathrm{fd}}^{\min} &= V_t V_R^{\min} - K_C I_{\mathrm{fd}} \\
  E_{\mathrm{fd}}^{\max} &= V_t V_R^{\max} - K_C I_{\mathrm{fd}} \\
  V_F &= \dfrac{K_F}{T_F}(V_A - x_F)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(V_t - V_C) \\
  0 &= -\dot{x}_{\mathrm{LL}} + \dfrac{1}{T_B}(V_I - x_{\mathrm{LL}}) \\
  0 &= -\dot{V}_A + \dfrac{1}{T_A}(K_A\,\text{leadlag}(V_I, x_{\mathrm{LL}}; T_C, T_B) - V_A) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_F}(V_A - x_F)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_I + \text{clamp}(V_{\mathrm{ref}} + V_S + V_{\mathrm{uel}} + V_{\mathrm{oel}} - V_C - V_F; V_I^{\min}, V_I^{\max}) \\
  0 &= -E_{\mathrm{fd}} + \text{max}(E_{\mathrm{fd}}^{\min}, \text{min}(V_A, E_{\mathrm{fd}}^{\max}))
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  V_t &\leftarrow \text{terminal-voltage magnitude} \\
  I_{\mathrm{fd}} &\leftarrow \text{field current on the exciter base} \\
  V_{\mathrm{ref}} &\leftarrow \text{voltage-control reference} \\
  V_S &\leftarrow \text{stabilizer signal} \\
  V_{\mathrm{uel}} &\leftarrow \text{under-excitation limiter signal} \\
  V_{\mathrm{oel}} &\leftarrow \text{over-excitation limiter signal} \\
  E_{\mathrm{fd}} &\leftarrow \text{field voltage}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  V_C &\leftarrow V_t \\
  V_I, x_{\mathrm{LL}} &\leftarrow \text{clamp}(V_{\mathrm{ref}} + V_S + V_{\mathrm{uel}} + V_{\mathrm{oel}} - V_t; V_I^{\min}, V_I^{\max}) \\
  V_A, x_F &\leftarrow K_A V_I
\end{aligned}
```

Initialization rejects values that do not satisfy

```math
\begin{aligned}
  E_{\mathrm{fd}} &= \text{max}(E_{\mathrm{fd}}^{\min}, \text{min}(V_A, E_{\mathrm{fd}}^{\max}))
\end{aligned}
```

## Monitors

Monitor | Units  | Description                | Note
--------|--------|----------------------------|------------------
`efd`   | [p.u.] | Field voltage              | $E_{\mathrm{fd}}$
`vc`    | [p.u.] | Sensed terminal voltage    | $V_C$
`xll`   | [p.u.] | Lead-lag state             | $x_{\mathrm{LL}}$
`va`    | [p.u.] | Voltage regulator output   | $V_A$
`xf`    | [p.u.] | Stabilizing feedback state | $x_F$
`vi`    | [p.u.] | Limited voltage error      | $V_I$
