# ESST1A

ESST1A is an IEEE ST1A static excitation-system model with voltage sensing, two
lead-lag stages, a limited voltage regulator, rate feedback, a field-current
limiter, and selectable under-excitation limiter and stabilizer inputs.

## Model Parameters

Symbol             | Units     | JSON    | Description                                                                    | Typical Value | Note
-------------------|-----------|---------|--------------------------------------------------------------------------------|---------------|-----
$I_{\mathrm{uel}}$ | [integer] | `UEL`   | Under-excitation limiter input: 1 summing, 2 input gate, 3 output gate, 0 none | 1             |
$I_{\mathrm{vos}}$ | [integer] | `VOS`   | Stabilizer input: 1 voltage error, 2 regulator output                          | 1             |
$T_R$              | [s]       | `Tr`    | Time constant for voltage sensing                                              | 0.0           |
$V_I^{\max}$       | [p.u.]    | `Vimax` | Maximum voltage error                                                          | 1.0           |
$V_I^{\min}$       | [p.u.]    | `Vimin` | Minimum voltage error                                                          | -1.0          |
$T_C$              | [s]       | `Tc`    | Numerator time constant of the first lead-lag                                  | 1.0           |
$T_B$              | [s]       | `Tb`    | Denominator time constant of the first lead-lag                                | 10.0          |
$T_{C1}$           | [s]       | `Tc1`   | Numerator time constant of the second lead-lag                                 | 0.0           |
$T_{B1}$           | [s]       | `Tb1`   | Denominator time constant of the second lead-lag                               | 0.0           |
$K_A$              | [p.u.]    | `Ka`    | Voltage regulator gain                                                         | 200.0         |
$T_A$              | [s]       | `Ta`    | Voltage regulator time constant                                                | 0.02          |
$V_A^{\max}$       | [p.u.]    | `Vamax` | Maximum voltage regulator output                                               | 10.0          |
$V_A^{\min}$       | [p.u.]    | `Vamin` | Minimum voltage regulator output                                               | -10.0         |
$V_R^{\max}$       | [p.u.]    | `Vrmax` | Maximum field voltage per unit of terminal voltage                             | 5.0           |
$V_R^{\min}$       | [p.u.]    | `Vrmin` | Minimum field voltage per unit of terminal voltage                             | -5.0          |
$K_C$              | [p.u.]    | `Kc`    | Rectifier loading factor                                                       | 0.05          |
$K_F$              | [p.u.]    | `Kf`    | Coefficient for feedback                                                       | 0.0           |
$T_F$              | [s]       | `Tf`    | Time constant for feedback                                                     | 1.0           |
$K_{\mathrm{LR}}$  | [p.u.]    | `Klr`   | Field current limiter gain                                                     | 0.0           |
$I_{\mathrm{LR}}$  | [p.u.]    | `Ilr`   | Field current limit                                                            | 0.0           |

Every parameter is optional.

### Parameter Validation

A valid ESST1A parameter set must satisfy the following conditions:

```math
\begin{aligned}
  K_A &> 0 \\
  T_R, T_C, T_B, T_{C1}, T_{B1}, T_A, T_F &\ge 0 \\
  K_C, K_F, K_{\mathrm{LR}} &\ge 0 \\
  V_I^{\min} &\le V_I^{\max} \\
  V_A^{\min} &\le V_A^{\max} \\
  V_R^{\min} &\le V_R^{\max} \\
  I_{\mathrm{uel}} &\in \{0,1,2,3\} \\
  I_{\mathrm{vos}} &\in \{1,2\}
\end{aligned}
```

### Model Derived Parameters

Let $\epsilon_T = 10^{-3}\ \mathrm{s}$. A time constant below $\epsilon_T$ is
raised to that floor in place, so every equation below uses the raised value:

```math
\begin{aligned}
  T_x &\leftarrow \text{max}(T_x, \epsilon_T), \quad x \in \{R, B, B1, A, F\} \\
  s_{\mathrm{uel}} &= \begin{cases}
    1 & I_{\mathrm{uel}} = 1 \\
    0 & I_{\mathrm{uel}} \ne 1
  \end{cases} \\
  s_{\mathrm{uel}}^{\mathrm{in}} &= \begin{cases}
    1 & I_{\mathrm{uel}} = 2 \\
    0 & I_{\mathrm{uel}} \ne 2
  \end{cases} \\
  s_{\mathrm{uel}}^{\mathrm{out}} &= \begin{cases}
    1 & I_{\mathrm{uel}} = 3 \\
    0 & I_{\mathrm{uel}} \ne 3
  \end{cases} \\
  s_{\mathrm{vs}} &= \begin{cases}
    1 & I_{\mathrm{vos}} = 1 \\
    0 & I_{\mathrm{vos}} \ne 1
  \end{cases} \\
  s_{\mathrm{vs}}^{\mathrm{out}} &= \begin{cases}
    1 & I_{\mathrm{vos}} = 2 \\
    0 & I_{\mathrm{vos}} \ne 2
  \end{cases}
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

Symbol             | Units  | Description                | Note
-------------------|--------|----------------------------|-----
$V_C$              | [p.u.] | Sensed terminal voltage    |
$x_{\mathrm{LL}}$  | [p.u.] | First lead-lag state       |
$x_{\mathrm{LL1}}$ | [p.u.] | Second lead-lag state      |
$V_A$              | [p.u.] | Voltage regulator output   |
$x_F$              | [p.u.] | Stabilizing feedback state |

#### Algebraic

Symbol            | Units  | Description                         | Note
------------------|--------|-------------------------------------|------------------------
$V_I$             | [p.u.] | Limited voltage error               |
$V_{\mathrm{LL}}$ | [p.u.] | First lead-lag output               |
$V_G$             | [p.u.] | Regulator output after the limiters |
$E_{\mathrm{fd}}$ | [p.u.] | Field voltage                       | Published through `efd`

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

Smooth functions: [`antiwindup`](../../../CommonMath.md#antiwindup), [`clamp`](../../../CommonMath.md#clamp), [`leadlag`](../../../CommonMath.md#lead-lag), [`max`](../../../CommonMath.md#maximum), [`min`](../../../CommonMath.md#minimum), [$\rho$](../../../CommonMath.md#ramp).

Define the field-voltage limits, the stabilizing feedback $V_F$, the limited
error $e_V$, and the regulator output less the field-current limiter $V_R$:

```math
\begin{aligned}
  E_{\mathrm{fd}}^{\min} &= V_t V_R^{\min} \\
  E_{\mathrm{fd}}^{\max} &= V_t V_R^{\max} - K_C I_{\mathrm{fd}} \\
  V_F &= \dfrac{K_F}{T_F}(V_G - x_F) \\
  e_V &= \text{clamp}(V_{\mathrm{ref}} - V_C - V_F + s_{\mathrm{vs}}V_S + s_{\mathrm{uel}}V_{\mathrm{uel}}; V_I^{\min}, V_I^{\max}) \\
  V_R &= V_A + s_{\mathrm{vs}}^{\mathrm{out}}V_S - K_{\mathrm{LR}}\rho(I_{\mathrm{fd}} - I_{\mathrm{LR}})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(V_t - V_C) \\
  0 &= -\dot{x}_{\mathrm{LL}} + \dfrac{1}{T_B}(V_I - x_{\mathrm{LL}}) \\
  0 &= -\dot{x}_{\mathrm{LL1}} + \dfrac{1}{T_{B1}}(V_{\mathrm{LL}} - x_{\mathrm{LL1}}) \\
  0 &= -\dot{V}_A + \dfrac{1}{T_A}\text{antiwindup}(V_A, K_A\,\text{leadlag}(V_{\mathrm{LL}}, x_{\mathrm{LL1}}; T_{C1}, T_{B1}) - V_A; V_A^{\min}, V_A^{\max}) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_F}(V_G - x_F)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_I + e_V + s_{\mathrm{uel}}^{\mathrm{in}}\rho(V_{\mathrm{uel}} - e_V) \\
  0 &= -V_{\mathrm{LL}} + \text{leadlag}(V_I, x_{\mathrm{LL}}; T_C, T_B) \\
  0 &= -V_G + \text{min}(V_R + s_{\mathrm{uel}}^{\mathrm{out}}\rho(V_{\mathrm{uel}} - V_R), V_{\mathrm{oel}}) \\
  0 &= -E_{\mathrm{fd}} + \text{max}(E_{\mathrm{fd}}^{\min}, \text{min}(V_G, E_{\mathrm{fd}}^{\max}))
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
  e_V &\leftarrow \text{clamp}(V_{\mathrm{ref}} - V_t + s_{\mathrm{vs}}V_S + s_{\mathrm{uel}}V_{\mathrm{uel}}; V_I^{\min}, V_I^{\max}) \\
  V_I &\leftarrow e_V + s_{\mathrm{uel}}^{\mathrm{in}}\rho(V_{\mathrm{uel}} - e_V) \\
  x_{\mathrm{LL}}, V_{\mathrm{LL}}, x_{\mathrm{LL1}} &\leftarrow V_I \\
  V_A &\leftarrow K_A V_I \\
  V_R &\leftarrow V_A + s_{\mathrm{vs}}^{\mathrm{out}}V_S - K_{\mathrm{LR}}\rho(I_{\mathrm{fd}} - I_{\mathrm{LR}}) \\
  V_G, x_F &\leftarrow \text{min}(V_R + s_{\mathrm{uel}}^{\mathrm{out}}\rho(V_{\mathrm{uel}} - V_R), V_{\mathrm{oel}})
\end{aligned}
```

Initialization rejects values that do not satisfy

```math
\begin{aligned}
  V_A^{\min} &\le V_A \le V_A^{\max} \\
  E_{\mathrm{fd}} &= \text{max}(E_{\mathrm{fd}}^{\min}, \text{min}(V_G, E_{\mathrm{fd}}^{\max}))
\end{aligned}
```

## Monitors

Monitor | Units  | Description                         | Note
--------|--------|-------------------------------------|-------------------
`efd`   | [p.u.] | Field voltage                       | $E_{\mathrm{fd}}$
`vc`    | [p.u.] | Sensed terminal voltage             | $V_C$
`xll`   | [p.u.] | First lead-lag state                | $x_{\mathrm{LL}}$
`xll1`  | [p.u.] | Second lead-lag state               | $x_{\mathrm{LL1}}$
`va`    | [p.u.] | Voltage regulator output            | $V_A$
`xf`    | [p.u.] | Stabilizing feedback state          | $x_F$
`vi`    | [p.u.] | Limited voltage error               | $V_I$
`vg`    | [p.u.] | Regulator output after the limiters | $V_G$
