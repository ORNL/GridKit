# ESST1A

ESST1A is an IEEE ST1A static excitation-system model with a voltage
transducer, two lead-lag stages, a limited voltage regulator, rate feedback, a
field-current limiter, and selectable under-excitation limiter and stabilizer
inputs.

## Notes

None.

## Block Diagram

None.

## Model Parameters

Symbol             | Units     | JSON    | Description                                        | Typical Value | Note
-------------------|-----------|---------|----------------------------------------------------|---------------|-----
$I_{\mathrm{uel}}$ | [integer] | `UEL`   | Under-excitation limiter input-routing selector    | 1             |
$I_{\mathrm{vos}}$ | [integer] | `VOS`   | Stabilizer input-routing selector                  | 1             |
$T_R$              | [sec]     | `Tr`    | Time constant for voltage sensing                  | 0.0           |
$V_I^{\max}$       | [p.u.]    | `Vimax` | Maximum voltage error                              | 1.0           |
$V_I^{\min}$       | [p.u.]    | `Vimin` | Minimum voltage error                              | -1.0          |
$T_C$              | [sec]     | `Tc`    | Numerator time constant of the first lead-lag      | 1.0           |
$T_B$              | [sec]     | `Tb`    | Denominator time constant of the first lead-lag    | 10.0          |
$T_{C1}$           | [sec]     | `Tc1`   | Numerator time constant of the second lead-lag     | 0.0           |
$T_{B1}$           | [sec]     | `Tb1`   | Denominator time constant of the second lead-lag   | 0.0           |
$K_A$              | [p.u.]    | `Ka`    | Voltage regulator gain                             | 200.0         |
$T_A$              | [sec]     | `Ta`    | Voltage regulator time constant                    | 0.02          |
$V_A^{\max}$       | [p.u.]    | `Vamax` | Maximum voltage regulator output                   | 10.0          |
$V_A^{\min}$       | [p.u.]    | `Vamin` | Minimum voltage regulator output                   | -10.0         |
$V_R^{\max}$       | [p.u.]    | `Vrmax` | Maximum field voltage per unit of terminal voltage | 5.0           |
$V_R^{\min}$       | [p.u.]    | `Vrmin` | Minimum field voltage per unit of terminal voltage | -5.0          |
$K_C$              | [p.u.]    | `Kc`    | Rectifier loading factor                           | 0.05          |
$K_F$              | [p.u.]    | `Kf`    | Coefficient for feedback                           | 0.0           |
$T_F$              | [sec]     | `Tf`    | Time constant for feedback                         | 1.0           |
$K_{\mathrm{LR}}$  | [p.u.]    | `Klr`   | Field current limiter gain                         | 0.0           |
$I_{\mathrm{LR}}$  | [p.u.]    | `Ilr`   | Field current limit                                | 0.0           |

Every parameter is optional.
All real-valued parameters must be finite, and `UEL` and `VOS` must be JSON
integers.

### Parameter Validation

A valid ESST1A parameter set must satisfy the following conditions:

```math
\begin{aligned}
  K_A &> 0 \\
  T_C, T_{C1} &\ge 0 \\
  K_C, K_F, K_{\mathrm{LR}} &\ge 0 \\
  V_I^{\min} &\le V_I^{\max} \\
  V_A^{\min} &\le V_A^{\max} \\
  V_R^{\min} &\le V_R^{\max} \\
  I_{\mathrm{uel}} &\in \{0,1,2,3\} \\
  I_{\mathrm{vos}} &\in \{1,2\}
\end{aligned}
```

### Model Derived Parameters

Let $\epsilon_T = 10^{-3}\ \mathrm{sec}$. A time constant below $\epsilon_T$ is
raised to that floor in place, so every equation below uses the raised value:

```math
\begin{aligned}
  T_x &\leftarrow \max\!(T_x,\epsilon_T), \quad x\in\{R,B,B1,A,F\} \\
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

Symbol             | Units  | Description                 | Note
-------------------|--------|-----------------------------|-----
$V_C$              | [p.u.] | Sensed terminal voltage     |
$x_{\mathrm{LL}}$  | [p.u.] | First lead-lag state        |
$x_{\mathrm{LL1}}$ | [p.u.] | Second lead-lag state       |
$V_A$              | [p.u.] | Voltage regulator output    |
$x_F$              | [p.u.] | Stabilizing feedback state  |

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

Smooth functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum), [$\rho$](../../../../CommonMath.md#ramp).

```math
\begin{aligned}
  V_t &= \sqrt{V_r^2+V_i^2} \\
  E_{\mathrm{fd}}^{\min} &= V_t V_R^{\min} \\
  E_{\mathrm{fd}}^{\max} &= V_t V_R^{\max} - K_C I_{\mathrm{fd}} \\
  V_F &= \dfrac{K_F}{T_F}(V_G - x_F) \\
  e_V &= \text{clamp}(V_{\mathrm{ref}} - V_C - V_F + s_{\mathrm{vs}}V_S + s_{\mathrm{uel}}V_{\mathrm{uel}}; V_I^{\min}, V_I^{\max}) \\
  V_{\mathrm{LL1}} &= x_{\mathrm{LL1}} + \dfrac{T_{C1}}{T_{B1}}(V_{\mathrm{LL}} - x_{\mathrm{LL1}}) \\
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
  0 &= -\dot{V}_A + \dfrac{1}{T_A}\text{antiwindup}(V_A, K_A V_{\mathrm{LL1}} - V_A; V_A^{\min}, V_A^{\max}) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_F}(V_G - x_F)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_I + e_V + s_{\mathrm{uel}}^{\mathrm{in}}\rho(V_{\mathrm{uel}} - e_V) \\
  0 &= -V_{\mathrm{LL}} + x_{\mathrm{LL}} + \dfrac{T_C}{T_B}(V_I - x_{\mathrm{LL}}) \\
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
  V_r, V_i &\leftarrow \text{terminal-bus voltage} \\
  I_{\mathrm{fd}} &\leftarrow \text{machine field current} \\
  E_{\mathrm{fd}} &\leftarrow \text{machine field voltage} \\
  V_S &\leftarrow \text{stabilizer signal} \\
  V_{\mathrm{uel}} &\leftarrow \text{under-excitation limiter input} \\
  V_{\mathrm{oel}} &\leftarrow \text{over-excitation limiter input}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero. The gates and limiters use the
inverse smooth [ramp](../../../../CommonMath.md#ramp) $\rho^{-1}$:

```math
\begin{aligned}
  V_C &\leftarrow V_t \\
  V_G &\leftarrow E_{\mathrm{fd}}^{\max} - \rho^{-1}(E_{\mathrm{fd}}^{\max} - E_{\mathrm{fd}}^{\min} - \rho^{-1}(E_{\mathrm{fd}} - E_{\mathrm{fd}}^{\min})) \\
  x_F &\leftarrow V_G \\
  V_R &\leftarrow \begin{cases}
    V_{\mathrm{uel}} + \rho^{-1}(V_{\mathrm{oel}} - \rho^{-1}(V_{\mathrm{oel}} - V_G) - V_{\mathrm{uel}}) & s_{\mathrm{uel}}^{\mathrm{out}} = 1 \\
    V_{\mathrm{oel}} - \rho^{-1}(V_{\mathrm{oel}} - V_G) & s_{\mathrm{uel}}^{\mathrm{out}} = 0
  \end{cases} \\
  V_A &\leftarrow V_R - s_{\mathrm{vs}}^{\mathrm{out}}V_S + K_{\mathrm{LR}}\rho(I_{\mathrm{fd}} - I_{\mathrm{LR}}) \\
  V_I &\leftarrow \dfrac{1}{K_A}V_A \\
  x_{\mathrm{LL}}, V_{\mathrm{LL}}, x_{\mathrm{LL1}} &\leftarrow V_I \\
  e_V &\leftarrow \begin{cases}
    V_{\mathrm{uel}} + \rho^{-1}(V_I - V_{\mathrm{uel}}) & s_{\mathrm{uel}}^{\mathrm{in}} = 1 \\
    V_I & s_{\mathrm{uel}}^{\mathrm{in}} = 0
  \end{cases}
\end{aligned}
```

The steady state requires every argument of $\rho^{-1}$ to be positive and
$V_A^{\min} \le V_A \le V_A^{\max}$.

### Output Initialization

```math
\begin{aligned}
  V_{\mathrm{ref}} &\leftarrow V_C - s_{\mathrm{vs}}V_S - s_{\mathrm{uel}}V_{\mathrm{uel}} + V_I^{\min} + V_I^{\max} - e_V + \rho^{-1}(e_V - V_I^{\min}) - \rho^{-1}(V_I^{\max} - e_V)
\end{aligned}
```

## Monitors

Monitor | Units  | Description          | Note
--------|--------|----------------------|------------------
`efd`   | [p.u.] | Field-voltage output | $E_{\mathrm{fd}}$
