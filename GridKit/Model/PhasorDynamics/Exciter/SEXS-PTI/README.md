# SEXS-PTI

Simplified excitation-system model.

## Block Diagram

![](../../../../../docs/Figures/SEXS_PTI_DIAGRAM.png)

Figure 1: Exciter SEXS-PTI model. Figure courtesy of [PowerWorld](https://www.powerworld.com/WebHelp/)

## Model Parameters

Symbol                   | Units  | JSON     | Description                                 | Typical Value | Note
-------------------------|--------|----------|---------------------------------------------|---------------|-----
$T_A$                    | [s]    | `Ta`     | Numerator time constant of lead–lag block   |               |
$T_B$                    | [s]    | `Tb`     | Denominator time constant of lead–lag block |               |
$T_E$                    | [s]    | `Te`     | Exciter field time constant                 |               |
$K$                      | [p.u.] | `K`      | Voltage regulator gain                      |               |
$E_{\mathrm{fd}}^{\max}$ | [p.u.] | `Efdmax` | Maximum excitation output                   |               |
$E_{\mathrm{fd}}^{\min}$ | [p.u.] | `Efdmin` | Minimum excitation output                   |               |

PowerWorld/PSS/E SEXS_PTI data often gives $T_A/T_B$ as a ratio. GridKit stores
$T_A$ and $T_B$ separately, so convert ratio-format data with
$T_A = (T_A/T_B)T_B$ before passing parameters to the model.

Omitted parameters default to 0.

### Parameter Validation

A valid SEXS-PTI parameter set must satisfy the following conditions:

```math
\begin{aligned}
  T_A &\ge 0 \\
  T_B, T_E, K &> 0 \\
  E_{\mathrm{fd}}^{\min} &< E_{\mathrm{fd}}^{\max}
\end{aligned}
```

### Model Derived Parameters

None.

## Model Ports

Name   | Port   | Description
-------|--------|------------
`bus`  | Bus    | Terminal bus voltage
`vref` | Input  | Voltage-control reference
`vs`   | Input  | Stabilizer input signal
`vuel` | Input  | Under-excitation limiter input
`voel` | Input  | Over-excitation limiter input
`efd`  | Output | Required field voltage output

## Model Variables

### Internal Variables

#### Differential

Symbol            | Units  | Description                  | Note
------------------|--------|------------------------------|-----
$x_{\mathrm{LL}}$ | [p.u.] | Input lead–lag state         |
$E_{\mathrm{fd}}$ | [p.u.] | Exciter field voltage output |

#### Algebraic

Symbol            | Units  | Description                   | Note
------------------|--------|-------------------------------|-----
$V_{\mathrm{tr}}$ | [p.u.] | Terminal voltage error signal |

### External Variables

#### Differential

None.

#### Algebraic

Symbol             | Units  | Description                           | Note
-------------------|--------|---------------------------------------|-------------------
$V_r$              | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$              | [p.u.] | Terminal voltage, imaginary component | Bus input
$V_{\mathrm{ref}}$ | [p.u.] | Reference voltage                     | Signal port `vref`
$V_S$              | [p.u.] | Stabilizer output                     | Signal port `vs`
$V_{\mathrm{oel}}$ | [p.u.] | Over-excitation limiter signal        | Signal port `voel`
$V_{\mathrm{uel}}$ | [p.u.] | Under-excitation limiter signal       | Signal port `vuel`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
E_C = \sqrt{V_r^2+V_i^2}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
V_{\mathrm{LL}} &= \text{leadlag}(V_{\mathrm{tr}},x_{\mathrm{LL}};T_A,T_B) \\
f &= \dfrac{K V_{\mathrm{LL}}-E_{\mathrm{fd}}}{T_E} \\
0 &= -\dot x_{\mathrm{LL}}+\dfrac{V_{\mathrm{tr}}-x_{\mathrm{LL}}}{T_B} \\
0 &= -\dot E_{\mathrm{fd}}+\text{antiwindup}(E_{\mathrm{fd}},f;E_{\mathrm{fd}}^{\min},E_{\mathrm{fd}}^{\max})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
0&=-V_{\mathrm{tr}}-E_C+V_{\mathrm{ref}}+V_S+V_{\mathrm{oel}}+V_{\mathrm{uel}}
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol             | Units  | JSON   | Description                      | Default
-------------------|--------|--------|----------------------------------|--------
$E_{\mathrm{fd}}$  | [p.u.] | `efd`  | Field voltage (machine base)     |
$V_S$              | [p.u.] | `vs`   | Stabilizer voltage               | 0.0
$V_{\mathrm{uel}}$ | [p.u.] | `vuel` | Under-excitation limiter voltage | 0.0
$V_{\mathrm{oel}}$ | [p.u.] | `voel` | Over-excitation limiter voltage  | 0.0
$V_{\mathrm{ref}}$ | [p.u.] | `vref` | Voltage reference                |

### Internal Initialization

Use the machine field voltage $E_{\mathrm{fd}}$ and the stabilizer and
limiter inputs to compute the steady-state reference.

```math
\begin{aligned}
V_{\mathrm{tr}} &\leftarrow \dfrac{E_{\mathrm{fd}}}{K} \\
x_{\mathrm{LL}} &\leftarrow V_{\mathrm{tr}} \\
V_{\mathrm{ref}} &\leftarrow E_C + V_{\mathrm{tr}} - V_S - V_{\mathrm{oel}} - V_{\mathrm{uel}}
\end{aligned}
```

All derivatives initialize to zero.

## Monitors

Monitor | Units  | Description          | Note
--------|--------|----------------------|------------------
`efd`   | [p.u.] | Field-voltage output | $E_{\mathrm{fd}}$
