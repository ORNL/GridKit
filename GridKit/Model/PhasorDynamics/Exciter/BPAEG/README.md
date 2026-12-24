# BPAEG

BPAEG is the BPA type EG equivalent model of a static excitation system with
controlled rectifiers, whose limits do not depend on the terminal voltage.

## Notes

- `vs` is $V_\mathrm{SO}$ in Fig. 1.
- PowerWorld lists no parameter names for this model. The names follow the
  labels of Fig. 1.

## Block Diagram

![BPAEG exciter block diagram](../../../../../docs/Figures/PhasorDynamics/BPAEG/diagram.png)

Figure 1: BPAEG exciter model. Figure courtesy of the
[PowerWorld BPAEG model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20BPA%20EG.htm).

## Model Parameters

Symbol          | Units  | JSON    | Description                     | Typical Value | Note
----------------|--------|---------|---------------------------------|---------------|-----
$K_A$           | [p.u.] | `Ka`    | Voltage-regulator gain          | 100.0         |
$T_A$           | [s]    | `Ta`    | Voltage-regulator time constant | 0.05          |
$T_\mathrm{A1}$ | [s]    | `Ta1`   | Regulator output time constant  | 0.01          |
$V_R^{\max}$    | [p.u.] | `Vrmax` | Maximum field voltage           | 6.0           |
$V_R^{\min}$    | [p.u.] | `Vrmin` | Minimum field voltage           | -5.0          |
$K_F$           | [p.u.] | `Kf`    | Rate feedback gain              | 0.05          |
$T_F$           | [s]    | `Tf`    | Rate feedback time constant     | 1.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_A, T_\mathrm{A1}, T_F\} \\
  K_A &> 0 \\
  V_R^{\min} &< V_R^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

None.

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|-------------------------------
`bus`  | Bus    | Known | Terminal bus voltage
`vref` | Input  | Known | Voltage-control reference
`vs`   | Input  | Known | Stabilizer input signal
`efd`  | Output | Known | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description                        | Note
----------------|--------|------------------------------------|-------------------------------------------
$E_\mathrm{fd}$ | [p.u.] | Field voltage                      | State 1 in Fig. 1; published through `efd`
$V_A$           | [p.u.] | Voltage-regulator amplifier output | State 2 in Fig. 1
$x_F$           | [p.u.] | Rate feedback state                | State 3 in Fig. 1

#### Algebraic

Symbol | Units  | Description   | Note
-------|--------|---------------|-----
$e_V$  | [p.u.] | Voltage error |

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

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_F &= \dfrac{K_F}{T_F}(E_\mathrm{fd} - x_F)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{E}_\mathrm{fd} + \text{antiwindup}\left(E_\mathrm{fd}, \dfrac{1}{T_\mathrm{A1}}(V_A - E_\mathrm{fd});\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -\dot{V}_A + \dfrac{1}{T_A}(K_A e_V - V_A) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_F}(E_\mathrm{fd} - x_F)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + V_\mathrm{ref} + V_S - E_C - V_F
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol           | Units  | JSON   | Description               | Default
-----------------|--------|--------|---------------------------|--------
$E_\mathrm{fd}$  | [p.u.] | `efd`  | Field-voltage output      |
$V_S$            | [p.u.] | `vs`   | Stabilizer input signal   | 0.0
$V_\mathrm{ref}$ | [p.u.] | `vref` | Voltage-control reference | 0.0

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
  x_F &\leftarrow E_\mathrm{fd} \\
  V_F &\leftarrow 0 \\
  e_V &\leftarrow V_\mathrm{ref} + V_S - E_C - V_F \\
  V_A &\leftarrow K_A e_V
\end{aligned}
```

## Monitors

Monitor | Units  | Description                        | Note
--------|--------|------------------------------------|----------------
`efd`   | [p.u.] | Field-voltage output               | $E_\mathrm{fd}$
`va`    | [p.u.] | Voltage-regulator amplifier output | $V_A$
