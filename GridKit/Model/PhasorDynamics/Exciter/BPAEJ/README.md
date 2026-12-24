# BPAEJ

BPAEJ is the BPA type EJ excitation-system model, the Westinghouse static Grand
Couple PP#3 exciter supplied from the generator terminals, with a two-stage
voltage regulator and rate feedback of the regulator output.

## Notes

- `vs` is $V_\mathrm{SO}$ in Fig. 1.
- $V_T'$ of Fig. 1 is taken as the terminal voltage.
- PowerWorld lists no parameter names for this model. The names follow the
  labels of Fig. 1.

## Block Diagram

![BPAEJ exciter block diagram](../../../../../docs/Figures/PhasorDynamics/BPAEJ/diagram.png)

Figure 1: BPAEJ exciter model. Figure courtesy of the
[PowerWorld BPAEJ model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20BPA%20EJ.htm).

## Model Parameters

Symbol                 | Units  | JSON     | Description                                     | Typical Value | Note
-----------------------|--------|----------|-------------------------------------------------|---------------|-----
$T_R$                  | [s]    | `Tr`     | Voltage transducer time constant                | 0.02          |
$K_A$                  | [p.u.] | `Ka`     | Voltage-regulator gain                          | 100.0         |
$T_A$                  | [s]    | `Ta`     | Voltage-regulator time constant                 | 0.05          |
$T_\mathrm{A1}$        | [s]    | `Ta1`    | Regulator output time constant                  | 0.01          |
$V_R^{\max}$           | [p.u.] | `Vrmax`  | Maximum voltage-regulator output                | 6.0           |
$V_R^{\min}$           | [p.u.] | `Vrmin`  | Minimum voltage-regulator output                | -5.0          |
$E_\mathrm{fd}^{\max}$ | [p.u.] | `Efdmax` | Maximum field voltage at rated terminal voltage | 5.0           |
$E_\mathrm{fd}^{\min}$ | [p.u.] | `Efdmin` | Minimum field voltage at rated terminal voltage | -4.0          |
$K_F$                  | [p.u.] | `Kf`     | Rate feedback gain                              | 0.05          |
$T_F$                  | [s]    | `Tf`     | Rate feedback time constant                     | 1.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_A, T_\mathrm{A1}, T_F\} \\
  K_A &> 0 \\
  V_R^{\min} &< V_R^{\max} \\
  E_\mathrm{fd}^{\min} &< E_\mathrm{fd}^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

None.

## Model Ports

Name   | Port   | Init    | Description
-------|--------|---------|-------------------------------
`bus`  | Bus    | Known   | Terminal bus voltage
`vref` | Input  | Unknown | Voltage-control reference
`vs`   | Input  | Known   | Stabilizer input signal
`efd`  | Output | Known   | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description                        | Note
-------|--------|------------------------------------|------------------
$V_R$  | [p.u.] | Voltage-regulator output           | State 1 in Fig. 1
$V_C$  | [p.u.] | Filtered terminal voltage          | State 2 in Fig. 1
$V_A$  | [p.u.] | Voltage-regulator amplifier output | State 3 in Fig. 1
$x_F$  | [p.u.] | Rate feedback state                | State 4 in Fig. 1

#### Algebraic

Symbol          | Units  | Description   | Note
----------------|--------|---------------|------------------------
$e_V$           | [p.u.] | Voltage error |
$E_\mathrm{fd}$ | [p.u.] | Field voltage | Published through `efd`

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

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_F &= \dfrac{K_F}{T_F}(V_R - x_F)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_R + \text{antiwindup}\left(V_R, \dfrac{1}{T_\mathrm{A1}}(V_A - V_R);\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{V}_A + \dfrac{1}{T_A}(K_A e_V - V_A) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_F}(V_R - x_F)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + V_\mathrm{ref} + V_S - V_C - V_F \\
  0 &= -E_\mathrm{fd} + E_C\,\text{clamp}(V_R;\, E_\mathrm{fd}^{\min}, E_\mathrm{fd}^{\max})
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
  V_S &\leftarrow \text{stabilizer input signal or 0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  V_R &\leftarrow \text{clamp}^{-1}\left(\dfrac{E_\mathrm{fd}}{E_C};\, E_\mathrm{fd}^{\min}, E_\mathrm{fd}^{\max}\right) \\
  V_A &\leftarrow V_R \\
  e_V &\leftarrow \dfrac{V_A}{K_A} \\
  x_F &\leftarrow V_R \\
  V_C &\leftarrow E_C
\end{aligned}
```

Initialization rejects $V_R$ or $E_\mathrm{fd}$ outside its limits.

### Output Initialization

```math
\begin{aligned}
  V_\mathrm{ref} &\leftarrow e_V + V_C - V_S
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor | Units  | Description                        | Note
--------|--------|------------------------------------|----------------
`efd`   | [p.u.] | Field-voltage output               | $E_\mathrm{fd}$
`vr`    | [p.u.] | Voltage-regulator output           | $V_R$
`va`    | [p.u.] | Voltage-regulator amplifier output | $V_A$
