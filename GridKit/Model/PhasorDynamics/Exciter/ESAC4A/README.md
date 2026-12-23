# ESAC4A

ESAC4A is the IEEE AC4A excitation-system model with an alternator supplying a
controlled rectifier.

## Notes

- PSS/E limits $V_R$ without windup; this model applies the separate output
  limiter of Fig. 1.

## Block Diagram

![ESAC4A exciter block diagram](../../../../../docs/Figures/PhasorDynamics/ESAC4A/diagram.png)

Figure 1: ESAC4A exciter model. Figure courtesy of the
[PowerWorld ESAC4A model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20ESAC4A.htm).

## Model Parameters

Symbol       | Units  | JSON    | Description                                 | Typical Value | Note
-------------|--------|---------|---------------------------------------------|---------------|-----
$T_R$        | [s]    | `Tr`    | Voltage transducer time constant            | 0.0           |
$V_I^{\max}$ | [p.u.] | `ViMax` | Maximum voltage error                       | 10.0          |
$V_I^{\min}$ | [p.u.] | `ViMin` | Minimum voltage error                       | -10.0         |
$T_C$        | [s]    | `Tc`    | Lead-lag numerator time constant            | 1.0           |
$T_B$        | [s]    | `Tb`    | Lead-lag denominator time constant          | 10.0          |
$K_A$        | [p.u.] | `Ka`    | Voltage-regulator gain                      | 200.0         |
$T_A$        | [s]    | `Ta`    | Voltage-regulator time constant             | 0.015         |
$V_R^{\max}$ | [p.u.] | `Vrmax` | Maximum field voltage at zero field current | 5.64          |
$V_R^{\min}$ | [p.u.] | `Vrmin` | Minimum field voltage                       | -4.53         |
$K_C$        | [p.u.] | `Kc`    | Rectifier loading factor                    | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_B, T_A\} \\
  T_C, K_C &\ge 0 \\
  K_A &> 0 \\
  V_I^{\min} &< V_I^{\max} \\
  V_R^{\min} &< V_R^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  s_\mathrm{uel} &= \begin{cases} 1 & \text{signal \texttt{vuel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  s_\mathrm{oel} &= \begin{cases} 1 & \text{signal \texttt{voel} attached} \\ 0 & \text{otherwise} \end{cases}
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
`efd`  | Output | Known   | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description               | Note
----------------|--------|---------------------------|------------------
$V_R$           | [p.u.] | Voltage-regulator output  | State 1 in Fig. 1
$V_C$           | [p.u.] | Filtered terminal voltage | State 2 in Fig. 1
$x_\mathrm{LL}$ | [p.u.] | Lead-lag state            | State 3 in Fig. 1

#### Algebraic

Symbol          | Units  | Description           | Note
----------------|--------|-----------------------|------------------------
$V_I$           | [p.u.] | Limited voltage error |
$E_\mathrm{fd}$ | [p.u.] | Field voltage         | Published through `efd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                           | Note
-----------------|--------|---------------------------------------|-------------------
$V_r$            | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$            | [p.u.] | Terminal voltage, imaginary component | Bus input
$I_\mathrm{fd}$  | [p.u.] | Machine field current                 | Signal port `ifd`
$V_\mathrm{ref}$ | [p.u.] | Voltage-control reference             | Signal port `vref`
$V_S$            | [p.u.] | Stabilizer input signal               | Signal port `vs`
$V_\mathrm{uel}$ | [p.u.] | Under-excitation limiter input        | Signal port `vuel`
$V_\mathrm{oel}$ | [p.u.] | Over-excitation limiter input         | Signal port `voel`

## Model Equations

Functions: [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag), [`max`](../../../../CommonMath.md#maximum).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_\mathrm{LL} &= \text{leadlag}(V_I, x_\mathrm{LL}; T_C, T_B) \\
  V_\mathrm{HV} &= V_\mathrm{LL} + s_\mathrm{uel}\left[\text{max}(V_\mathrm{LL}, V_\mathrm{uel}) - V_\mathrm{LL}\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_R + \dfrac{1}{T_A}(K_A V_\mathrm{HV} - V_R) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{x}_\mathrm{LL} + \dfrac{1}{T_B}(V_I - x_\mathrm{LL})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_I + \text{clamp}(V_\mathrm{ref} + V_S + s_\mathrm{oel} V_\mathrm{oel} - V_C;\, V_I^{\min}, V_I^{\max}) \\
  0 &= -E_\mathrm{fd} + \text{clamp}(V_R;\, V_R^{\min}, V_R^{\max} - K_C I_\mathrm{fd})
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
  I_\mathrm{fd} &\leftarrow \text{machine field current or 0} \\
  V_S &\leftarrow \text{stabilizer input signal or 0} \\
  V_\mathrm{uel} &\leftarrow \text{under-excitation limiter input} \\
  V_\mathrm{oel} &\leftarrow \text{over-excitation limiter input}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  E_\mathrm{fd}^{\max} &\leftarrow V_R^{\max} - K_C I_\mathrm{fd} \\
  V_R &\leftarrow \text{clamp}^{-1}(E_\mathrm{fd};\, V_R^{\min}, E_\mathrm{fd}^{\max}) \\
  V_I &\leftarrow \text{gate input giving } \dfrac{V_R}{K_A} \\
  x_\mathrm{LL} &\leftarrow V_I \\
  e_V &\leftarrow \text{clamp}^{-1}(V_I;\, V_I^{\min}, V_I^{\max}) \\
  V_C &\leftarrow E_C
\end{aligned}
```

Initialization rejects $E_\mathrm{fd}$ or $V_I$ outside its limits and an
active limiter gate.

### Output Initialization

```math
\begin{aligned}
  V_\mathrm{ref} &\leftarrow e_V + V_C - V_S - s_\mathrm{oel} V_\mathrm{oel}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor | Units  | Description              | Note
--------|--------|--------------------------|----------------
`efd`   | [p.u.] | Field-voltage output     | $E_\mathrm{fd}$
`vr`    | [p.u.] | Voltage-regulator output | $V_R$
`vi`    | [p.u.] | Limited voltage error    | $V_I$
