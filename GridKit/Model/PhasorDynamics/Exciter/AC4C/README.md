# AC4C

AC4C is the IEEE 421.5-2016 excitation-system model with a controlled rectifier
fed from an alternator, whose ceiling falls with field current, and selectable
limiter input locations.

## Notes

- `vscl` is the summation signal of the stator-current limiter; `vscluel` and
  `vscloel` are its take-over signals.
- The output limits act on $E_\mathrm{fd}$; state 1 is the regulator output
  ahead of them.

## Block Diagram

![AC4C exciter block diagram](../../../../../docs/Figures/PhasorDynamics/AC4C/diagram.png)

Figure 1: AC4C exciter model. Figure courtesy of the
[PowerWorld AC4C model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20AC4C.htm).

## Model Parameters

Symbol           | Units     | JSON    | Description                                 | Typical Value | Note
-----------------|-----------|---------|---------------------------------------------|---------------|---------------------------------------------
$I_\mathrm{oel}$ | [integer] | `OEL`   | Over-excitation limiter input location      | 1             | 0: ignored, 1: error sum, 2: low-value gate
$I_\mathrm{uel}$ | [integer] | `UEL`   | Under-excitation limiter input location     | 1             | 0: ignored, 1: error sum, 2: high-value gate
$I_\mathrm{scl}$ | [integer] | `SCL`   | Stator-current limiter input location       | 1             | 0: ignored, 1: error sum, 2: gates
$T_R$            | [s]       | `Tr`    | Voltage transducer time constant            | 0.0           |
$V_I^{\max}$     | [p.u.]    | `ViMax` | Maximum voltage error                       | 10.0          |
$V_I^{\min}$     | [p.u.]    | `ViMin` | Minimum voltage error                       | -10.0         |
$T_C$            | [s]       | `Tc`    | Lead-lag numerator time constant            | 1.0           |
$T_B$            | [s]       | `Tb`    | Lead-lag denominator time constant          | 10.0          |
$K_A$            | [p.u.]    | `Ka`    | Voltage-regulator gain                      | 200.0         |
$T_A$            | [s]       | `Ta`    | Voltage-regulator time constant             | 0.015         |
$V_R^{\max}$     | [p.u.]    | `Vrmax` | Maximum field voltage at zero field current | 5.64          |
$V_R^{\min}$     | [p.u.]    | `Vrmin` | Minimum field voltage                       | -4.53         |
$K_C$            | [p.u.]    | `Kc`    | Rectifier loading factor                    | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_B, T_A\} \\
  T_C, K_C &\ge 0 \\
  K_A &> 0 \\
  V_I^{\min} &< V_I^{\max} \\
  V_R^{\min} &< V_R^{\max} \\
  I_\mathrm{oel} &\in \{0, 1, 2\} \\
  I_\mathrm{uel} &\in \{0, 1, 2\} \\
  I_\mathrm{scl} &\in \{0, 1, 2\}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  s_{\mathrm{uel},k} &= \begin{cases} 1 & I_\mathrm{uel} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2\} \\
  s_{\mathrm{oel},k} &= \begin{cases} 1 & I_\mathrm{oel} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2\} \\
  s_{\mathrm{scl},k} &= \begin{cases} 1 & I_\mathrm{scl} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2\} \\
  s_\mathrm{uel} &= \begin{cases} 1 & \text{signal \texttt{vuel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  s_\mathrm{oel} &= \begin{cases} 1 & \text{signal \texttt{voel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  s_\mathrm{sclu} &= \begin{cases} 1 & \text{signal \texttt{vscluel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  s_\mathrm{sclo} &= \begin{cases} 1 & \text{signal \texttt{vscloel} attached} \\ 0 & \text{otherwise} \end{cases}
\end{aligned}
```

## Model Ports

Name      | Port   | Init  | Description
----------|--------|-------|---------------------------------------------------
`bus`     | Bus    | Known | Terminal bus voltage
`ifd`     | Input  | Known | Machine field current
`vref`    | Input  | Known | Voltage-control reference
`vs`      | Input  | Known | Stabilizer input signal
`vuel`    | Input  | Known | Under-excitation limiter input
`voel`    | Input  | Known | Over-excitation limiter input
`vscl`    | Input  | Known | Stator-current limiter summation input
`vscluel` | Input  | Known | Stator-current limiter under-excitation gate input
`vscloel` | Input  | Known | Stator-current limiter over-excitation gate input
`efd`     | Output | Known | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description               | Note
----------------|--------|---------------------------|------------------
$V_R$           | [p.u.] | Voltage-regulator output  | State 1 in Fig. 1
$V_C$           | [p.u.] | Filtered terminal voltage | State 2 in Fig. 1
$x_\mathrm{LL}$ | [p.u.] | Lead-lag state            | State 3 in Fig. 1

#### Algebraic

Symbol          | Units  | Description            | Note
----------------|--------|------------------------|------------------------
$V_I$           | [p.u.] | Limited voltage error  |
$V_\mathrm{HV}$ | [p.u.] | High-value gate output |
$E_\mathrm{fd}$ | [p.u.] | Field voltage          | Published through `efd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol            | Units  | Description                                        | Note
------------------|--------|----------------------------------------------------|----------------------
$V_r$             | [p.u.] | Terminal voltage, real component                   | Bus input
$V_i$             | [p.u.] | Terminal voltage, imaginary component              | Bus input
$I_\mathrm{fd}$   | [p.u.] | Machine field current                              | Signal port `ifd`
$V_\mathrm{ref}$  | [p.u.] | Voltage-control reference                          | Signal port `vref`
$V_S$             | [p.u.] | Stabilizer input signal                            | Signal port `vs`
$V_\mathrm{uel}$  | [p.u.] | Under-excitation limiter input                     | Signal port `vuel`
$V_\mathrm{oel}$  | [p.u.] | Over-excitation limiter input                      | Signal port `voel`
$V_\mathrm{scl}$  | [p.u.] | Stator-current limiter summation input             | Signal port `vscl`
$V_\mathrm{sclu}$ | [p.u.] | Stator-current limiter under-excitation gate input | Signal port `vscluel`
$V_\mathrm{sclo}$ | [p.u.] | Stator-current limiter over-excitation gate input  | Signal port `vscloel`

## Model Equations

Functions: [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  e_V &= V_\mathrm{ref} + V_S + s_{\mathrm{uel},1} V_\mathrm{uel} + s_{\mathrm{oel},1} V_\mathrm{oel} + s_{\mathrm{scl},1} V_\mathrm{scl} - V_C \\
  V_\mathrm{LL} &= \text{leadlag}(V_I, x_\mathrm{LL}; T_C, T_B) \\
  V_\mathrm{HG} &= V_\mathrm{LL} + s_\mathrm{uel} s_{\mathrm{uel},2}\left[\text{max}(V_\mathrm{LL}, V_\mathrm{uel}) - V_\mathrm{LL}\right] \\
  V_\mathrm{LG} &= V_\mathrm{HV} + s_\mathrm{oel} s_{\mathrm{oel},2}\left[\text{min}(V_\mathrm{HV}, V_\mathrm{oel}) - V_\mathrm{HV}\right] \\
  V_\mathrm{LV} &= V_\mathrm{LG} + s_\mathrm{sclo} s_{\mathrm{scl},2}\left[\text{min}(V_\mathrm{LG}, V_\mathrm{sclo}) - V_\mathrm{LG}\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_R + \dfrac{1}{T_A}(K_A V_\mathrm{LV} - V_R) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{x}_\mathrm{LL} + \dfrac{1}{T_B}(V_I - x_\mathrm{LL})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_I + \text{clamp}(e_V;\, V_I^{\min}, V_I^{\max}) \\
  0 &= -V_\mathrm{HV} + V_\mathrm{HG} + s_\mathrm{sclu} s_{\mathrm{scl},2}\left[\text{max}(V_\mathrm{HG}, V_\mathrm{sclu}) - V_\mathrm{HG}\right] \\
  0 &= -E_\mathrm{fd} + \text{clamp}(V_R;\, V_R^{\min}, V_R^{\max} - K_C I_\mathrm{fd})
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol            | Units  | JSON      | Description                                        | Default
------------------|--------|-----------|----------------------------------------------------|--------
$E_\mathrm{fd}$   | [p.u.] | `efd`     | Field-voltage output                               |
$I_\mathrm{fd}$   | [p.u.] | `ifd`     | Machine field current                              | 0.0
$V_S$             | [p.u.] | `vs`      | Stabilizer input signal                            | 0.0
$V_\mathrm{uel}$  | [p.u.] | `vuel`    | Under-excitation limiter input                     | 0.0
$V_\mathrm{oel}$  | [p.u.] | `voel`    | Over-excitation limiter input                      | 0.0
$V_\mathrm{scl}$  | [p.u.] | `vscl`    | Stator-current limiter summation input             | 0.0
$V_\mathrm{sclu}$ | [p.u.] | `vscluel` | Stator-current limiter under-excitation gate input | 0.0
$V_\mathrm{sclo}$ | [p.u.] | `vscloel` | Stator-current limiter over-excitation gate input  | 0.0
$V_\mathrm{ref}$  | [p.u.] | `vref`    | Voltage-control reference                          | 0.0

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
  V_C &\leftarrow E_C \\
  e_V &\leftarrow V_\mathrm{ref} + V_S + s_{\mathrm{uel},1} V_\mathrm{uel} + s_{\mathrm{oel},1} V_\mathrm{oel} + s_{\mathrm{scl},1} V_\mathrm{scl} - V_C \\
  V_I &\leftarrow \text{clamp}(e_V;\, V_I^{\min}, V_I^{\max}) \\
  x_\mathrm{LL} &\leftarrow V_I \\
  V_\mathrm{LL} &\leftarrow x_\mathrm{LL} \\
  V_\mathrm{HG} &\leftarrow V_\mathrm{LL} + s_\mathrm{uel} s_{\mathrm{uel},2}\left[\text{max}(V_\mathrm{LL}, V_\mathrm{uel}) - V_\mathrm{LL}\right] \\
  V_\mathrm{HV} &\leftarrow V_\mathrm{HG} + s_\mathrm{sclu} s_{\mathrm{scl},2}\left[\text{max}(V_\mathrm{HG}, V_\mathrm{sclu}) - V_\mathrm{HG}\right] \\
  V_\mathrm{LG} &\leftarrow V_\mathrm{HV} + s_\mathrm{oel} s_{\mathrm{oel},2}\left[\text{min}(V_\mathrm{HV}, V_\mathrm{oel}) - V_\mathrm{HV}\right] \\
  V_\mathrm{LV} &\leftarrow V_\mathrm{LG} + s_\mathrm{sclo} s_{\mathrm{scl},2}\left[\text{min}(V_\mathrm{LG}, V_\mathrm{sclo}) - V_\mathrm{LG}\right] \\
  V_R &\leftarrow K_A V_\mathrm{LV}
\end{aligned}
```

## Monitors

Monitor | Units  | Description              | Note
--------|--------|--------------------------|----------------
`efd`   | [p.u.] | Field-voltage output     | $E_\mathrm{fd}$
`vr`    | [p.u.] | Voltage-regulator output | $V_R$
`vi`    | [p.u.] | Limited voltage error    | $V_I$
