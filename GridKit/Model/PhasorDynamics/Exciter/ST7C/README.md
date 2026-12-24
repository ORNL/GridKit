# ST7C

ST7C is the IEEE 421.5-2016 potential-source static excitation-system model
with a proportional regulator, a lagged field-voltage feedback that provides
the integral action, and selectable limiter input locations.

## Notes

- `Kia` of 1 gives integral action and zero steady-state error; the stationary
  gain is $K_\mathrm{PA}/(1 - K_\mathrm{IA})$ otherwise.
- Limiter signals at the summing junction are added to the reference, so an
  over-excitation limiter must supply a negative signal there.
- `vscl` is the summation signal of the stator-current limiter; `vscluel` and
  `vscloel` are its take-over signals.
- `SCL` selects the stator-current limiter location drawn in Fig. 1; the
  PowerWorld parameter list has no name for it.

## Block Diagram

![ST7C exciter block diagram](../../../../../docs/Figures/PhasorDynamics/ST7C/diagram.png)

Figure 1: ST7C exciter model. Figure courtesy of the
[PowerWorld ST7C model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20ST7C.htm).

## Model Parameters

Symbol           | Units     | JSON    | Description                                     | Typical Value | Note
-----------------|-----------|---------|-------------------------------------------------|---------------|------------------------------------------------------------------------------------------
$I_\mathrm{oel}$ | [integer] | `OEL`   | Over-excitation limiter input location          | 1             | 0: ignored, 1: reference sum, 2: gates at the reference, 3: gates at the regulator output
$I_\mathrm{uel}$ | [integer] | `UEL`   | Under-excitation limiter input location         | 1             | 0: ignored, 1: reference sum, 2: gates at the reference, 3: gates at the regulator output
$I_\mathrm{scl}$ | [integer] | `SCL`   | Stator-current limiter input location           | 1             | 0: ignored, 1: reference sum, 2: gates at the reference, 3: gates at the regulator output
$T_R$            | [s]       | `Tr`    | Voltage transducer time constant                | 0.0           |
$T_G$            | [s]       | `Tg`    | Input lead-lag numerator time constant          | 1.0           |
$T_F$            | [s]       | `Tf`    | Input lead-lag denominator time constant        | 1.0           |
$V^{\max}$       | [p.u.]    | `Vmax`  | Maximum voltage reference signal                | 1.1           |
$V^{\min}$       | [p.u.]    | `Vmin`  | Minimum voltage reference signal                | 0.9           |
$K_\mathrm{PA}$  | [p.u.]    | `Kpa`   | Regulator proportional gain                     | 40.0          |
$V_R^{\max}$     | [p.u.]    | `Vrmax` | Maximum field voltage at rated terminal voltage | 5.0           |
$V_R^{\min}$     | [p.u.]    | `Vrmin` | Minimum field voltage at rated terminal voltage | -4.5          |
$K_H$            | [p.u.]    | `Kh`    | High-value gate feedback gain                   | 1.0           |
$K_L$            | [p.u.]    | `Kl`    | Low-value gate feedback gain                    | 1.0           |
$T_C$            | [s]       | `Tc`    | Lead-lag numerator time constant                | 1.0           |
$T_B$            | [s]       | `Tb`    | Lead-lag denominator time constant              | 1.0           |
$K_\mathrm{IA}$  | [p.u.]    | `Kia`   | Feedback gain                                   | 1.0           |
$T_\mathrm{IA}$  | [s]       | `Tia`   | Feedback time constant                          | 3.0           |
$T_A$            | [s]       | `Ta`    | Rectifier firing time constant                  | 0.01          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_F, T_B, T_\mathrm{IA}, T_A\} \\
  T_G, K_H, K_L, T_C, K_\mathrm{IA} &\ge 0 \\
  I_\mathrm{oel} &\in \{0, 1, 2, 3\} \\
  I_\mathrm{uel} &\in \{0, 1, 2, 3\} \\
  I_\mathrm{scl} &\in \{0, 1, 2, 3\} \\
  K_\mathrm{PA} &> 0 \\
  V^{\min} &< V^{\max} \\
  V_R^{\min} &< V_R^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  s_{\mathrm{oel},k} &= \begin{cases} 1 & I_\mathrm{oel} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2, 3\} \\
  s_{\mathrm{uel},k} &= \begin{cases} 1 & I_\mathrm{uel} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2, 3\} \\
  s_{\mathrm{scl},k} &= \begin{cases} 1 & I_\mathrm{scl} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2, 3\} \\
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

Symbol          | Units  | Description                  | Note
----------------|--------|------------------------------|------------------
$x_E$           | [p.u.] | Field-voltage state          | State 1 in Fig. 1
$V_C$           | [p.u.] | Filtered terminal voltage    | State 2 in Fig. 1
$x_G$           | [p.u.] | Input lead-lag state         | State 3 in Fig. 1
$x_\mathrm{LL}$ | [p.u.] | Regulator lead-lag state     | State 4 in Fig. 1
$x_F$           | [p.u.] | Field-voltage feedback state | State 5 in Fig. 1

#### Algebraic

Symbol           | Units  | Description              | Note
-----------------|--------|--------------------------|------------------------
$V_\mathrm{HV2}$ | [p.u.] | High-value gate output   |
$V_\mathrm{FB}$  | [p.u.] | Limited reference signal |
$V_\mathrm{PI}$  | [p.u.] | Regulator output         |
$V_\mathrm{HV3}$ | [p.u.] | High-value gate output   |
$E_\mathrm{fd}$  | [p.u.] | Field voltage            | Published through `efd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol            | Units  | Description                                        | Note
------------------|--------|----------------------------------------------------|----------------------
$V_r$             | [p.u.] | Terminal voltage, real component                   | Bus input
$V_i$             | [p.u.] | Terminal voltage, imaginary component              | Bus input
$V_\mathrm{ref}$  | [p.u.] | Voltage-control reference                          | Signal port `vref`
$V_S$             | [p.u.] | Stabilizer input signal                            | Signal port `vs`
$V_\mathrm{uel}$  | [p.u.] | Under-excitation limiter input                     | Signal port `vuel`
$V_\mathrm{oel}$  | [p.u.] | Over-excitation limiter input                      | Signal port `voel`
$V_\mathrm{scl}$  | [p.u.] | Stator-current limiter summation input             | Signal port `vscl`
$V_\mathrm{sclu}$ | [p.u.] | Stator-current limiter under-excitation gate input | Signal port `vscluel`
$V_\mathrm{sclo}$ | [p.u.] | Stator-current limiter over-excitation gate input  | Signal port `vscloel`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_\Sigma &= V_\mathrm{ref} + s_{\mathrm{uel},1} V_\mathrm{uel} + s_{\mathrm{oel},1} V_\mathrm{oel} + s_{\mathrm{scl},1} V_\mathrm{scl} \\
  V_\mathrm{H2} &= V_\Sigma + s_\mathrm{uel} s_{\mathrm{uel},2}\left[\dfrac{1}{K_\mathrm{PA}}\text{max}(K_\mathrm{PA} V_\Sigma, K_\mathrm{PA} V_\mathrm{uel}) - V_\Sigma\right] \\
  V_\mathrm{L2} &= V_\mathrm{HV2} + s_\mathrm{oel} s_{\mathrm{oel},2}\left[\dfrac{1}{K_\mathrm{PA}}\text{min}(K_\mathrm{PA} V_\mathrm{HV2}, K_\mathrm{PA} V_\mathrm{oel}) - V_\mathrm{HV2}\right] \\
  V_\mathrm{LV2} &= V_\mathrm{L2} + s_\mathrm{sclo} s_{\mathrm{scl},2}\left[\dfrac{1}{K_\mathrm{PA}}\text{min}(K_\mathrm{PA} V_\mathrm{L2}, K_\mathrm{PA} V_\mathrm{sclo}) - V_\mathrm{L2}\right] \\
  V_P &= K_\mathrm{PA}\left[V_\mathrm{FB} + V_S - \text{leadlag}(V_C, x_G; T_G, T_F)\right] \\
  V_\mathrm{HV} &= \text{max}(V_P, E_C V_R^{\min} - K_H x_F) \\
  V_\mathrm{LV} &= \text{min}(V_\mathrm{HV}, E_C V_R^{\max} - K_L x_F) \\
  V_\mathrm{H3} &= V_\mathrm{PI} + s_\mathrm{uel} s_{\mathrm{uel},3}\left[\text{max}(V_\mathrm{PI}, V_\mathrm{uel}) - V_\mathrm{PI}\right] \\
  V_\mathrm{L3} &= V_\mathrm{HV3} + s_\mathrm{oel} s_{\mathrm{oel},3}\left[\text{min}(V_\mathrm{HV3}, V_\mathrm{oel}) - V_\mathrm{HV3}\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_E + \text{antiwindup}\left(x_E, \dfrac{1}{T_A}\left\{V_\mathrm{L3} + s_\mathrm{sclo} s_{\mathrm{scl},3}\left[\text{min}(V_\mathrm{L3}, V_\mathrm{sclo}) - V_\mathrm{L3}\right] - x_E\right\};\, E_C V_R^{\min}, E_C V_R^{\max}\right) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{x}_G + \dfrac{1}{T_F}(V_C - x_G) \\
  0 &= -\dot{x}_\mathrm{LL} + \dfrac{1}{T_B}(V_\mathrm{LV} - x_\mathrm{LL}) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_\mathrm{IA}}(K_\mathrm{IA} E_\mathrm{fd} - x_F)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_\mathrm{HV2} + V_\mathrm{H2} + s_\mathrm{sclu} s_{\mathrm{scl},2}\left[\dfrac{1}{K_\mathrm{PA}}\text{max}(K_\mathrm{PA} V_\mathrm{H2}, K_\mathrm{PA} V_\mathrm{sclu}) - V_\mathrm{H2}\right] \\
  0 &= -V_\mathrm{FB} + \text{clamp}(V_\mathrm{LV2};\, V^{\min}, V^{\max}) \\
  0 &= -V_\mathrm{PI} + \text{leadlag}(V_\mathrm{LV}, x_\mathrm{LL}; T_C, T_B) + x_F \\
  0 &= -V_\mathrm{HV3} + V_\mathrm{H3} + s_\mathrm{sclu} s_{\mathrm{scl},3}\left[\text{max}(V_\mathrm{H3}, V_\mathrm{sclu}) - V_\mathrm{H3}\right] \\
  0 &= -E_\mathrm{fd} + \text{clamp}(x_E;\, E_C V_R^{\min}, E_C V_R^{\max})
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol            | Units  | JSON      | Description                                        | Default
------------------|--------|-----------|----------------------------------------------------|--------
$E_\mathrm{fd}$   | [p.u.] | `efd`     | Field-voltage output                               |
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
  V_\Sigma &\leftarrow V_\mathrm{ref} + s_{\mathrm{uel},1} V_\mathrm{uel} + s_{\mathrm{oel},1} V_\mathrm{oel} + s_{\mathrm{scl},1} V_\mathrm{scl} \\
  V_\mathrm{H2} &\leftarrow V_\Sigma + s_\mathrm{uel} s_{\mathrm{uel},2}\left[\dfrac{1}{K_\mathrm{PA}}\text{max}(K_\mathrm{PA} V_\Sigma, K_\mathrm{PA} V_\mathrm{uel}) - V_\Sigma\right] \\
  V_\mathrm{HV2} &\leftarrow V_\mathrm{H2} + s_\mathrm{sclu} s_{\mathrm{scl},2}\left[\dfrac{1}{K_\mathrm{PA}}\text{max}(K_\mathrm{PA} V_\mathrm{H2}, K_\mathrm{PA} V_\mathrm{sclu}) - V_\mathrm{H2}\right] \\
  V_\mathrm{L2} &\leftarrow V_\mathrm{HV2} + s_\mathrm{oel} s_{\mathrm{oel},2}\left[\dfrac{1}{K_\mathrm{PA}}\text{min}(K_\mathrm{PA} V_\mathrm{HV2}, K_\mathrm{PA} V_\mathrm{oel}) - V_\mathrm{HV2}\right] \\
  V_\mathrm{LV2} &\leftarrow V_\mathrm{L2} + s_\mathrm{sclo} s_{\mathrm{scl},2}\left[\dfrac{1}{K_\mathrm{PA}}\text{min}(K_\mathrm{PA} V_\mathrm{L2}, K_\mathrm{PA} V_\mathrm{sclo}) - V_\mathrm{L2}\right] \\
  V_\mathrm{FB} &\leftarrow \text{clamp}(V_\mathrm{LV2};\, V^{\min}, V^{\max}) \\
  x_G &\leftarrow V_C \\
  V_P &\leftarrow K_\mathrm{PA}\left[V_\mathrm{FB} + V_S - x_G\right] \\
  x_F &\leftarrow K_\mathrm{IA} E_\mathrm{fd} \\
  V_\mathrm{HV} &\leftarrow \text{max}(V_P, E_C V_R^{\min} - K_H x_F) \\
  V_\mathrm{LV} &\leftarrow \text{min}(V_\mathrm{HV}, E_C V_R^{\max} - K_L x_F) \\
  x_\mathrm{LL} &\leftarrow V_\mathrm{LV} \\
  V_\mathrm{PI} &\leftarrow x_\mathrm{LL} + x_F \\
  V_\mathrm{H3} &\leftarrow V_\mathrm{PI} + s_\mathrm{uel} s_{\mathrm{uel},3}\left[\text{max}(V_\mathrm{PI}, V_\mathrm{uel}) - V_\mathrm{PI}\right] \\
  V_\mathrm{HV3} &\leftarrow V_\mathrm{H3} + s_\mathrm{sclu} s_{\mathrm{scl},3}\left[\text{max}(V_\mathrm{H3}, V_\mathrm{sclu}) - V_\mathrm{H3}\right] \\
  V_\mathrm{L3} &\leftarrow V_\mathrm{HV3} + s_\mathrm{oel} s_{\mathrm{oel},3}\left[\text{min}(V_\mathrm{HV3}, V_\mathrm{oel}) - V_\mathrm{HV3}\right] \\
  x_E &\leftarrow \min\left(\max\left(V_\mathrm{L3} + s_\mathrm{sclo} s_{\mathrm{scl},3}\left[\text{min}(V_\mathrm{L3}, V_\mathrm{sclo}) - V_\mathrm{L3}\right], E_C V_R^{\min}\right), E_C V_R^{\max}\right)
\end{aligned}
```

A limited state starts within its limits.

## Monitors

Monitor | Units  | Description              | Note
--------|--------|--------------------------|----------------
`efd`   | [p.u.] | Field-voltage output     | $E_\mathrm{fd}$
`vfb`   | [p.u.] | Limited reference signal | $V_\mathrm{FB}$
`vpi`   | [p.u.] | Regulator output         | $V_\mathrm{PI}$
