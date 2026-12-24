# ESST7B

ESST7B is the IEEE ST7B static excitation-system model with a proportional
regulator, a lagged output feedback that provides the integral action, and
selectable under- and over-excitation limiter input locations.

## Notes

- `Kia` of 1 gives integral action and zero steady-state error; the stationary
  gain is $K_{PA}/(1 - K_{IA})$ otherwise.
- $V_\mathrm{DROOP}$ of Fig. 1 is part of the voltage compensation and is not
  included.

## Block Diagram

![ESST7B exciter block diagram](../../../../../docs/Figures/PhasorDynamics/ESST7B/diagram.png)

Figure 1: ESST7B exciter model. Figure courtesy of the
[PowerWorld ESST7B model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20ESST7B%20and%20ST7B.htm).

## Model Parameters

Symbol           | Units     | JSON    | Description                                     | Typical Value | Note
-----------------|-----------|---------|-------------------------------------------------|---------------|----------------------------------------------------------------
$T_R$            | [s]       | `Tr`    | Voltage transducer time constant                | 0.0           |
$K_{PA}$         | [p.u.]    | `Kpa`   | Regulator proportional gain                     | 40.0          |
$K_{IA}$         | [p.u.]    | `Kia`   | Feedback gain                                   | 1.0           |
$T_{IA}$         | [s]       | `Tia`   | Feedback time constant                          | 3.0           |
$T_B$            | [s]       | `Tb`    | Lead-lag denominator time constant              | 1.0           |
$T_C$            | [s]       | `Tc`    | Lead-lag numerator time constant                | 1.0           |
$T_F$            | [s]       | `Tf`    | Input lead-lag denominator time constant        | 1.0           |
$T_G$            | [s]       | `Tg`    | Input lead-lag numerator time constant          | 1.0           |
$K_L$            | [p.u.]    | `Kl`    | Low-value gate feedback gain                    | 1.0           |
$K_H$            | [p.u.]    | `Kh`    | High-value gate feedback gain                   | 1.0           |
$V_R^{\max}$     | [p.u.]    | `Vrmax` | Maximum field voltage at rated terminal voltage | 5.0           |
$V_R^{\min}$     | [p.u.]    | `Vrmin` | Minimum field voltage at rated terminal voltage | -4.5          |
$V^{\max}$       | [p.u.]    | `Vmax`  | Maximum voltage reference signal                | 1.1           |
$V^{\min}$       | [p.u.]    | `Vmin`  | Minimum voltage reference signal                | 0.9           |
$I_\mathrm{uel}$ | [integer] | `UEL`   | Under-excitation limiter input location         | 1             | 0: ignored, 1: reference sum, 2: reference gate, 3: output gate
$I_\mathrm{oel}$ | [integer] | `OEL`   | Over-excitation limiter input location          | 1             | 0: ignored, 1: reference sum, 2: reference gate, 3: output gate
$T_S$            | [s]       | `Ts`    | Rectifier firing time constant                  | 0.01          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_{IA}, T_B, T_F, T_S\} \\
  K_{IA}, T_C, T_G, K_L, K_H &\ge 0 \\
  K_{PA} &> 0 \\
  V_R^{\min} &< V_R^{\max} \\
  V^{\min} &< V^{\max} \\
  I_\mathrm{uel} &\in \{0, 1, 2, 3\} \\
  I_\mathrm{oel} &\in \{0, 1, 2, 3\}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  s_{\mathrm{uel},k} &= \begin{cases} 1 & I_\mathrm{uel} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2, 3\} \\
  s_{\mathrm{oel},k} &= \begin{cases} 1 & I_\mathrm{oel} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2, 3\} \\
  s_\mathrm{uel} &= \begin{cases} 1 & \text{signal \texttt{vuel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  s_\mathrm{oel} &= \begin{cases} 1 & \text{signal \texttt{voel} attached} \\ 0 & \text{otherwise} \end{cases}
\end{aligned}
```

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|-------------------------------
`bus`  | Bus    | Known | Terminal bus voltage
`vref` | Input  | Known | Voltage-control reference
`vs`   | Input  | Known | Stabilizer input signal
`vuel` | Input  | Known | Under-excitation limiter input
`voel` | Input  | Known | Over-excitation limiter input
`vscl` | Input  | Known | Stator-current limiter input
`efd`  | Output | Known | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description               | Note
----------------|--------|---------------------------|-------------------------------------------
$E_\mathrm{fd}$ | [p.u.] | Field voltage             | State 1 in Fig. 1; published through `efd`
$V_C$           | [p.u.] | Filtered terminal voltage | State 2 in Fig. 1
$x_G$           | [p.u.] | Input lead-lag state      | State 3 in Fig. 1
$x_\mathrm{LL}$ | [p.u.] | Regulator lead-lag state  | State 4 in Fig. 1
$x_F$           | [p.u.] | Output feedback state     | State 5 in Fig. 1

#### Algebraic

Symbol          | Units  | Description                   | Note
----------------|--------|-------------------------------|-----
$V_\mathrm{RF}$ | [p.u.] | Limited reference signal      |
$V_\mathrm{PI}$ | [p.u.] | Regulator output              |
$V_R$           | [p.u.] | Limited field-voltage command |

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
$V_\mathrm{uel}$ | [p.u.] | Under-excitation limiter input        | Signal port `vuel`
$V_\mathrm{oel}$ | [p.u.] | Over-excitation limiter input         | Signal port `voel`
$V_\mathrm{scl}$ | [p.u.] | Stator-current limiter input          | Signal port `vscl`

## Model Equations

Functions: [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_\Sigma &= V_\mathrm{ref} + V_\mathrm{scl} + s_{\mathrm{uel},1} V_\mathrm{uel} + s_{\mathrm{oel},1} V_\mathrm{oel} \\
  V_\mathrm{LV1} &= V_\Sigma + s_\mathrm{oel} s_{\mathrm{oel},2}\left[\text{min}(V_\Sigma, V_\mathrm{oel}) - V_\Sigma\right] \\
  V_\mathrm{HV1} &= V_\mathrm{LV1} + s_\mathrm{uel} s_{\mathrm{uel},2}\left[\text{max}(V_\mathrm{LV1}, V_\mathrm{uel}) - V_\mathrm{LV1}\right] \\
  V_P &= K_{PA}\left[V_\mathrm{RF} + V_S - \text{leadlag}(V_C, x_G; T_G, T_F)\right] \\
  V_\mathrm{HV} &= \text{max}(V_P, E_C V_R^{\min} - K_H x_F) \\
  V_\mathrm{LV} &= \text{min}(V_\mathrm{HV}, E_C V_R^{\max} - K_L x_F) \\
  V_\mathrm{LV2} &= V_\mathrm{PI} + s_\mathrm{oel} s_{\mathrm{oel},3}\left[\text{min}(V_\mathrm{PI}, V_\mathrm{oel}) - V_\mathrm{PI}\right] \\
  V_\mathrm{HV2} &= V_\mathrm{LV2} + s_\mathrm{uel} s_{\mathrm{uel},3}\left[\text{max}(V_\mathrm{LV2}, V_\mathrm{uel}) - V_\mathrm{LV2}\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{E}_\mathrm{fd} + \dfrac{1}{T_S}(V_R - E_\mathrm{fd}) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{x}_G + \dfrac{1}{T_F}(V_C - x_G) \\
  0 &= -\dot{x}_\mathrm{LL} + \dfrac{1}{T_B}(V_\mathrm{LV} - x_\mathrm{LL}) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_{IA}}(K_{IA} V_R - x_F)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_\mathrm{RF} + \text{clamp}(V_\mathrm{HV1};\, V^{\min}, V^{\max}) \\
  0 &= -V_\mathrm{PI} + \text{leadlag}(V_\mathrm{LV}, x_\mathrm{LL}; T_C, T_B) + x_F \\
  0 &= -V_R + \text{clamp}(V_\mathrm{HV2};\, E_C V_R^{\min}, E_C V_R^{\max})
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol           | Units  | JSON   | Description                    | Default
-----------------|--------|--------|--------------------------------|--------
$E_\mathrm{fd}$  | [p.u.] | `efd`  | Field-voltage output           |
$V_S$            | [p.u.] | `vs`   | Stabilizer input signal        | 0.0
$V_\mathrm{uel}$ | [p.u.] | `vuel` | Under-excitation limiter input | 0.0
$V_\mathrm{oel}$ | [p.u.] | `voel` | Over-excitation limiter input  | 0.0
$V_\mathrm{scl}$ | [p.u.] | `vscl` | Stator-current limiter input   | 0.0
$V_\mathrm{ref}$ | [p.u.] | `vref` | Voltage-control reference      | 0.0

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
  x_G &\leftarrow V_C \\
  V_\Sigma &\leftarrow V_\mathrm{ref} + V_\mathrm{scl} + s_{\mathrm{uel},1} V_\mathrm{uel} + s_{\mathrm{oel},1} V_\mathrm{oel} \\
  V_\mathrm{LV1} &\leftarrow V_\Sigma + s_\mathrm{oel} s_{\mathrm{oel},2}\left[\text{min}(V_\Sigma, V_\mathrm{oel}) - V_\Sigma\right] \\
  V_\mathrm{HV1} &\leftarrow V_\mathrm{LV1} + s_\mathrm{uel} s_{\mathrm{uel},2}\left[\text{max}(V_\mathrm{LV1}, V_\mathrm{uel}) - V_\mathrm{LV1}\right] \\
  V_\mathrm{RF} &\leftarrow \text{clamp}(V_\mathrm{HV1};\, V^{\min}, V^{\max}) \\
  V_R &\leftarrow E_\mathrm{fd} \\
  V_P &\leftarrow K_{PA}\left[V_\mathrm{RF} + V_S - x_G\right] \\
  x_F &\leftarrow K_{IA} V_R \\
  V_\mathrm{HV} &\leftarrow \text{max}(V_P, E_C V_R^{\min} - K_H x_F) \\
  V_\mathrm{LV} &\leftarrow \text{min}(V_\mathrm{HV}, E_C V_R^{\max} - K_L x_F) \\
  x_\mathrm{LL} &\leftarrow V_\mathrm{LV} \\
  V_\mathrm{PI} &\leftarrow x_\mathrm{LL} + x_F
\end{aligned}
```

## Monitors

Monitor | Units  | Description                   | Note
--------|--------|-------------------------------|----------------
`efd`   | [p.u.] | Field-voltage output          | $E_\mathrm{fd}$
`vrf`   | [p.u.] | Limited reference signal      | $V_\mathrm{RF}$
`vpi`   | [p.u.] | Regulator output              | $V_\mathrm{PI}$
`vr`    | [p.u.] | Limited field-voltage command | $V_R$
