# ST1C

ST1C is the IEEE 421.5-2016 static excitation-system model with a controlled
rectifier fed from the generator terminals, transient gain reduction, a
field-current limiter, and selectable limiter and stabilizer input locations.

## Notes

- Limiter signals at the summing junction are added to the voltage error, so an
  over-excitation limiter must supply a negative signal there.
- `vscl` is the summation signal of the stator-current limiter; `vscluel` and
  `vscloel` are its take-over signals.
- `SCL` selects the stator-current limiter location drawn in Fig. 1; the
  PowerWorld parameter list has no name for it.
- The rate feedback reads the gate output $V_\mathrm{LV3}$, ahead of the
  field-voltage limits.

## Block Diagram

![ST1C exciter block diagram](../../../../../docs/Figures/PhasorDynamics/ST1C/diagram.png)

Figure 1: ST1C exciter model. Figure courtesy of the
[PowerWorld ST1C model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20ST1C.htm).

## Model Parameters

Symbol           | Units     | JSON    | Description                                     | Typical Value | Note
-----------------|-----------|---------|-------------------------------------------------|---------------|------------------------------------------------------------------------------------------------
$I_\mathrm{oel}$ | [integer] | `OEL`   | Over-excitation limiter input location          | 1             | 0: ignored, 1: voltage error, 2: gates at the regulator input, 3: gates at the regulator output
$I_\mathrm{uel}$ | [integer] | `UEL`   | Under-excitation limiter input location         | 1             | 0: ignored, 1: voltage error, 2: gates at the regulator input, 3: gates at the regulator output
$I_\mathrm{scl}$ | [integer] | `SCL`   | Stator-current limiter input location           | 1             | 0: ignored, 1: voltage error, 2: gates at the regulator input, 3: gates at the regulator output
$I_\mathrm{vos}$ | [integer] | `VOS`   | Stabilizer input location                       | 1             | 0: ignored, 1: voltage error, 2: regulator output
$T_R$            | [s]       | `Tr`    | Voltage transducer time constant                | 0.01          |
$V_I^{\max}$     | [p.u.]    | `ViMax` | Maximum voltage error                           | 99.0          |
$V_I^{\min}$     | [p.u.]    | `ViMin` | Minimum voltage error                           | -99.0         |
$T_C$            | [s]       | `Tc`    | First lead-lag numerator time constant          | 1.0           |
$T_B$            | [s]       | `Tb`    | First lead-lag denominator time constant        | 1.0           |
$T_{C1}$         | [s]       | `Tc1`   | Second lead-lag numerator time constant         | 0.0           |
$T_{B1}$         | [s]       | `Tb1`   | Second lead-lag denominator time constant       | 0.0           |
$K_A$            | [p.u.]    | `Ka`    | Voltage-regulator gain                          | 210.0         |
$T_A$            | [s]       | `Ta`    | Voltage-regulator time constant                 | 0.01          |
$V_A^{\max}$     | [p.u.]    | `VaMax` | Maximum voltage-regulator output                | 99.0          |
$V_A^{\min}$     | [p.u.]    | `VaMin` | Minimum voltage-regulator output                | -99.0         |
$V_R^{\max}$     | [p.u.]    | `Vrmax` | Maximum field voltage at rated terminal voltage | 6.43          |
$V_R^{\min}$     | [p.u.]    | `Vrmin` | Minimum field voltage at rated terminal voltage | -6.0          |
$K_C$            | [p.u.]    | `Kc`    | Rectifier loading factor                        | 0.038         |
$K_F$            | [p.u.]    | `Kf`    | Rate feedback gain                              | 0.0           |
$T_F$            | [s]       | `Tf`    | Rate feedback time constant                     | 1.0           |
$K_\mathrm{LR}$  | [p.u.]    | `Klr`   | Field-current limiter gain                      | 4.54          |
$I_\mathrm{LR}$  | [p.u.]    | `Ilr`   | Field-current limit                             | 4.4           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_B, T_{B1}, T_A, T_F\} \\
  T_C, T_{C1}, K_C, K_\mathrm{LR} &\ge 0 \\
  I_\mathrm{oel} &\in \{0, 1, 2, 3\} \\
  I_\mathrm{uel} &\in \{0, 1, 2, 3\} \\
  I_\mathrm{scl} &\in \{0, 1, 2, 3\} \\
  I_\mathrm{vos} &\in \{0, 1, 2\} \\
  K_A &> 0 \\
  V_I^{\min} &< V_I^{\max} \\
  V_A^{\min} &< V_A^{\max} \\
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
  s_{\mathrm{vos},k} &= \begin{cases} 1 & I_\mathrm{vos} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2\} \\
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

Symbol           | Units  | Description               | Note
-----------------|--------|---------------------------|------------------
$V_A$            | [p.u.] | Voltage-regulator output  | State 1 in Fig. 1
$V_C$            | [p.u.] | Filtered terminal voltage | State 2 in Fig. 1
$x_\mathrm{LL}$  | [p.u.] | First lead-lag state      | State 3 in Fig. 1
$x_\mathrm{LL1}$ | [p.u.] | Second lead-lag state     | State 4 in Fig. 1
$x_F$            | [p.u.] | Rate feedback state       | State 5 in Fig. 1

#### Algebraic

Symbol           | Units  | Description            | Note
-----------------|--------|------------------------|------------------------
$V_I$            | [p.u.] | Limited voltage error  |
$V_\mathrm{HV2}$ | [p.u.] | High-value gate output |
$V_\mathrm{LV2}$ | [p.u.] | Low-value gate output  |
$V_\mathrm{HV3}$ | [p.u.] | High-value gate output |
$V_\mathrm{LV3}$ | [p.u.] | Low-value gate output  |
$E_\mathrm{fd}$  | [p.u.] | Field voltage          | Published through `efd`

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

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum), [`ramp`](../../../../CommonMath.md#ramp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_F &= \dfrac{K_F}{T_F}(V_\mathrm{LV3} - x_F) \\
  V_\mathrm{H2} &= V_I + s_\mathrm{uel} s_{\mathrm{uel},2}\left[\dfrac{1}{K_A}\text{max}(K_A V_I, K_A V_\mathrm{uel}) - V_I\right] \\
  V_\mathrm{L2} &= V_\mathrm{HV2} + s_\mathrm{oel} s_{\mathrm{oel},2}\left[\dfrac{1}{K_A}\text{min}(K_A V_\mathrm{HV2}, K_A V_\mathrm{oel}) - V_\mathrm{HV2}\right] \\
  V_\mathrm{LL} &= \text{leadlag}(V_\mathrm{LV2}, x_\mathrm{LL}; T_C, T_B) \\
  V_\Sigma &= V_A + s_{\mathrm{vos},2} V_S - K_\mathrm{LR}\,\text{ramp}(I_\mathrm{fd} - I_\mathrm{LR}) \\
  V_\mathrm{H3} &= V_\Sigma + s_\mathrm{uel} s_{\mathrm{uel},3}\left[\text{max}(V_\Sigma, V_\mathrm{uel}) - V_\Sigma\right] \\
  V_\mathrm{L3} &= V_\mathrm{HV3} + s_\mathrm{oel} s_{\mathrm{oel},3}\left[\text{min}(V_\mathrm{HV3}, V_\mathrm{oel}) - V_\mathrm{HV3}\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_A + \text{antiwindup}\left(V_A, \dfrac{1}{T_A}\left[K_A\,\text{leadlag}(V_\mathrm{LL}, x_\mathrm{LL1}; T_{C1}, T_{B1}) - V_A\right];\, V_A^{\min}, V_A^{\max}\right) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{x}_\mathrm{LL} + \dfrac{1}{T_B}(V_\mathrm{LV2} - x_\mathrm{LL}) \\
  0 &= -\dot{x}_\mathrm{LL1} + \dfrac{1}{T_{B1}}(V_\mathrm{LL} - x_\mathrm{LL1}) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_F}(V_\mathrm{LV3} - x_F)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_I + \text{clamp}(V_\mathrm{ref} + s_{\mathrm{vos},1} V_S + s_{\mathrm{uel},1} V_\mathrm{uel} + s_{\mathrm{oel},1} V_\mathrm{oel} + s_{\mathrm{scl},1} V_\mathrm{scl} - V_C - V_F;\, V_I^{\min}, V_I^{\max}) \\
  0 &= -V_\mathrm{HV2} + V_\mathrm{H2} + s_\mathrm{sclu} s_{\mathrm{scl},2}\left[\dfrac{1}{K_A}\text{max}(K_A V_\mathrm{H2}, K_A V_\mathrm{sclu}) - V_\mathrm{H2}\right] \\
  0 &= -V_\mathrm{LV2} + V_\mathrm{L2} + s_\mathrm{sclo} s_{\mathrm{scl},2}\left[\dfrac{1}{K_A}\text{min}(K_A V_\mathrm{L2}, K_A V_\mathrm{sclo}) - V_\mathrm{L2}\right] \\
  0 &= -V_\mathrm{HV3} + V_\mathrm{H3} + s_\mathrm{sclu} s_{\mathrm{scl},3}\left[\text{max}(V_\mathrm{H3}, V_\mathrm{sclu}) - V_\mathrm{H3}\right] \\
  0 &= -V_\mathrm{LV3} + V_\mathrm{L3} + s_\mathrm{sclo} s_{\mathrm{scl},3}\left[\text{min}(V_\mathrm{L3}, V_\mathrm{sclo}) - V_\mathrm{L3}\right] \\
  0 &= -E_\mathrm{fd} + \text{max}\left(\text{min}(V_\mathrm{LV3}, E_C V_R^{\max} - K_C I_\mathrm{fd}), E_C V_R^{\min}\right)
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
  V_\mathrm{LV3} &\leftarrow E_\mathrm{fd} \\
  x_F &\leftarrow V_\mathrm{LV3} \\
  V_F &\leftarrow 0 \\
  V_I &\leftarrow \text{clamp}(V_\mathrm{ref} + s_{\mathrm{vos},1} V_S + s_{\mathrm{uel},1} V_\mathrm{uel} + s_{\mathrm{oel},1} V_\mathrm{oel} + s_{\mathrm{scl},1} V_\mathrm{scl} - V_C - V_F;\, V_I^{\min}, V_I^{\max}) \\
  V_\mathrm{H2} &\leftarrow V_I + s_\mathrm{uel} s_{\mathrm{uel},2}\left[\dfrac{1}{K_A}\text{max}(K_A V_I, K_A V_\mathrm{uel}) - V_I\right] \\
  V_\mathrm{HV2} &\leftarrow V_\mathrm{H2} + s_\mathrm{sclu} s_{\mathrm{scl},2}\left[\dfrac{1}{K_A}\text{max}(K_A V_\mathrm{H2}, K_A V_\mathrm{sclu}) - V_\mathrm{H2}\right] \\
  V_\mathrm{L2} &\leftarrow V_\mathrm{HV2} + s_\mathrm{oel} s_{\mathrm{oel},2}\left[\dfrac{1}{K_A}\text{min}(K_A V_\mathrm{HV2}, K_A V_\mathrm{oel}) - V_\mathrm{HV2}\right] \\
  V_\mathrm{LV2} &\leftarrow V_\mathrm{L2} + s_\mathrm{sclo} s_{\mathrm{scl},2}\left[\dfrac{1}{K_A}\text{min}(K_A V_\mathrm{L2}, K_A V_\mathrm{sclo}) - V_\mathrm{L2}\right] \\
  x_\mathrm{LL} &\leftarrow V_\mathrm{LV2} \\
  V_\mathrm{LL} &\leftarrow x_\mathrm{LL} \\
  x_\mathrm{LL1} &\leftarrow V_\mathrm{LL} \\
  V_A &\leftarrow \min\left(\max\left(K_A\,x_\mathrm{LL1}, V_A^{\min}\right), V_A^{\max}\right) \\
  V_\Sigma &\leftarrow V_A + s_{\mathrm{vos},2} V_S - K_\mathrm{LR}\,\text{ramp}(I_\mathrm{fd} - I_\mathrm{LR}) \\
  V_\mathrm{H3} &\leftarrow V_\Sigma + s_\mathrm{uel} s_{\mathrm{uel},3}\left[\text{max}(V_\Sigma, V_\mathrm{uel}) - V_\Sigma\right] \\
  V_\mathrm{HV3} &\leftarrow V_\mathrm{H3} + s_\mathrm{sclu} s_{\mathrm{scl},3}\left[\text{max}(V_\mathrm{H3}, V_\mathrm{sclu}) - V_\mathrm{H3}\right]
\end{aligned}
```

A limited state starts within its limits.

## Monitors

Monitor | Units  | Description              | Note
--------|--------|--------------------------|-----------------
`efd`   | [p.u.] | Field-voltage output     | $E_\mathrm{fd}$
`va`    | [p.u.] | Voltage-regulator output | $V_A$
`vi`    | [p.u.] | Limited voltage error    | $V_I$
`vlv`   | [p.u.] | Low-value gate output    | $V_\mathrm{LV3}$
