# EXST1GE

EXST1GE is the PowerWorld model EXST1_GE, the PSLF form of the IEEE type ST1
static excitation-system model with a controlled rectifier fed from the
generator terminals, two lead-lag stages, and a field-current limiter.

## Notes

None.

## Block Diagram

![EXST1GE exciter block diagram](../../../../../docs/Figures/PhasorDynamics/EXST1GE/diagram.png)

Figure 1: EXST1GE exciter model. Figure courtesy of the
[PowerWorld EXST1GE model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20EXST1_GE.htm).

## Model Parameters

Symbol          | Units  | JSON    | Description                                     | Typical Value | Note
----------------|--------|---------|-------------------------------------------------|---------------|-----
$T_R$           | [s]    | `Tr`    | Voltage transducer time constant                | 0.01          |
$V_I^{\max}$    | [p.u.] | `ViMax` | Maximum voltage error                           | 0.2           |
$V_I^{\min}$    | [p.u.] | `ViMin` | Minimum voltage error                           | -0.2          |
$T_C$           | [s]    | `Tc`    | Lead-lag numerator time constant                | 1.0           |
$T_B$           | [s]    | `Tb`    | Lead-lag denominator time constant              | 10.0          |
$K_A$           | [p.u.] | `Ka`    | Voltage-regulator gain                          | 200.0         |
$T_A$           | [s]    | `Ta`    | Voltage-regulator time constant                 | 0.02          |
$V_R^{\max}$    | [p.u.] | `Vrmax` | Maximum field voltage at rated terminal voltage | 6.43          |
$V_R^{\min}$    | [p.u.] | `Vrmin` | Minimum field voltage at rated terminal voltage | -6.0          |
$K_C$           | [p.u.] | `Kc`    | Rectifier loading factor                        | 0.038         |
$K_F$           | [p.u.] | `Kf`    | Rate feedback gain                              | 0.0           |
$T_F$           | [s]    | `Tf`    | Rate feedback time constant                     | 1.0           |
$T_{C1}$        | [s]    | `Tc1`   | Second lead-lag numerator time constant         | 1.0           |
$T_{B1}$        | [s]    | `Tb1`   | Second lead-lag denominator time constant       | 1.0           |
$V_A^{\max}$    | [p.u.] | `VaMax` | Maximum voltage-regulator output                | 10.0          |
$V_A^{\min}$    | [p.u.] | `VaMin` | Minimum voltage-regulator output                | -10.0         |
$X_E$           | [p.u.] | `Xe`    | Excitation transformer effective reactance      | 0.04          |
$I_\mathrm{LR}$ | [p.u.] | `Ilr`   | Field-current limit                             | 4.4           |
$K_\mathrm{LR}$ | [p.u.] | `Klr`   | Field-current limiter gain                      | 4.54          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_B, T_A, T_F, T_{B1}\} \\
  T_C, K_C, T_{C1}, X_E, K_\mathrm{LR} &\ge 0 \\
  K_A &> 0 \\
  V_I^{\min} &< V_I^{\max} \\
  V_R^{\min} &< V_R^{\max} \\
  V_A^{\min} &< V_A^{\max}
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

Name   | Port   | Init  | Description
-------|--------|-------|-------------------------------
`bus`  | Bus    | Known | Terminal bus voltage
`ifd`  | Input  | Known | Machine field current
`vref` | Input  | Known | Voltage-control reference
`vs`   | Input  | Known | Stabilizer input signal
`vuel` | Input  | Known | Under-excitation limiter input
`voel` | Input  | Known | Over-excitation limiter input
`efd`  | Output | Known | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol           | Units  | Description               | Note
-----------------|--------|---------------------------|------------------
$V_A$            | [p.u.] | Voltage-regulator output  | State 1 in Fig. 1
$V_C$            | [p.u.] | Filtered terminal voltage | State 2 in Fig. 1
$x_\mathrm{LL}$  | [p.u.] | First lead-lag state      | State 3 in Fig. 1
$x_F$            | [p.u.] | Rate feedback state       | State 4 in Fig. 1
$x_\mathrm{LL1}$ | [p.u.] | Second lead-lag state     | State 5 in Fig. 1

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

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag), [`ramp`](../../../../CommonMath.md#ramp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_F &= \dfrac{K_F}{T_F}(V_A - x_F) \\
  V_\mathrm{LL} &= \text{leadlag}(V_I, x_\mathrm{LL}; T_C, T_B) \\
  V_\Sigma &= V_A - \text{ramp}\left(K_\mathrm{LR}(I_\mathrm{fd} - I_\mathrm{LR})\right)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_A + \text{antiwindup}\left(V_A, \dfrac{1}{T_A}\left[K_A\,\text{leadlag}(V_\mathrm{LL}, x_\mathrm{LL1}; T_{C1}, T_{B1}) - V_A\right];\, V_A^{\min}, V_A^{\max}\right) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{x}_\mathrm{LL} + \dfrac{1}{T_B}(V_I - x_\mathrm{LL}) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_F}(V_A - x_F) \\
  0 &= -\dot{x}_\mathrm{LL1} + \dfrac{1}{T_{B1}}(V_\mathrm{LL} - x_\mathrm{LL1})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_I + \text{clamp}(V_\mathrm{ref} + V_S + s_\mathrm{uel} V_\mathrm{uel} + s_\mathrm{oel} V_\mathrm{oel} - V_C - V_F;\, V_I^{\min}, V_I^{\max}) \\
  0 &= -E_\mathrm{fd} + \text{clamp}(V_\Sigma;\, E_C V_R^{\min} - K_C I_\mathrm{fd}, E_C V_R^{\max} - K_C I_\mathrm{fd}) - X_E I_\mathrm{fd}
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol           | Units  | JSON   | Description                    | Default
-----------------|--------|--------|--------------------------------|--------
$E_\mathrm{fd}$  | [p.u.] | `efd`  | Field-voltage output           |
$I_\mathrm{fd}$  | [p.u.] | `ifd`  | Machine field current          | 0.0
$V_S$            | [p.u.] | `vs`   | Stabilizer input signal        | 0.0
$V_\mathrm{uel}$ | [p.u.] | `vuel` | Under-excitation limiter input | 0.0
$V_\mathrm{oel}$ | [p.u.] | `voel` | Over-excitation limiter input  | 0.0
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
  V_A &\leftarrow E_\mathrm{fd} + X_E I_\mathrm{fd} + \text{ramp}\left(K_\mathrm{LR}(I_\mathrm{fd} - I_\mathrm{LR})\right) \\
  x_F &\leftarrow V_A \\
  V_F &\leftarrow 0 \\
  V_I &\leftarrow \text{clamp}(V_\mathrm{ref} + V_S + s_\mathrm{uel} V_\mathrm{uel} + s_\mathrm{oel} V_\mathrm{oel} - V_C - V_F;\, V_I^{\min}, V_I^{\max}) \\
  x_\mathrm{LL} &\leftarrow V_I \\
  V_\mathrm{LL} &\leftarrow x_\mathrm{LL} \\
  x_\mathrm{LL1} &\leftarrow V_\mathrm{LL}
\end{aligned}
```

## Monitors

Monitor | Units  | Description              | Note
--------|--------|--------------------------|----------------
`efd`   | [p.u.] | Field-voltage output     | $E_\mathrm{fd}$
`va`    | [p.u.] | Voltage-regulator output | $V_A$
`vi`    | [p.u.] | Limited voltage error    | $V_I$
