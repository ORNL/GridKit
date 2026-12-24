# ST10C

ST10C is the IEEE 421.5-2016 static excitation-system model with a potential,
compound, or constant source, two lead-lag stages whose time constants depend
on whether the voltage error, the over-excitation limiter, or the
under-excitation limiter is in control, a separate stabilizer branch, and
selectable limiter and stabilizer input locations.

## Notes

- $K_R$ is applied ahead of the lead-lag stages, so their states and limits
  equal those of Fig. 1 times $K_R$.
- The coinciding limits of the last lead-lag stages and of $K_R$ are applied
  once, at $V_R$ and $V_\mathrm{RS}$.
- $s_U$ and $s_O$ replace the switches $\mathrm{SW}_\mathrm{UEL}$ and
  $\mathrm{SW}_\mathrm{OEL}$; they act only on limiters at location 2.
- $x_\mathrm{lim}$ replaces the $\mathrm{SW}_\mathrm{LIM}$ logic of stabilizer
  location 2. Its lag of $\epsilon_T$ breaks the algebraic loop between the
  stabilizer signal and the gates at the regulator output; it is not a state of
  Fig. 1.
- Limiter signals at the summing junction are added to the voltage error, so an
  over-excitation limiter must supply a negative signal there.
- `vscl` is the summation signal of the stator-current limiter; `vscluel` and
  `vscloel` are its take-over signals.

## Block Diagram

![ST10C exciter block diagram](../../../../../docs/Figures/PhasorDynamics/ST10C/diagram.png)

Figure 1: ST10C exciter model. Figure courtesy of the
[PowerWorld ST10C model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20ST10C.htm).

## Model Parameters

Symbol                 | Units     | JSON     | Description                                         | Typical Value | Note
-----------------------|-----------|----------|-----------------------------------------------------|---------------|-----------------------------------------------------------------------------------------------------------------------------------
$S^\mathrm{rate}$      | [MVA]     | `mva`    | Machine power base                                  | 100.0         | Machine rating
$I_\mathrm{vos}$       | [integer] | `VOS`    | Stabilizer input location                           | 1             | 0: ignored, 1: voltage error after the gates, 2: voltage error, or regulator output while a limiter is active, 3: regulator output
$I_\mathrm{oel}$       | [integer] | `OEL`    | Over-excitation limiter input location              | 1             | 0: ignored, 1: voltage error, 2: gates at the voltage error, 3: gates at the regulator output
$I_\mathrm{uel}$       | [integer] | `UEL`    | Under-excitation limiter input location             | 1             | 0: ignored, 1: voltage error, 2: gates at the voltage error, 3: gates at the regulator output
$I_\mathrm{scl}$       | [integer] | `SCL`    | Stator-current limiter input location               | 1             | 0: ignored, 1: voltage error, 2: gates at the voltage error, 3: gates at the regulator output
$S_\mathrm{W1}$        | [integer] | `SW1`    | Power source selector                               | 1             | 1: terminal voltage and current, 2: constant source
$T_R$                  | [s]       | `Tr`     | Voltage transducer time constant                    | 0.01          |
$K_R$                  | [p.u.]    | `Kr`     | Regulator gain                                      | 500.0         |
$T_{C1}$               | [s]       | `TC1`    | Regulator numerator time constant, stage 1          | 1.5           |
$T_{B1}$               | [s]       | `TB1`    | Regulator denominator time constant, stage 1        | 12.5          |
$T_{C2}$               | [s]       | `TC2`    | Regulator numerator time constant, stage 2          | 0.1           |
$T_{B2}$               | [s]       | `TB2`    | Regulator denominator time constant, stage 2        | 0.1           |
$T_{UC1}$              | [s]       | `TUC1`   | Under-excitation numerator time constant, stage 1   | 1.5           |
$T_{UB1}$              | [s]       | `TUB1`   | Under-excitation denominator time constant, stage 1 | 12.5          |
$T_{UC2}$              | [s]       | `TUC2`   | Under-excitation numerator time constant, stage 2   | 0.1           |
$T_{UB2}$              | [s]       | `TUB2`   | Under-excitation denominator time constant, stage 2 | 0.1           |
$T_{OC1}$              | [s]       | `TOC1`   | Over-excitation numerator time constant, stage 1    | 1.5           |
$T_{OB1}$              | [s]       | `TOB1`   | Over-excitation denominator time constant, stage 1  | 12.5          |
$T_{OC2}$              | [s]       | `TOC2`   | Over-excitation numerator time constant, stage 2    | 0.1           |
$T_{OB2}$              | [s]       | `TOB2`   | Over-excitation denominator time constant, stage 2  | 0.1           |
$V_\mathrm{RS}^{\max}$ | [p.u.]    | `VRSmax` | Maximum stabilizer branch output                    | 5.0           |
$V_\mathrm{RS}^{\min}$ | [p.u.]    | `VRSmin` | Minimum stabilizer branch output                    | -5.0          |
$V_R^{\max}$           | [p.u.]    | `VRmax`  | Maximum regulator output                            | 10.0          |
$V_R^{\min}$           | [p.u.]    | `VRmin`  | Minimum regulator output                            | -8.7          |
$T_1$                  | [s]       | `T1`     | Firing circuit time constant                        | 0.004         |
$K_P$                  | [p.u.]    | `Kp`     | Potential source gain                               | 1.0           |
$K_C$                  | [p.u.]    | `KC`     | Rectifier loading factor                            | 0.01          |
$K_I$                  | [p.u.]    | `KI`     | Current source gain                                 | 0.0           |
$X_L$                  | [p.u.]    | `XL`     | Potential source reactance                          | 0.0           |
$\theta_P$             | [deg]     | `ThetaP` | Potential source phase angle                        | 0.0           |
$V_B^{\max}$           | [p.u.]    | `VbMax`  | Maximum rectified source voltage                    | 1.5           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_{B1}, T_{B2}, T_{UB1}, T_{UB2}, T_{OB1}, T_{OB2}, T_1\} \\
  S^\mathrm{rate} &> 0 \\
  T_{C1}, T_{C2}, T_{UC1}, T_{UC2}, T_{OC1}, T_{OC2}, K_P, K_C, K_I &\ge 0 \\
  I_\mathrm{vos} &\in \{0, 1, 2, 3\} \\
  I_\mathrm{oel} &\in \{0, 1, 2, 3\} \\
  I_\mathrm{uel} &\in \{0, 1, 2, 3\} \\
  I_\mathrm{scl} &\in \{0, 1, 2, 3\} \\
  K_R &> 0 \\
  T_{C1} &> 0 \\
  T_{UC1} &> 0 \\
  T_{OC1} &> 0 \\
  V_R^{\min} &< V_R^{\max} \\
  V_\mathrm{RS}^{\min} &< V_\mathrm{RS}^{\max} \\
  S_\mathrm{W1} &\in \{1, 2\} \\
  K_P + s_\mathrm{W1} K_I &> 0 \\
  V_B^{\max} &> 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{rate}} \\
  s_{\mathrm{vos},k} &= \begin{cases} 1 & I_\mathrm{vos} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2, 3\} \\
  s_{\mathrm{oel},k} &= \begin{cases} 1 & I_\mathrm{oel} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2, 3\} \\
  s_{\mathrm{uel},k} &= \begin{cases} 1 & I_\mathrm{uel} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2, 3\} \\
  s_{\mathrm{scl},k} &= \begin{cases} 1 & I_\mathrm{scl} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2, 3\} \\
  V_{2}^{\max} &= \dfrac{T_{B1}}{T_{C1}}\left(V_R^{\max} - V_R^{\min}\right) \\
  V_{\mathrm{RS}2}^{\max} &= \dfrac{T_{B1}}{T_{C1}}\left(V_\mathrm{RS}^{\max} - V_\mathrm{RS}^{\min}\right) \\
  V_{U2}^{\max} &= \dfrac{T_{UB1}}{T_{UC1}}\left(V_R^{\max} - V_R^{\min}\right) \\
  V_{O2}^{\max} &= \dfrac{T_{OB1}}{T_{OC1}}\left(V_R^{\max} - V_R^{\min}\right) \\
  K_{P,r} &= K_P \cos\left(\dfrac{\pi}{180}\theta_P\right) \\
  K_{P,i} &= K_P \sin\left(\dfrac{\pi}{180}\theta_P\right) \\
  K_{I,r} &= K_I + K_{P,r} X_L \\
  K_{I,i} &= K_{P,i} X_L \\
  s_\mathrm{W1} &= \begin{cases} 1 & S_\mathrm{W1} = 1\\ 0 & \text{otherwise} \end{cases} \\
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
`ir`      | Input  | Known | Machine terminal current, real component
`ii`      | Input  | Known | Machine terminal current, imaginary component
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

Symbol             | Units  | Description                               | Note
-------------------|--------|-------------------------------------------|-------------------
$V_\mathrm{AS}$    | [p.u.] | Rectifier control signal                  | State 1 in Fig. 1
$V_C$              | [p.u.] | Filtered terminal voltage                 | State 2 in Fig. 1
$x_{1}$            | [p.u.] | Regulator lead-lag state, stage 1         | State 3 in Fig. 1
$x_{2}$            | [p.u.] | Regulator lead-lag state, stage 2         | State 4 in Fig. 1
$x_{\mathrm{RS}1}$ | [p.u.] | Stabilizer branch lead-lag state, stage 1 | State 5 in Fig. 1
$x_{\mathrm{RS}2}$ | [p.u.] | Stabilizer branch lead-lag state, stage 2 | State 6 in Fig. 1
$x_{U1}$           | [p.u.] | Under-excitation lead-lag state, stage 1  | State 7 in Fig. 1
$x_{U2}$           | [p.u.] | Under-excitation lead-lag state, stage 2  | State 8 in Fig. 1
$x_{O1}$           | [p.u.] | Over-excitation lead-lag state, stage 1   | State 9 in Fig. 1
$x_{O2}$           | [p.u.] | Over-excitation lead-lag state, stage 2   | State 10 in Fig. 1
$x_\mathrm{lim}$   | [-]    | Limiter-active indicator                  |

#### Algebraic

Symbol           | Units  | Description              | Note
-----------------|--------|--------------------------|------------------------
$V_\mathrm{HV2}$ | [p.u.] | High-value gate output   |
$V_\mathrm{LV2}$ | [p.u.] | Low-value gate output    |
$V_R$            | [p.u.] | Limited regulator output |
$V_\mathrm{HV3}$ | [p.u.] | High-value gate output   |
$V_B$            | [p.u.] | Rectified source voltage |
$E_\mathrm{fd}$  | [p.u.] | Field voltage            | Published through `efd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol            | Units  | Description                                        | Note
------------------|--------|----------------------------------------------------|------------------------------
$V_r$             | [p.u.] | Terminal voltage, real component                   | Bus input
$V_i$             | [p.u.] | Terminal voltage, imaginary component              | Bus input
$I_r$             | [p.u.] | Machine terminal current, real component           | Signal port `ir`; system base
$I_i$             | [p.u.] | Machine terminal current, imaginary component      | Signal port `ii`; system base
$I_\mathrm{fd}$   | [p.u.] | Machine field current                              | Signal port `ifd`
$V_\mathrm{ref}$  | [p.u.] | Voltage-control reference                          | Signal port `vref`
$V_S$             | [p.u.] | Stabilizer input signal                            | Signal port `vs`
$V_\mathrm{uel}$  | [p.u.] | Under-excitation limiter input                     | Signal port `vuel`
$V_\mathrm{oel}$  | [p.u.] | Over-excitation limiter input                      | Signal port `voel`
$V_\mathrm{scl}$  | [p.u.] | Stator-current limiter summation input             | Signal port `vscl`
$V_\mathrm{sclu}$ | [p.u.] | Stator-current limiter under-excitation gate input | Signal port `vscluel`
$V_\mathrm{sclo}$ | [p.u.] | Stator-current limiter over-excitation gate input  | Signal port `vscloel`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum), [`sigmoid`](../../../../CommonMath.md#logistic-function).

The rectifier loading curve $f(I_N)$ is defined in
[Appendix A](#appendix-a-rectifier-loading).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  e_V &= V_\mathrm{ref} + s_{\mathrm{uel},1} V_\mathrm{uel} + s_{\mathrm{oel},1} V_\mathrm{oel} + s_{\mathrm{scl},1} V_\mathrm{scl} - V_C \\
  V_\mathrm{H2} &= e_V + s_\mathrm{uel} s_{\mathrm{uel},2}\left[\dfrac{1}{K_R}\text{max}(K_R e_V, K_R V_\mathrm{uel}) - e_V\right] \\
  V_\mathrm{L2} &= V_\mathrm{HV2} + s_\mathrm{oel} s_{\mathrm{oel},2}\left[\dfrac{1}{K_R}\text{min}(K_R V_\mathrm{HV2}, K_R V_\mathrm{oel}) - V_\mathrm{HV2}\right] \\
  e_R &= K_R\left\{V_\mathrm{LV2} + \left[s_{\mathrm{vos},1} + s_{\mathrm{vos},2}(1 - x_\mathrm{lim})\right] V_S\right\} \\
  e_S &= K_R(s_{\mathrm{vos},3} + s_{\mathrm{vos},2} x_\mathrm{lim}) V_S \\
  s_O &= s_\mathrm{oel} s_{\mathrm{oel},2}\,\text{sigmoid}(K_R(V_\mathrm{HV2} - V_\mathrm{oel})) \\
  s_U &= (1 - s_O) s_\mathrm{uel} s_{\mathrm{uel},2}\,\text{sigmoid}(K_R(V_\mathrm{uel} - e_V)) \\
  V_{2} &= \text{clamp}\left(\text{leadlag}(e_R, x_{2}; T_{C2}, T_{B2});\, -V_{2}^{\max}, V_{2}^{\max}\right) \\
  V_{1} &= \text{leadlag}(V_{2}, x_{1}; T_{C1}, T_{B1}) \\
  V_{\mathrm{RS}2} &= \text{clamp}\left(\text{leadlag}(e_S, x_{\mathrm{RS}2}; T_{C2}, T_{B2});\, -V_{\mathrm{RS}2}^{\max}, V_{\mathrm{RS}2}^{\max}\right) \\
  V_{\mathrm{RS}1} &= \text{leadlag}(V_{\mathrm{RS}2}, x_{\mathrm{RS}1}; T_{C1}, T_{B1}) \\
  V_{U2} &= \text{clamp}\left(\text{leadlag}(e_R, x_{U2}; T_{UC2}, T_{UB2});\, -V_{U2}^{\max}, V_{U2}^{\max}\right) \\
  V_{U1} &= \text{leadlag}(V_{U2}, x_{U1}; T_{UC1}, T_{UB1}) \\
  V_{O2} &= \text{clamp}\left(\text{leadlag}(e_R, x_{O2}; T_{OC2}, T_{OB2});\, -V_{O2}^{\max}, V_{O2}^{\max}\right) \\
  V_{O1} &= \text{leadlag}(V_{O2}, x_{O1}; T_{OC1}, T_{OB1}) \\
  V_\mathrm{RS} &= \text{clamp}(V_{\mathrm{RS}1};\, V_\mathrm{RS}^{\min}, V_\mathrm{RS}^{\max}) \\
  V_\mathrm{H3} &= V_R + s_\mathrm{uel} s_{\mathrm{uel},3}\left[\text{max}(V_R, V_\mathrm{uel}) - V_R\right] \\
  V_\mathrm{L3} &= V_\mathrm{HV3} + s_\mathrm{oel} s_{\mathrm{oel},3}\left[\text{min}(V_\mathrm{HV3}, V_\mathrm{oel}) - V_\mathrm{HV3}\right] \\
  s_{O3} &= s_\mathrm{oel} s_{\mathrm{oel},3}\,\text{sigmoid}(V_\mathrm{HV3} - V_\mathrm{oel}) \\
  s_{U3} &= s_\mathrm{uel} s_{\mathrm{uel},3}\,\text{sigmoid}(V_\mathrm{uel} - V_R) \\
  V_{E,r} &= K_{P,r} V_r - K_{P,i} V_i - k_\mathrm{base}(K_{I,r} I_i + K_{I,i} I_r) \\
  V_{E,i} &= K_{P,r} V_i + K_{P,i} V_r + k_\mathrm{base}(K_{I,r} I_r - K_{I,i} I_i) \\
  V_E &= \sqrt{s_\mathrm{W1}(V_{E,r}^2 + V_{E,i}^2) + (1 - s_\mathrm{W1}) K_P^2}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_\mathrm{AS} + \text{antiwindup}\left(V_\mathrm{AS}, \dfrac{1}{T_1}\left\{V_\mathrm{L3} + s_\mathrm{sclo} s_{\mathrm{scl},3}\left[\text{min}(V_\mathrm{L3}, V_\mathrm{sclo}) - V_\mathrm{L3}\right] + V_\mathrm{RS} - V_\mathrm{AS}\right\};\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{x}_{1} + \text{antiwindup}\left(x_{1}, \dfrac{1}{T_{B1}}(V_{2} - x_{1});\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -\dot{x}_{2} + \text{antiwindup}\left(x_{2}, \dfrac{1}{T_{B2}}(e_R - x_{2});\, -V_{2}^{\max}, V_{2}^{\max}\right) \\
  0 &= -\dot{x}_{\mathrm{RS}1} + \text{antiwindup}\left(x_{\mathrm{RS}1}, \dfrac{1}{T_{B1}}(V_{\mathrm{RS}2} - x_{\mathrm{RS}1});\, V_\mathrm{RS}^{\min}, V_\mathrm{RS}^{\max}\right) \\
  0 &= -\dot{x}_{\mathrm{RS}2} + \text{antiwindup}\left(x_{\mathrm{RS}2}, \dfrac{1}{T_{B2}}(e_S - x_{\mathrm{RS}2});\, -V_{\mathrm{RS}2}^{\max}, V_{\mathrm{RS}2}^{\max}\right) \\
  0 &= -\dot{x}_{U1} + \text{antiwindup}\left(x_{U1}, \dfrac{1}{T_{UB1}}(V_{U2} - x_{U1});\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -\dot{x}_{U2} + \text{antiwindup}\left(x_{U2}, \dfrac{1}{T_{UB2}}(e_R - x_{U2});\, -V_{U2}^{\max}, V_{U2}^{\max}\right) \\
  0 &= -\dot{x}_{O1} + \text{antiwindup}\left(x_{O1}, \dfrac{1}{T_{OB1}}(V_{O2} - x_{O1});\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -\dot{x}_{O2} + \text{antiwindup}\left(x_{O2}, \dfrac{1}{T_{OB2}}(e_R - x_{O2});\, -V_{O2}^{\max}, V_{O2}^{\max}\right) \\
  0 &= -\dot{x}_\mathrm{lim} + \dfrac{1}{\epsilon_T}\left[1 - (1 - s_O - s_U)(1 - s_{O3})(1 - s_{U3}) - x_\mathrm{lim}\right]
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_\mathrm{HV2} + V_\mathrm{H2} + s_\mathrm{sclu} s_{\mathrm{scl},2}\left[\dfrac{1}{K_R}\text{max}(K_R V_\mathrm{H2}, K_R V_\mathrm{sclu}) - V_\mathrm{H2}\right] \\
  0 &= -V_\mathrm{LV2} + V_\mathrm{L2} + s_\mathrm{sclo} s_{\mathrm{scl},2}\left[\dfrac{1}{K_R}\text{min}(K_R V_\mathrm{L2}, K_R V_\mathrm{sclo}) - V_\mathrm{L2}\right] \\
  0 &= -V_R + \text{clamp}\left(V_{1} + s_O(V_{O1} - V_{1}) + s_U(V_{U1} - V_{1});\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -V_\mathrm{HV3} + V_\mathrm{H3} + s_\mathrm{sclu} s_{\mathrm{scl},3}\left[\text{max}(V_\mathrm{H3}, V_\mathrm{sclu}) - V_\mathrm{H3}\right] \\
  0 &= -V_B + \text{min}\left(V_E f\!\left(\dfrac{K_C I_\mathrm{fd}}{V_E}\right), V_B^{\max}\right) \\
  0 &= -E_\mathrm{fd} + V_\mathrm{AS} V_B
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol            | Units  | JSON      | Description                                        | Default
------------------|--------|-----------|----------------------------------------------------|--------
$E_\mathrm{fd}$   | [p.u.] | `efd`     | Field-voltage output                               |
$I_r$             | [p.u.] | `ir`      | Machine terminal current, real component           | 0.0
$I_i$             | [p.u.] | `ii`      | Machine terminal current, imaginary component      | 0.0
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
  V_{E,i} &\leftarrow K_{P,r} V_i + K_{P,i} V_r + k_\mathrm{base}(K_{I,r} I_r - K_{I,i} I_i) \\
  V_{E,r} &\leftarrow K_{P,r} V_r - K_{P,i} V_i - k_\mathrm{base}(K_{I,r} I_i + K_{I,i} I_r) \\
  V_E &\leftarrow \sqrt{s_\mathrm{W1}(V_{E,r}^2 + V_{E,i}^2) + (1 - s_\mathrm{W1}) K_P^2} \\
  V_B &\leftarrow \text{min}\left(V_E f\!\left(\dfrac{K_C I_\mathrm{fd}}{V_E}\right), V_B^{\max}\right) \\
  V_C &\leftarrow E_C \\
  e_V &\leftarrow V_\mathrm{ref} + s_{\mathrm{uel},1} V_\mathrm{uel} + s_{\mathrm{oel},1} V_\mathrm{oel} + s_{\mathrm{scl},1} V_\mathrm{scl} - V_C \\
  V_\mathrm{H2} &\leftarrow e_V + s_\mathrm{uel} s_{\mathrm{uel},2}\left[\dfrac{1}{K_R}\text{max}(K_R e_V, K_R V_\mathrm{uel}) - e_V\right] \\
  V_\mathrm{HV2} &\leftarrow V_\mathrm{H2} + s_\mathrm{sclu} s_{\mathrm{scl},2}\left[\dfrac{1}{K_R}\text{max}(K_R V_\mathrm{H2}, K_R V_\mathrm{sclu}) - V_\mathrm{H2}\right] \\
  V_\mathrm{L2} &\leftarrow V_\mathrm{HV2} + s_\mathrm{oel} s_{\mathrm{oel},2}\left[\dfrac{1}{K_R}\text{min}(K_R V_\mathrm{HV2}, K_R V_\mathrm{oel}) - V_\mathrm{HV2}\right] \\
  V_\mathrm{LV2} &\leftarrow V_\mathrm{L2} + s_\mathrm{sclo} s_{\mathrm{scl},2}\left[\dfrac{1}{K_R}\text{min}(K_R V_\mathrm{L2}, K_R V_\mathrm{sclo}) - V_\mathrm{L2}\right] \\
  V_\mathrm{AS} &\leftarrow \dfrac{E_\mathrm{fd}}{V_B} \\
  x_{\mathrm{RS}2} &\leftarrow K_R s_{\mathrm{vos},3} V_S \\
  x_{\mathrm{RS}1} &\leftarrow \text{clamp}(x_{\mathrm{RS}2};\, -V_{\mathrm{RS}2}^{\max}, V_{\mathrm{RS}2}^{\max}) \\
  V_\mathrm{LV3} &\leftarrow V_\mathrm{AS} - \text{clamp}(x_{\mathrm{RS}1};\, V_\mathrm{RS}^{\min}, V_\mathrm{RS}^{\max}) \\
  V_\mathrm{HV3} &\leftarrow V_\mathrm{LV3} \\
  V_R &\leftarrow V_\mathrm{HV3} \\
  s_O &\leftarrow s_\mathrm{oel} s_{\mathrm{oel},2}\,\text{sigmoid}(K_R(V_\mathrm{HV2} - V_\mathrm{oel})) \\
  s_{O3} &\leftarrow s_\mathrm{oel} s_{\mathrm{oel},3}\,\text{sigmoid}(V_\mathrm{HV3} - V_\mathrm{oel}) \\
  s_U &\leftarrow (1 - s_O) s_\mathrm{uel} s_{\mathrm{uel},2}\,\text{sigmoid}(K_R(V_\mathrm{uel} - e_V)) \\
  s_{U3} &\leftarrow s_\mathrm{uel} s_{\mathrm{uel},3}\,\text{sigmoid}(V_\mathrm{uel} - V_R) \\
  x_\mathrm{lim} &\leftarrow 1 - (1 - s_O - s_U)(1 - s_{O3})(1 - s_{U3}) \\
  e_R &\leftarrow K_R\left\{V_\mathrm{LV2} + \left[s_{\mathrm{vos},1} + s_{\mathrm{vos},2}(1 - x_\mathrm{lim})\right] V_S\right\} \\
  x_{2} &\leftarrow \min\left(\max\left(e_R, -V_{2}^{\max}\right), V_{2}^{\max}\right) \\
  V_{2} &\leftarrow \text{clamp}\left(\text{leadlag}(e_R, x_{2}; T_{C2}, T_{B2});\, -V_{2}^{\max}, V_{2}^{\max}\right) \\
  x_{1} &\leftarrow \min\left(\max\left(V_{2}, V_R^{\min}\right), V_R^{\max}\right) \\
  x_{U2} &\leftarrow \min\left(\max\left(e_R, -V_{U2}^{\max}\right), V_{U2}^{\max}\right) \\
  x_{O2} &\leftarrow \min\left(\max\left(e_R, -V_{O2}^{\max}\right), V_{O2}^{\max}\right) \\
  V_{U2} &\leftarrow \text{clamp}\left(\text{leadlag}(e_R, x_{U2}; T_{UC2}, T_{UB2});\, -V_{U2}^{\max}, V_{U2}^{\max}\right) \\
  x_{U1} &\leftarrow \min\left(\max\left(V_{U2}, V_R^{\min}\right), V_R^{\max}\right) \\
  V_{O2} &\leftarrow \text{clamp}\left(\text{leadlag}(e_R, x_{O2}; T_{OC2}, T_{OB2});\, -V_{O2}^{\max}, V_{O2}^{\max}\right) \\
  x_{O1} &\leftarrow \min\left(\max\left(V_{O2}, V_R^{\min}\right), V_R^{\max}\right)
\end{aligned}
```

A limited state starts within its limits.

## Monitors

Monitor | Units  | Description              | Note
--------|--------|--------------------------|----------------
`efd`   | [p.u.] | Field-voltage output     | $E_\mathrm{fd}$
`vr`    | [p.u.] | Regulator output         | $V_R$
`vas`   | [p.u.] | Rectifier control signal | $V_\mathrm{AS}$
`vb`    | [p.u.] | Rectified source voltage | $V_B$

## Appendix A: Rectifier Loading

```math
\begin{aligned}
  f(I_N) =
    \begin{cases}
      1 & I_N \le 0 \\
      1 - \dfrac{I_N}{\sqrt{3}} & 0 < I_N \le \dfrac{\sqrt{3}}{4} \\
      \sqrt{\dfrac{3}{4} - I_N^2} & \dfrac{\sqrt{3}}{4} < I_N < \dfrac{3}{4} \\
      \sqrt{3}(1 - I_N) & \dfrac{3}{4} \le I_N \le 1 \\
      0 & I_N > 1
    \end{cases}
\end{aligned}
```

The model evaluates this curve with one smooth
[`clamp`](../../../../CommonMath.md#clamp) per mode.
