# AC11C

AC11C is the IEEE 421.5-2016 excitation-system model with separate
proportional-integral regulators for the voltage error, the under-excitation
limiter, and the over-excitation limiter, a stabilizer path, voltage, current
and boost power sources, a rotating alternator, and an uncontrolled rectifier.

## Notes

- The rule $\text{awfe}$ is defined in [Appendix
  B](#appendix-b-alternator-voltage-limits). It blocks motion beyond a limit;
  it does not bring $V_E$ back when $I_\mathrm{fd}$ moves the limit past it.
- `vscl` is the summation signal of the stator-current limiter; `vscluel` and
  `vscloel` are its take-over signals.
- A limiter at a take-over location is active while it is in control of its
  gate; a limiter at the error sum does not act on the lead-lag selection or on
  the stabilizer path.
- States 3 and 7 of Fig. 1 have the same input and the same time constant and
  are one state, $x_B$.
- The boost source is in service while $E_C$ is below $V_\mathrm{BOOST}$,
  through a 1 ms lag; $V_\mathrm{BOOST} = 0$ disables it.

## Block Diagram

![AC11C exciter block diagram](../../../../../docs/Figures/PhasorDynamics/AC11C/diagram.png)

Figure 1: AC11C exciter model. Figure courtesy of the
[PowerWorld AC11C model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20AC11C.htm).

## Model Parameters

Symbol                 | Units     | JSON     | Description                                                 | Typical Value | Note
-----------------------|-----------|----------|-------------------------------------------------------------|---------------|--------------------------------------------------------------------------------------------------------------
$S^\mathrm{rate}$      | [MVA]     | `mva`    | Machine power base                                          | 100.0         | Machine rating
$I_\mathrm{vos}$       | [integer] | `VOS`    | Stabilizer input location                                   | 1             | 0: ignored, 1: regulator input, 2: regulator input or stabilizer path by limiter activity, 3: stabilizer path
$I_\mathrm{oel}$       | [integer] | `OEL`    | Over-excitation limiter input location                      | 1             | 0: ignored, 1: error sum, 2: low-value gate at the error, 3: low-value gate at the regulator output
$I_\mathrm{uel}$       | [integer] | `UEL`    | Under-excitation limiter input location                     | 1             | 0: ignored, 1: error sum, 2: high-value gate at the error, 3: high-value gate at the regulator output
$I_\mathrm{scl}$       | [integer] | `SCL`    | Stator-current limiter input location                       | 1             | 0: ignored, 1: error sum, 2: gates at the error, 3: gates at the regulator output
$S_\mathrm{W1}$        | [integer] | `SW1`    | Power source selector                                       | 1             | 1: terminal voltage and current, 2: constant source
$T_R$                  | [s]       | `Tr`     | Voltage transducer time constant                            | 0.0           |
$K_\mathrm{PA}$        | [p.u.]    | `Kpa`    | Regulator proportional gain                                 | 20.0          |
$T_\mathrm{IA}$        | [s]       | `Tia`    | Regulator integral time constant                            | 4.0           |
$K_\mathrm{PU}$        | [p.u.]    | `KPU`    | Under-excitation regulator proportional gain                | 10.0          |
$T_\mathrm{IU}$        | [s]       | `TIU`    | Under-excitation regulator integral time constant           | 4.0           |
$K_B$                  | [p.u.]    | `Kb`     | Regulator lead gain                                         | 5.0           |
$T_B$                  | [s]       | `Tb`     | Regulator lead time constant                                | 1.0           |
$K_\mathrm{PO}$        | [p.u.]    | `KPO`    | Over-excitation regulator proportional gain                 | 10.0          |
$T_\mathrm{IO}$        | [s]       | `TIO`    | Over-excitation regulator integral time constant            | 4.0           |
$V_\mathrm{RS}^{\max}$ | [p.u.]    | `VRSmax` | Maximum stabilizer path output                              | 2.0           |
$V_\mathrm{RS}^{\min}$ | [p.u.]    | `VRSmin` | Minimum stabilizer path output                              | -2.0          |
$V_R^{\max}$           | [p.u.]    | `VRmax`  | Maximum regulator output                                    | 10.0          |
$V_R^{\min}$           | [p.u.]    | `VRmin`  | Minimum regulator output                                    | -10.0         |
$V_A^{\max}$           | [p.u.]    | `VaMax`  | Maximum controller output                                   | 10.0          |
$V_A^{\min}$           | [p.u.]    | `VaMin`  | Minimum controller output                                   | -10.0         |
$T_E$                  | [s]       | `Te`     | Exciter time constant                                       | 1.1           |
$K_C$                  | [p.u.]    | `KC`     | Rectifier loading factor                                    | 0.18          |
$K_D$                  | [p.u.]    | `Kd`     | Demagnetizing factor                                        | 0.02          |
$K_E$                  | [p.u.]    | `Ke`     | Exciter field resistance constant                           | 1.0           |
$V_\mathrm{FE}^{\max}$ | [p.u.]    | `Vfemax` | Maximum exciter field-current feedback                      | 6.9           |
$V_E^{\min}$           | [p.u.]    | `Vemin`  | Minimum alternator voltage                                  | 0.0           |
$E_1$                  | [p.u.]    | `E1`     | First saturation voltage point                              | 6.3           |
$S_E(E_1)$             | [p.u.]    | `SE1`    | Saturation coefficient at E1                                | 0.44          |
$E_2$                  | [p.u.]    | `E2`     | Second saturation voltage point                             | 3.02          |
$S_E(E_2)$             | [p.u.]    | `SE2`    | Saturation coefficient at E2                                | 0.075         |
$K_P$                  | [p.u.]    | `KP`     | Potential source gain                                       | 1.0           |
$K_I$                  | [p.u.]    | `KI`     | Current gain of the first source                            | 0.0           |
$X_L$                  | [p.u.]    | `XL`     | Potential source reactance                                  | 0.0           |
$\theta_P$             | [deg]     | `ThetaP` | Potential source phase angle                                | 0.0           |
$K_\mathrm{C1}$        | [p.u.]    | `KC1`    | Potential source rectifier loading factor                   | 0.0           |
$V_\mathrm{B1}^{\max}$ | [p.u.]    | `VbMax1` | Maximum rectified voltage of the first source               | 1.5           |
$K_\mathrm{I2}$        | [p.u.]    | `KI2`    | Current gain of the second source                           | 0.0           |
$K_\mathrm{C2}$        | [p.u.]    | `KC2`    | Current source rectifier loading factor                     | 0.0           |
$V_\mathrm{B2}^{\max}$ | [p.u.]    | `VbMax2` | Maximum rectified voltage of the second source              | 5.0           |
$K_\mathrm{BOOST}$     | [p.u.]    | `KBOOST` | Constant boost source voltage                               | 0.0           |
$V_\mathrm{BOOST}$     | [p.u.]    | `VBOOST` | Terminal voltage below which the boost source is in service | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_\mathrm{IA}, T_\mathrm{IU}, T_B, T_\mathrm{IO}, T_E\} \\
  S^\mathrm{rate} &> 0 \\
  K_C, K_P, K_I, K_\mathrm{C1}, K_\mathrm{I2}, K_\mathrm{C2}, K_\mathrm{BOOST}, V_\mathrm{BOOST} &\ge 0 \\
  K_\mathrm{PA} &> 0 \\
  K_\mathrm{PU} &> 0 \\
  K_\mathrm{PO} &> 0 \\
  K_B &> 0 \\
  K_P &> 0 \\
  V_\mathrm{B1}^{\max} &> 0 \\
  V_R^{\min} &< V_R^{\max} \\
  V_\mathrm{RS}^{\min} &< V_\mathrm{RS}^{\max} \\
  V_A^{\min} &< V_A^{\max} \\
  I_\mathrm{oel} &\in \{0, 1, 2, 3\} \\
  I_\mathrm{uel} &\in \{0, 1, 2, 3\} \\
  I_\mathrm{scl} &\in \{0, 1, 2, 3\} \\
  I_\mathrm{vos} &\in \{0, 1, 2, 3\} \\
  S_\mathrm{W1} &\in \{1, 2\}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

The saturation points are disabled with $S_E(E_1) = S_E(E_2) = 0$ or satisfy

```math
\begin{aligned}
  E_1, E_2 &> 0 \\
  S_E(E_1), S_E(E_2) &\ge 0 \\
  (E_2 - E_1)(S_E(E_2) - S_E(E_1)) &> 0
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{rate}} \\
  s_{\mathrm{uel},k} &= \begin{cases} 1 & I_\mathrm{uel} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2, 3\} \\
  s_{\mathrm{oel},k} &= \begin{cases} 1 & I_\mathrm{oel} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2, 3\} \\
  s_{\mathrm{scl},k} &= \begin{cases} 1 & I_\mathrm{scl} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2, 3\} \\
  s_{\mathrm{vos},k} &= \begin{cases} 1 & I_\mathrm{vos} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2, 3\} \\
  s_1 &= \begin{cases} 1 & S_\mathrm{W1} = 1\\ 0 & \text{otherwise} \end{cases} \\
  K_{P,r} &= s_1 K_P \cos\left(\dfrac{\pi}{180}\theta_P\right) \\
  K_{P,i} &= s_1 K_P \sin\left(\dfrac{\pi}{180}\theta_P\right) \\
  K_{I,r} &= s_1 K_I + K_{P,r} X_L \\
  K_{I,i} &= K_{P,i} X_L \\
  K_{P,0} &= (1 - s_1) K_P \\
  s_\mathrm{boost} &= \begin{cases} 1 & V_\mathrm{BOOST} > 0\\ 0 & \text{otherwise} \end{cases} \\
  V_I^{\min} &= 0.001 \\
  T_L &= 0.001\ \mathrm{s} \\
  s_\mathrm{uel} &= \begin{cases} 1 & \text{signal \texttt{vuel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  s_\mathrm{oel} &= \begin{cases} 1 & \text{signal \texttt{voel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  s_\mathrm{sclu} &= \begin{cases} 1 & \text{signal \texttt{vscluel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  s_\mathrm{sclo} &= \begin{cases} 1 & \text{signal \texttt{vscloel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  C &= \sqrt{\dfrac{E_2 S_E(E_2)}{E_1 S_E(E_1)}} \\
  S_A &= \dfrac{C E_1 - E_2}{C - 1} \\
  S_B &= \dfrac{E_1 S_E(E_1)}{(E_1 - S_A)^2}
\end{aligned}
```

A zero saturation value at one point places $S_A$ at that point.

## Model Ports

Name      | Port   | Init  | Description
----------|--------|-------|---------------------------------------------------
`bus`     | Bus    | Known | Terminal bus voltage
`ifd`     | Input  | Known | Machine field current
`ir`      | Input  | Known | Machine terminal current, real component
`ii`      | Input  | Known | Machine terminal current, imaginary component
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

Symbol   | Units  | Description                           | Note
---------|--------|---------------------------------------|---------------------------------------------------------------------
$V_E$    | [p.u.] | Alternator voltage behind commutation | State 1 in Fig. 1
$V_C$    | [p.u.] | Filtered terminal voltage             | State 2 in Fig. 1
$x_B$    | [p.u.] | Regulator lead state                  | States 3 and 7 in Fig. 1
$x_N$    | [p.u.] | Regulator integral state              | State 4 in Fig. 1
$x_{BP}$ | [p.u.] | Stabilizer lead state                 | State 5 in Fig. 1
$x_P$    | [p.u.] | Stabilizer integral state             | State 6 in Fig. 1
$x_U$    | [p.u.] | Under-excitation integral state       | State 8 in Fig. 1
$x_O$    | [p.u.] | Over-excitation integral state        | State 9 in Fig. 1
$s_L$    | [-]    | Limiter activity                      | 1 when the under- or over-excitation limiter is in control of a gate
$s_B$    | [-]    | Boost source activity                 | 1 while the boost source is in service

#### Algebraic

Symbol            | Units  | Description                                 | Note
------------------|--------|---------------------------------------------|------------------------
$V_\mathrm{HC}$   | [p.u.] | Limited voltage reference                   | $V_\mathrm{HV1} + V_C$
$u_N$             | [p.u.] | Unlimited regulator output                  |
$u_U$             | [p.u.] | Unlimited under-excitation regulator output |
$u_O$             | [p.u.] | Unlimited over-excitation regulator output  |
$V_R$             | [p.u.] | Regulator output                            |
$V_\mathrm{HV2}$  | [p.u.] | High-value gate output                      |
$V_A$             | [p.u.] | Controller output                           |
$V_\mathrm{B1}$   | [p.u.] | Rectified voltage of the first source       |
$V_\mathrm{B2}$   | [p.u.] | Rectified voltage of the second source      |
$E_\mathrm{FE}$   | [p.u.] | Exciter field voltage                       |
$V_\mathrm{FE}$   | [p.u.] | Exciter field-current feedback              |
$V_\mathrm{rect}$ | [p.u.] | Rectifier output voltage                    |
$E_\mathrm{fd}$   | [p.u.] | Field voltage                               | Published through `efd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol            | Units  | Description                                        | Note
------------------|--------|----------------------------------------------------|------------------------------
$V_r$             | [p.u.] | Terminal voltage, real component                   | Bus input
$V_i$             | [p.u.] | Terminal voltage, imaginary component              | Bus input
$I_\mathrm{fd}$   | [p.u.] | Machine field current                              | Signal port `ifd`
$I_r$             | [p.u.] | Machine terminal current, real component           | Signal port `ir`; system base
$I_i$             | [p.u.] | Machine terminal current, imaginary component      | Signal port `ii`; system base
$V_\mathrm{ref}$  | [p.u.] | Voltage-control reference                          | Signal port `vref`
$V_S$             | [p.u.] | Stabilizer input signal                            | Signal port `vs`
$V_\mathrm{uel}$  | [p.u.] | Under-excitation limiter input                     | Signal port `vuel`
$V_\mathrm{oel}$  | [p.u.] | Over-excitation limiter input                      | Signal port `voel`
$V_\mathrm{scl}$  | [p.u.] | Stator-current limiter summation input             | Signal port `vscl`
$V_\mathrm{sclu}$ | [p.u.] | Stator-current limiter under-excitation gate input | Signal port `vscluel`
$V_\mathrm{sclo}$ | [p.u.] | Stator-current limiter over-excitation gate input  | Signal port `vscloel`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum), [`qramp`](../../../../CommonMath.md#quadratic-ramp).

The rectifier loading curve $f(I_N)$ is defined in
[Appendix A](#appendix-a-rectifier-loading).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  e_\Sigma &= V_\mathrm{ref} + s_{\mathrm{uel},1} V_\mathrm{uel} + s_{\mathrm{oel},1} V_\mathrm{oel} + s_{\mathrm{scl},1} V_\mathrm{scl} - V_C \\
  V_\mathrm{HG1} &= e_\Sigma + s_\mathrm{uel} s_{\mathrm{uel},2}\left[\text{max}(e_\Sigma, V_\mathrm{uel}) - e_\Sigma\right] \\
  V_\mathrm{HV1} &= V_\mathrm{HC} - V_C \\
  V_\mathrm{LG1} &= V_\mathrm{HV1} + s_\mathrm{oel} s_{\mathrm{oel},2}\left[\text{min}(V_\mathrm{HV1}, V_\mathrm{oel}) - V_\mathrm{HV1}\right] \\
  V_\mathrm{LV1} &= V_\mathrm{LG1} + s_\mathrm{sclo} s_{\mathrm{scl},2}\left[\text{min}(V_\mathrm{LG1}, V_\mathrm{sclo}) - V_\mathrm{LG1}\right] \\
  s_U &= s_\mathrm{uel} s_{\mathrm{uel},2}\,\sigma(V_\mathrm{uel} - e_\Sigma) \\
  s_O &= s_\mathrm{oel} s_{\mathrm{oel},2}\,\sigma(V_\mathrm{HV1} - V_\mathrm{oel}) \\
  e_R &= V_\mathrm{LV1} + \left[s_{\mathrm{vos},1} + s_{\mathrm{vos},2}(1 - s_L)\right] V_S \\
  w_R &= (1 + K_B) e_R - K_B x_B \\
  u_\mathrm{sel} &= u_N + s_U(u_U - u_N) \\
  V_\mathrm{HG2} &= V_R + s_\mathrm{uel} s_{\mathrm{uel},3}\left[\text{max}(V_R, V_\mathrm{uel}) - V_R\right] \\
  V_\mathrm{LG2} &= V_\mathrm{HV2} + s_\mathrm{oel} s_{\mathrm{oel},3}\left[\text{min}(V_\mathrm{HV2}, V_\mathrm{oel}) - V_\mathrm{HV2}\right] \\
  V_\mathrm{LV2} &= V_\mathrm{LG2} + s_\mathrm{sclo} s_{\mathrm{scl},3}\left[\text{min}(V_\mathrm{LG2}, V_\mathrm{sclo}) - V_\mathrm{LG2}\right] \\
  s_{U3} &= s_\mathrm{uel} s_{\mathrm{uel},3}\,\sigma(V_\mathrm{uel} - V_R) \\
  s_{O3} &= s_\mathrm{oel} s_{\mathrm{oel},3}\,\sigma(V_\mathrm{HV2} - V_\mathrm{oel}) \\
  e_P &= \left[s_{\mathrm{vos},2} s_L + s_{\mathrm{vos},3}\right] V_S \\
  w_P &= (1 + K_B) e_P - K_B x_{BP} \\
  u_P &= K_\mathrm{PA} w_P + x_P \\
  V_{\mathrm{E1},r} &= K_{P,r} V_r - K_{P,i} V_i - k_\mathrm{base}(K_{I,r} I_i + K_{I,i} I_r) + K_{P,0} \\
  V_{\mathrm{E1},i} &= K_{P,r} V_i + K_{P,i} V_r + k_\mathrm{base}(K_{I,r} I_r - K_{I,i} I_i) \\
  V_\mathrm{E1} &= \sqrt{V_{\mathrm{E1},r}^2 + V_{\mathrm{E1},i}^2} \\
  V_I &= K_\mathrm{BOOST} + \sqrt{K_\mathrm{I2}^2 k_\mathrm{base}^2(I_r^2 + I_i^2) + (V_I^{\min})^2}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_E + \text{awfe}\left(V_E, V_\mathrm{FE}, \dfrac{1}{T_E}(E_\mathrm{FE} - V_\mathrm{FE});\, V_E^{\min}, V_\mathrm{FE}^{\max}\right) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{x}_B + \dfrac{K_B}{T_B}(e_R - x_B) \\
  0 &= -\dot{x}_N + \text{antiwindup}\left(u_N, \dfrac{K_\mathrm{PA}}{T_\mathrm{IA}} w_R;\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -\dot{x}_{BP} + \dfrac{K_B}{T_B}(e_P - x_{BP}) \\
  0 &= -\dot{x}_P + \text{antiwindup}\left(u_P, \dfrac{K_\mathrm{PA}}{T_\mathrm{IA}} w_P;\, V_\mathrm{RS}^{\min}, V_\mathrm{RS}^{\max}\right) \\
  0 &= -\dot{x}_U + \text{antiwindup}\left(u_U, \dfrac{K_\mathrm{PU}}{T_\mathrm{IU}} w_R;\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -\dot{x}_O + \text{antiwindup}\left(u_O, \dfrac{K_\mathrm{PO}}{T_\mathrm{IO}} e_R;\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -\dot{s}_L + \dfrac{1}{T_L}\left[1 - (1 - s_U - s_{U3})(1 - s_O - s_{O3}) - s_L\right] \\
  0 &= -\dot{s}_B + \dfrac{1}{T_L}\left[s_\mathrm{boost}\,\sigma(V_\mathrm{BOOST} - E_C) - s_B\right]
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_\mathrm{HC} + V_C + V_\mathrm{HG1} + s_\mathrm{sclu} s_{\mathrm{scl},2}\left[\text{max}(V_\mathrm{HG1}, V_\mathrm{sclu}) - V_\mathrm{HG1}\right] \\
  0 &= -u_N + K_\mathrm{PA} w_R + x_N \\
  0 &= -u_U + K_\mathrm{PU} w_R + x_U \\
  0 &= -u_O + K_\mathrm{PO} e_R + x_O \\
  0 &= -V_R + \text{clamp}\left(u_\mathrm{sel} + s_O(u_O - u_\mathrm{sel});\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -V_\mathrm{HV2} + V_\mathrm{HG2} + s_\mathrm{sclu} s_{\mathrm{scl},3}\left[\text{max}(V_\mathrm{HG2}, V_\mathrm{sclu}) - V_\mathrm{HG2}\right] \\
  0 &= -V_A + \text{clamp}\left(V_\mathrm{LV2} + \text{clamp}(u_P;\, V_\mathrm{RS}^{\min}, V_\mathrm{RS}^{\max});\, V_A^{\min}, V_A^{\max}\right) \\
  0 &= -V_\mathrm{B1} + \text{min}\left(V_\mathrm{E1} f\!\left(\dfrac{K_\mathrm{C1} V_\mathrm{FE}}{V_\mathrm{E1}}\right), V_\mathrm{B1}^{\max}\right) \\
  0 &= -V_\mathrm{B2} + \text{min}\left(V_I f\!\left(\dfrac{K_\mathrm{C2} V_\mathrm{FE}}{V_I}\right), V_\mathrm{B2}^{\max}\right) \\
  0 &= -E_\mathrm{FE} + V_A V_\mathrm{B1} + s_B V_\mathrm{B2} \\
  0 &= -V_\mathrm{FE} + K_E V_E + S_B\,\text{qramp}(V_E - S_A) + K_D I_\mathrm{fd} \\
  0 &= -V_\mathrm{rect} + V_E f\!\left(\dfrac{K_C I_\mathrm{fd}}{V_E}\right) \\
  0 &= -E_\mathrm{fd} + V_\mathrm{rect}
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
$I_r$             | [p.u.] | `ir`      | Machine terminal current, real component           | 0.0
$I_i$             | [p.u.] | `ii`      | Machine terminal current, imaginary component      | 0.0
$V_S$             | [p.u.] | `vs`      | Stabilizer input signal                            | 0.0
$V_\mathrm{uel}$  | [p.u.] | `vuel`    | Under-excitation limiter input                     | 0.0
$V_\mathrm{oel}$  | [p.u.] | `voel`    | Over-excitation limiter input                      | 0.0
$V_\mathrm{scl}$  | [p.u.] | `vscl`    | Stator-current limiter summation input             | 0.0
$V_\mathrm{sclu}$ | [p.u.] | `vscluel` | Stator-current limiter under-excitation gate input | 0.0
$V_\mathrm{sclo}$ | [p.u.] | `vscloel` | Stator-current limiter over-excitation gate input  | 0.0
$V_\mathrm{ref}$  | [p.u.] | `vref`    | Voltage-control reference                          | 0.0
$V_E$             | [p.u.] | `ve`      | Alternator voltage behind commutation              |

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
  V_\mathrm{rect} &\leftarrow V_E f\!\left(\dfrac{K_C I_\mathrm{fd}}{V_E}\right) \\
  V_\mathrm{FE} &\leftarrow K_E V_E + S_B\,\text{qramp}(V_E - S_A) + K_D I_\mathrm{fd} \\
  V_{\mathrm{E1},i} &\leftarrow K_{P,r} V_i + K_{P,i} V_r + k_\mathrm{base}(K_{I,r} I_r - K_{I,i} I_i) \\
  V_{\mathrm{E1},r} &\leftarrow K_{P,r} V_r - K_{P,i} V_i - k_\mathrm{base}(K_{I,r} I_i + K_{I,i} I_r) + K_{P,0} \\
  V_\mathrm{E1} &\leftarrow \sqrt{V_{\mathrm{E1},r}^2 + V_{\mathrm{E1},i}^2} \\
  V_\mathrm{B1} &\leftarrow \text{min}\left(V_\mathrm{E1} f\!\left(\dfrac{K_\mathrm{C1} V_\mathrm{FE}}{V_\mathrm{E1}}\right), V_\mathrm{B1}^{\max}\right) \\
  V_I &\leftarrow K_\mathrm{BOOST} + \sqrt{K_\mathrm{I2}^2 k_\mathrm{base}^2(I_r^2 + I_i^2) + (V_I^{\min})^2} \\
  V_\mathrm{B2} &\leftarrow \text{min}\left(V_I f\!\left(\dfrac{K_\mathrm{C2} V_\mathrm{FE}}{V_I}\right), V_\mathrm{B2}^{\max}\right) \\
  s_B &\leftarrow s_\mathrm{boost}\,\sigma(V_\mathrm{BOOST} - E_C) \\
  V_C &\leftarrow E_C \\
  e_\Sigma &\leftarrow V_\mathrm{ref} + s_{\mathrm{uel},1} V_\mathrm{uel} + s_{\mathrm{oel},1} V_\mathrm{oel} + s_{\mathrm{scl},1} V_\mathrm{scl} - V_C \\
  V_\mathrm{HG1} &\leftarrow e_\Sigma + s_\mathrm{uel} s_{\mathrm{uel},2}\left[\text{max}(e_\Sigma, V_\mathrm{uel}) - e_\Sigma\right] \\
  V_\mathrm{HC} &\leftarrow V_C + V_\mathrm{HG1} + s_\mathrm{sclu} s_{\mathrm{scl},2}\left[\text{max}(V_\mathrm{HG1}, V_\mathrm{sclu}) - V_\mathrm{HG1}\right] \\
  E_\mathrm{FE} &\leftarrow V_\mathrm{FE} \\
  V_A &\leftarrow \dfrac{E_\mathrm{FE} - s_B V_\mathrm{B2}}{V_\mathrm{B1}} \\
  x_{BP} &\leftarrow 0 \\
  x_{BP}, x_P &\leftarrow 0 \\
  V_\mathrm{HV2} &\leftarrow V_A - \text{clamp}(0;\, V_\mathrm{RS}^{\min}, V_\mathrm{RS}^{\max}) \\
  V_R &\leftarrow V_\mathrm{HV2} \\
  V_\mathrm{HV1} &\leftarrow V_\mathrm{HC} - V_C \\
  s_O &\leftarrow s_\mathrm{oel} s_{\mathrm{oel},2}\,\sigma(V_\mathrm{HV1} - V_\mathrm{oel}) \\
  s_{O3} &\leftarrow s_\mathrm{oel} s_{\mathrm{oel},3}\,\sigma(V_\mathrm{HV2} - V_\mathrm{oel}) \\
  s_U &\leftarrow s_\mathrm{uel} s_{\mathrm{uel},2}\,\sigma(V_\mathrm{uel} - e_\Sigma) \\
  s_{U3} &\leftarrow s_\mathrm{uel} s_{\mathrm{uel},3}\,\sigma(V_\mathrm{uel} - V_R) \\
  s_L &\leftarrow 1 - (1 - s_U - s_{U3})(1 - s_O - s_{O3}) \\
  x_N &\leftarrow V_R \\
  x_U, x_O &\leftarrow x_N \\
  V_\mathrm{LG1} &\leftarrow V_\mathrm{HV1} + s_\mathrm{oel} s_{\mathrm{oel},2}\left[\text{min}(V_\mathrm{HV1}, V_\mathrm{oel}) - V_\mathrm{HV1}\right] \\
  V_\mathrm{LV1} &\leftarrow V_\mathrm{LG1} + s_\mathrm{sclo} s_{\mathrm{scl},2}\left[\text{min}(V_\mathrm{LG1}, V_\mathrm{sclo}) - V_\mathrm{LG1}\right] \\
  e_R &\leftarrow V_\mathrm{LV1} + \left[s_{\mathrm{vos},1} + s_{\mathrm{vos},2}(1 - s_L)\right] V_S \\
  u_O &\leftarrow K_\mathrm{PO} e_R + x_O \\
  x_B &\leftarrow 0 \\
  w_R &\leftarrow (1 + K_B) e_R - K_B x_B \\
  u_N &\leftarrow K_\mathrm{PA} w_R + x_N \\
  u_U &\leftarrow K_\mathrm{PU} w_R + x_U
\end{aligned}
```

## Monitors

Monitor | Units  | Description                            | Note
--------|--------|----------------------------------------|----------------
`efd`   | [p.u.] | Field-voltage output                   | $E_\mathrm{fd}$
`ve`    | [p.u.] | Alternator voltage behind commutation  | $V_E$
`efe`   | [p.u.] | Exciter field voltage                  | $E_\mathrm{FE}$
`vfe`   | [p.u.] | Exciter field-current feedback         | $V_\mathrm{FE}$
`vr`    | [p.u.] | Regulator output                       | $V_R$
`va`    | [p.u.] | Controller output                      | $V_A$
`vb1`   | [p.u.] | Rectified voltage of the first source  | $V_\mathrm{B1}$
`vb2`   | [p.u.] | Rectified voltage of the second source | $V_\mathrm{B2}$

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

## Appendix B: Alternator Voltage Limits

```math
\begin{aligned}
  \text{awfe}(V_E, V_\mathrm{FE}, f;\, V_E^{\min}, V_\mathrm{FE}^{\max}) =
    \begin{cases}
      \text{max}(f, 0) & V_E \le V_E^{\min} \\
      \text{min}(f, 0) & V_\mathrm{FE} \ge V_\mathrm{FE}^{\max} \\
      f & \text{otherwise}
    \end{cases}
\end{aligned}
```

The condition $V_\mathrm{FE} \ge V_\mathrm{FE}^{\max}$ is the upper limit
$V_E \ge \dfrac{V_\mathrm{FE}^{\max} - K_D I_\mathrm{fd}}{K_E + S_E(V_E)}$ of Fig. 1.
The model evaluates the rule as
$\left[ab + (1 - b)\,\sigma(-f) + (1 - a)\,\sigma(f)\right] f$ with
$a = \text{above}(V_E; V_E^{\min})$, $b = \text{below}(V_\mathrm{FE}; V_\mathrm{FE}^{\max})$, and the
smooth [`above`](../../../../CommonMath.md#above),
[`below`](../../../../CommonMath.md#below), and
[$\sigma$](../../../../CommonMath.md#logistic-function).
