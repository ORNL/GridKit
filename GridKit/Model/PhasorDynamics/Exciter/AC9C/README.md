# AC9C

AC9C is the IEEE 421.5-2016 excitation-system model with a PID voltage
regulator, an inner field-current regulator, a thyristor or chopper power
stage, voltage and current power sources, a rotating alternator, and an
uncontrolled rectifier.

## Notes

- The rule $\text{awfe}$ is defined in [Appendix
  B](#appendix-b-alternator-voltage-limits). It blocks motion beyond a limit;
  it does not bring $V_E$ back when $I_\mathrm{fd}$ moves the limit past it.
- `vscl` is the summation signal of the stator-current limiter; `vscluel` and
  `vscloel` are its take-over signals.
- The thyristor stage passes $V_\mathrm{CT}$; the chopper stage gives
  $V_\mathrm{CT}$ above $V_\mathrm{lim1}$, zero between the thresholds, and
  $-V_\mathrm{FW}$ below $V_\mathrm{lim2}$.

## Block Diagram

![AC9C exciter block diagram](../../../../../docs/Figures/PhasorDynamics/AC9C/diagram.png)

Figure 1: AC9C exciter model. Figure courtesy of the
[PowerWorld AC9C model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20AC9C.htm).

## Model Parameters

Symbol                  | Units     | JSON      | Description                                    | Typical Value | Note
------------------------|-----------|-----------|------------------------------------------------|---------------|----------------------------------------------------
$S^\mathrm{rate}$       | [MVA]     | `mva`     | Machine power base                             | 100.0         | Machine rating
$I_\mathrm{oel}$        | [integer] | `OEL`     | Over-excitation limiter input location         | 1             | 0: ignored, 1: error sum, 2: low-value gate
$I_\mathrm{uel}$        | [integer] | `UEL`     | Under-excitation limiter input location        | 1             | 0: ignored, 1: error sum, 2: high-value gate
$I_\mathrm{scl}$        | [integer] | `SCL`     | Stator-current limiter input location          | 1             | 0: ignored, 1: error sum, 2: gates
$S_\mathrm{W1}$         | [integer] | `SW1`     | Power source selector                          | 1             | 1: terminal voltage and current, 2: constant source
$T_R$                   | [s]       | `Tr`      | Voltage transducer time constant               | 0.0           |
$K_\mathrm{PR}$         | [p.u.]    | `Kpr`     | Voltage-regulator proportional gain            | 10.0          |
$K_\mathrm{IR}$         | [p.u./s]  | `Kir`     | Voltage-regulator integral gain                | 10.0          |
$K_\mathrm{DR}$         | [s]       | `Kdr`     | Voltage-regulator derivative gain              | 0.0           |
$T_\mathrm{DR}$         | [s]       | `Tdr`     | Voltage-regulator derivative time constant     | 0.0           |
$V_\mathrm{PID}^{\max}$ | [p.u.]    | `Vpidmax` | Maximum PID regulator output                   | 2.0           |
$V_\mathrm{PID}^{\min}$ | [p.u.]    | `Vpidmin` | Minimum PID regulator output                   | 0.0           |
$K_\mathrm{PA}$         | [p.u.]    | `KPA`     | Field-current regulator proportional gain      | 4.0           |
$K_\mathrm{IA}$         | [p.u./s]  | `KIA`     | Field-current regulator integral gain          | 10.0          |
$V_A^{\max}$            | [p.u.]    | `VaMax`   | Maximum field-current regulator output         | 1.0           |
$V_A^{\min}$            | [p.u.]    | `VaMin`   | Minimum field-current regulator output         | -1.0          |
$K_A$                   | [p.u.]    | `Ka`      | Amplifier gain                                 | 1.0           |
$T_A$                   | [s]       | `Ta`      | Amplifier time constant                        | 0.01          |
$V_R^{\max}$            | [p.u.]    | `Vrmax`   | Maximum amplifier output                       | 1.0           |
$V_R^{\min}$            | [p.u.]    | `Vrmin`   | Minimum amplifier output                       | -1.0          |
$K_F$                   | [p.u.]    | `KF`      | Exciter field-current feedback gain            | 0.2           |
$T_F$                   | [s]       | `Tf`      | Exciter field-current feedback time constant   | 0.01          |
$K_\mathrm{FW}$         | [p.u.]    | `KFW`     | Freewheeling voltage gain                      | 1.0           |
$V_\mathrm{FW}^{\max}$  | [p.u.]    | `VFWmax`  | Maximum freewheeling voltage                   | 10.0          |
$V_\mathrm{FW}^{\min}$  | [p.u.]    | `VFWmin`  | Minimum freewheeling voltage                   | 0.0           |
$S_\mathrm{CT}$         | [integer] | `SCT`     | Power stage selector                           | 1             | 0: chopper converter, otherwise thyristor bridge
$K_C$                   | [p.u.]    | `KC`      | Rectifier loading factor                       | 0.18          |
$K_D$                   | [p.u.]    | `Kd`      | Demagnetizing factor                           | 0.02          |
$K_E$                   | [p.u.]    | `Ke`      | Exciter field resistance constant              | 1.0           |
$T_E$                   | [s]       | `Te`      | Exciter time constant                          | 1.1           |
$V_\mathrm{FE}^{\max}$  | [p.u.]    | `Vfemax`  | Maximum exciter field-current feedback         | 6.9           |
$V_E^{\min}$            | [p.u.]    | `Vemin`   | Minimum alternator voltage                     | 0.0           |
$E_1$                   | [p.u.]    | `E1`      | First saturation voltage point                 | 6.3           |
$S_E(E_1)$              | [p.u.]    | `SE1`     | Saturation coefficient at E1                   | 0.44          |
$E_2$                   | [p.u.]    | `E2`      | Second saturation voltage point                | 3.02          |
$S_E(E_2)$              | [p.u.]    | `SE2`     | Saturation coefficient at E2                   | 0.075         |
$K_P$                   | [p.u.]    | `KP`      | Potential source gain                          | 5.0           |
$K_I$                   | [p.u.]    | `KI1`     | Current gain of the first source               | 0.0           |
$K_\mathrm{I2}$         | [p.u.]    | `KI2`     | Current gain of the second source              | 0.0           |
$K_\mathrm{C1}$         | [p.u.]    | `KC1`     | Potential source rectifier loading factor      | 0.0           |
$K_\mathrm{C2}$         | [p.u.]    | `KC2`     | Current source rectifier loading factor        | 0.0           |
$X_L$                   | [p.u.]    | `XL`      | Potential source reactance                     | 0.0           |
$\theta_P$              | [deg]     | `ThetaP`  | Potential source phase angle                   | 0.0           |
$V_\mathrm{B1}^{\max}$  | [p.u.]    | `VbMax1`  | Maximum rectified voltage of the first source  | 12.0          |
$V_\mathrm{B2}^{\max}$  | [p.u.]    | `VbMax2`  | Maximum rectified voltage of the second source | 5.0           |
$V_\mathrm{lim1}$       | [p.u.]    | `Vlim1`   | Upper threshold of the chopper stage           | 0.0           |
$V_\mathrm{lim2}$       | [p.u.]    | `Vlim2`   | Lower threshold of the chopper stage           | -0.1          |
$s_\mathrm{spd}$        | [boolean] | `Spdmlt`  | Speed-multiplier flag                          | `false`       |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_\mathrm{DR}, T_A, T_F, T_E\} \\
  S^\mathrm{rate} &> 0 \\
  K_C, K_P, K_I, K_\mathrm{I2}, K_\mathrm{C1}, K_\mathrm{C2} &\ge 0 \\
  s_\mathrm{spd} &\in \{0, 1\} \\
  \lvert K_\mathrm{PR}\rvert + \lvert K_\mathrm{IR}\rvert &> 0 \\
  \lvert K_\mathrm{PA}\rvert + \lvert K_\mathrm{IA}\rvert &> 0 \\
  K_A &> 0 \\
  K_P &> 0 \\
  V_\mathrm{B1}^{\max} &> 0 \\
  V_\mathrm{PID}^{\min} &< V_\mathrm{PID}^{\max} \\
  V_A^{\min} &< V_A^{\max} \\
  V_R^{\min} &< V_R^{\max} \\
  V_\mathrm{FW}^{\min} &< V_\mathrm{FW}^{\max} \\
  V_\mathrm{lim2} &< V_\mathrm{lim1} \\
  I_\mathrm{oel} &\in \{0, 1, 2\} \\
  I_\mathrm{uel} &\in \{0, 1, 2\} \\
  I_\mathrm{scl} &\in \{0, 1, 2\} \\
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
  s_{\mathrm{uel},k} &= \begin{cases} 1 & I_\mathrm{uel} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2\} \\
  s_{\mathrm{oel},k} &= \begin{cases} 1 & I_\mathrm{oel} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2\} \\
  s_{\mathrm{scl},k} &= \begin{cases} 1 & I_\mathrm{scl} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2\} \\
  s_1 &= \begin{cases} 1 & S_\mathrm{W1} = 1\\ 0 & \text{otherwise} \end{cases} \\
  K_{P,r} &= s_1 K_P \cos\left(\dfrac{\pi}{180}\theta_P\right) \\
  K_{P,i} &= s_1 K_P \sin\left(\dfrac{\pi}{180}\theta_P\right) \\
  K_{I,r} &= s_1 K_I + K_{P,r} X_L \\
  K_{I,i} &= K_{P,i} X_L \\
  K_{P,0} &= (1 - s_1) K_P \\
  s_\mathrm{ct} &= \begin{cases} 1 & S_\mathrm{CT} \ne 0\\ 0 & \text{otherwise} \end{cases} \\
  V_I^{\min} &= 0.001 \\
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
`speed`   | Input  | Known | Machine speed deviation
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

Symbol          | Units  | Description                            | Note
----------------|--------|----------------------------------------|------------------
$V_E$           | [p.u.] | Alternator voltage behind commutation  | State 1 in Fig. 1
$V_C$           | [p.u.] | Filtered terminal voltage              | State 2 in Fig. 1
$x_D$           | [p.u.] | PID regulator derivative state         | State 3 in Fig. 1
$x_R$           | [p.u.] | PID regulator integral state           | State 4 in Fig. 1
$V_\mathrm{RA}$ | [p.u.] | Amplifier output                       | State 5 in Fig. 1
$x_A$           | [p.u.] | Field-current regulator integral state | State 6 in Fig. 1
$V_F$           | [p.u.] | Exciter field-current feedback signal  | State 7 in Fig. 1

#### Algebraic

Symbol            | Units  | Description                            | Note
------------------|--------|----------------------------------------|------------------------
$V_\mathrm{PID}$  | [p.u.] | Field-current reference                |
$V_\mathrm{AVR}$  | [p.u.] | Field-current regulator output         |
$V_\mathrm{B1}$   | [p.u.] | Rectified voltage of the first source  |
$V_\mathrm{B2}$   | [p.u.] | Rectified voltage of the second source |
$E_\mathrm{FE}$   | [p.u.] | Exciter field voltage                  |
$V_\mathrm{FE}$   | [p.u.] | Exciter field-current feedback         |
$V_\mathrm{rect}$ | [p.u.] | Rectifier output voltage               |
$E_\mathrm{fd}$   | [p.u.] | Field voltage                          | Published through `efd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol            | Units  | Description                                        | Note
------------------|--------|----------------------------------------------------|------------------------------
$V_r$             | [p.u.] | Terminal voltage, real component                   | Bus input
$V_i$             | [p.u.] | Terminal voltage, imaginary component              | Bus input
$\omega$          | [p.u.] | Machine speed deviation                            | Signal port `speed`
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

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`below`](../../../../CommonMath.md#below), [`clamp`](../../../../CommonMath.md#clamp), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum), [`qramp`](../../../../CommonMath.md#quadratic-ramp).

The rectifier loading curve $f(I_N)$ is defined in
[Appendix A](#appendix-a-rectifier-loading).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  e_V &= V_\mathrm{ref} + V_S + s_{\mathrm{uel},1} V_\mathrm{uel} + s_{\mathrm{oel},1} V_\mathrm{oel} + s_{\mathrm{scl},1} V_\mathrm{scl} - V_C \\
  u_\mathrm{PID} &= K_\mathrm{PR} e_V + x_R + \dfrac{K_\mathrm{DR}}{T_\mathrm{DR}}(e_V - x_D) \\
  e_\mathrm{F} &= V_\mathrm{PID} - V_F \\
  V_\mathrm{HG} &= e_\mathrm{F} + s_\mathrm{uel} s_{\mathrm{uel},2}\left[\text{max}(e_\mathrm{F}, V_\mathrm{uel}) - e_\mathrm{F}\right] \\
  V_\mathrm{HV} &= V_\mathrm{HG} + s_\mathrm{sclu} s_{\mathrm{scl},2}\left[\text{max}(V_\mathrm{HG}, V_\mathrm{sclu}) - V_\mathrm{HG}\right] \\
  V_\mathrm{LG} &= V_\mathrm{HV} + s_\mathrm{oel} s_{\mathrm{oel},2}\left[\text{min}(V_\mathrm{HV}, V_\mathrm{oel}) - V_\mathrm{HV}\right] \\
  V_\mathrm{LV} &= V_\mathrm{LG} + s_\mathrm{sclo} s_{\mathrm{scl},2}\left[\text{min}(V_\mathrm{LG}, V_\mathrm{sclo}) - V_\mathrm{LG}\right] \\
  u_A &= K_\mathrm{PA} V_\mathrm{LV} + x_A \\
  V_{\mathrm{E1},r} &= K_{P,r} V_r - K_{P,i} V_i - k_\mathrm{base}(K_{I,r} I_i + K_{I,i} I_r) + K_{P,0} \\
  V_{\mathrm{E1},i} &= K_{P,r} V_i + K_{P,i} V_r + k_\mathrm{base}(K_{I,r} I_r - K_{I,i} I_i) \\
  V_\mathrm{E1} &= \sqrt{V_{\mathrm{E1},r}^2 + V_{\mathrm{E1},i}^2} \\
  V_I &= \sqrt{K_\mathrm{I2}^2 k_\mathrm{base}^2(I_r^2 + I_i^2) + (V_I^{\min})^2} \\
  V_\mathrm{CT} &= V_\mathrm{RA} V_\mathrm{B1} \\
  V_\mathrm{FW} &= \text{clamp}(K_\mathrm{FW} V_\mathrm{FE};\, V_\mathrm{FW}^{\min}, V_\mathrm{FW}^{\max}) \\
  V_R &= s_\mathrm{ct} V_\mathrm{CT} + (1 - s_\mathrm{ct})\left[\text{above}(V_\mathrm{AVR}; V_\mathrm{lim1})\,V_\mathrm{CT} - \text{below}(V_\mathrm{AVR}; V_\mathrm{lim2})\,V_\mathrm{FW}\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_E + \text{awfe}\left(V_E, V_\mathrm{FE}, \dfrac{1}{T_E}(E_\mathrm{FE} - V_\mathrm{FE});\, V_E^{\min}, V_\mathrm{FE}^{\max}\right) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{x}_D + \dfrac{1}{T_\mathrm{DR}}(e_V - x_D) \\
  0 &= -\dot{x}_R + \text{antiwindup}(u_\mathrm{PID}, K_\mathrm{IR} e_V;\, V_\mathrm{PID}^{\min}, V_\mathrm{PID}^{\max}) \\
  0 &= -\dot{V}_\mathrm{RA} + \text{antiwindup}\left(V_\mathrm{RA}, \dfrac{1}{T_A}(K_A V_\mathrm{AVR} - V_\mathrm{RA});\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -\dot{x}_A + \text{antiwindup}(u_A, K_\mathrm{IA} V_\mathrm{LV};\, V_A^{\min}, V_A^{\max}) \\
  0 &= -\dot{V}_F + \dfrac{1}{T_F}(K_F V_\mathrm{FE} - V_F)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_\mathrm{PID} + \text{clamp}(u_\mathrm{PID};\, V_\mathrm{PID}^{\min}, V_\mathrm{PID}^{\max}) \\
  0 &= -V_\mathrm{AVR} + \text{clamp}(u_A;\, V_A^{\min}, V_A^{\max}) \\
  0 &= -V_\mathrm{B1} + \text{min}\left(V_\mathrm{E1} f\!\left(\dfrac{K_\mathrm{C1} V_\mathrm{FE}}{V_\mathrm{E1}}\right), V_\mathrm{B1}^{\max}\right) \\
  0 &= -V_\mathrm{B2} + \text{min}\left(V_I f\!\left(\dfrac{K_\mathrm{C2} V_\mathrm{FE}}{V_I}\right), V_\mathrm{B2}^{\max}\right) \\
  0 &= -E_\mathrm{FE} + V_R + V_\mathrm{B2} \\
  0 &= -V_\mathrm{FE} + K_E V_E + S_B\,\text{qramp}(V_E - S_A) + K_D I_\mathrm{fd} \\
  0 &= -V_\mathrm{rect} + V_E f\!\left(\dfrac{K_C I_\mathrm{fd}}{V_E}\right) \\
  0 &= -E_\mathrm{fd} + (1 + s_\mathrm{spd}\omega) V_\mathrm{rect}
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol            | Units  | JSON      | Description                                        | Default
------------------|--------|-----------|----------------------------------------------------|--------
$E_\mathrm{fd}$   | [p.u.] | `efd`     | Field-voltage output                               |
$\omega$          | [p.u.] | `speed`   | Machine speed deviation                            | 0.0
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
  V_I &\leftarrow \sqrt{K_\mathrm{I2}^2 k_\mathrm{base}^2(I_r^2 + I_i^2) + (V_I^{\min})^2} \\
  V_\mathrm{B2} &\leftarrow \text{min}\left(V_I f\!\left(\dfrac{K_\mathrm{C2} V_\mathrm{FE}}{V_I}\right), V_\mathrm{B2}^{\max}\right) \\
  V_F &\leftarrow K_F V_\mathrm{FE} \\
  V_C &\leftarrow E_C \\
  e_V &\leftarrow V_\mathrm{ref} + V_S + s_{\mathrm{uel},1} V_\mathrm{uel} + s_{\mathrm{oel},1} V_\mathrm{oel} + s_{\mathrm{scl},1} V_\mathrm{scl} - V_C \\
  x_D &\leftarrow e_V \\
  E_\mathrm{FE} &\leftarrow V_\mathrm{FE} \\
  V_\mathrm{AVR} &\leftarrow \dfrac{E_\mathrm{FE} - V_\mathrm{B2}}{K_A V_\mathrm{B1}} \\
  V_\mathrm{RA} &\leftarrow \min\left(\max\left(K_A V_\mathrm{AVR}, V_R^{\min}\right), V_R^{\max}\right) \\
  u_A &\leftarrow V_\mathrm{AVR} \\
  x_A &\leftarrow \begin{cases} u_A & K_\mathrm{IA} \ne 0 \\ 0 & K_\mathrm{IA} = 0 \end{cases} \\
  V_\mathrm{HV} &\leftarrow \begin{cases} 0 & K_\mathrm{IA} \ne 0 \\ \dfrac{u_A}{K_\mathrm{PA}} & K_\mathrm{IA} = 0 \end{cases} \\
  e_\mathrm{F} &\leftarrow V_\mathrm{HV} \\
  V_\mathrm{PID} &\leftarrow e_\mathrm{F} + V_F \\
  u_\mathrm{PID} &\leftarrow V_\mathrm{PID} \\
  x_R &\leftarrow u_\mathrm{PID} - K_\mathrm{PR} e_V
\end{aligned}
```

A limited state starts within its limits.

## Monitors

Monitor | Units  | Description                            | Note
--------|--------|----------------------------------------|-----------------
`efd`   | [p.u.] | Field-voltage output                   | $E_\mathrm{fd}$
`ve`    | [p.u.] | Alternator voltage behind commutation  | $V_E$
`efe`   | [p.u.] | Exciter field voltage                  | $E_\mathrm{FE}$
`vfe`   | [p.u.] | Exciter field-current feedback         | $V_\mathrm{FE}$
`vpid`  | [p.u.] | Field-current reference                | $V_\mathrm{PID}$
`vavr`  | [p.u.] | Field-current regulator output         | $V_\mathrm{AVR}$
`vr`    | [p.u.] | Amplifier output                       | $V_\mathrm{RA}$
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
