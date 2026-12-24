# DC4C

DC4C is the IEEE 421.5-2016 excitation-system model of a DC commutator exciter
with a PID voltage regulator, an amplifier supplied from a potential, compound,
or constant source, and selectable limiter input locations.

## Notes

- Limiter signals at the summing junction are added to the voltage error, so an
  over-excitation limiter must supply a negative signal there.
- `vscl` is the summation signal of the stator-current limiter; `vscluel` and
  `vscloel` are its take-over signals.
- `Ke` is used as given; a value of 0 is not replaced by a calculated one.

## Block Diagram

![DC4C exciter block diagram](../../../../../docs/Figures/PhasorDynamics/DC4C/diagram.png)

Figure 1: DC4C exciter model. Figure courtesy of the
[PowerWorld DC4C model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20DC4C.htm).

## Model Parameters

Symbol                 | Units     | JSON     | Description                                | Typical Value | Note
-----------------------|-----------|----------|--------------------------------------------|---------------|----------------------------------------------------
$S^\mathrm{rate}$      | [MVA]     | `mva`    | Machine power base                         | 100.0         | Machine rating
$I_\mathrm{oel}$       | [integer] | `OEL`    | Over-excitation limiter input location     | 1             | 0: ignored, 1: error sum, 2: low-value gate
$I_\mathrm{uel}$       | [integer] | `UEL`    | Under-excitation limiter input location    | 1             | 0: ignored, 1: error sum, 2: high-value gate
$I_\mathrm{scl}$       | [integer] | `SCL`    | Stator-current limiter input location      | 1             | 0: ignored, 1: error sum, 2: gates
$S_\mathrm{W1}$        | [integer] | `SW1`    | Power source selector                      | 1             | 1: terminal voltage and current, 2: constant source
$T_R$                  | [s]       | `Tr`     | Voltage transducer time constant           | 0.0           |
$K_\mathrm{PR}$        | [p.u.]    | `Kpr`    | Voltage-regulator proportional gain        | 80.0          |
$K_\mathrm{IR}$        | [p.u./s]  | `Kir`    | Voltage-regulator integral gain            | 20.0          |
$K_\mathrm{DR}$        | [s]       | `KDR`    | Voltage-regulator derivative gain          | 20.0          |
$T_\mathrm{DR}$        | [s]       | `TDR`    | Voltage-regulator derivative time constant | 0.01          |
$V_R^{\max}$           | [p.u.]    | `Vrmax`  | Maximum amplifier output                   | 2.7           |
$V_R^{\min}$           | [p.u.]    | `Vrmin`  | Minimum amplifier output                   | -0.9          |
$K_A$                  | [p.u.]    | `Ka`     | Amplifier gain                             | 1.0           |
$T_A$                  | [s]       | `Ta`     | Amplifier time constant                    | 0.2           |
$K_E$                  | [p.u.]    | `Ke`     | Exciter field resistance constant          | 1.0           |
$T_E$                  | [s]       | `Te`     | Exciter time constant                      | 0.8           |
$K_F$                  | [p.u.]    | `Kf`     | Rate feedback gain                         | 0.0           |
$T_F$                  | [s]       | `Tf`     | Rate feedback time constant                | 1.0           |
$E_\mathrm{fd}^{\min}$ | [p.u.]    | `Vemin`  | Minimum exciter voltage                    | 0.0           |
$E_1$                  | [p.u.]    | `E1`     | First saturation voltage point             | 1.75          |
$S_E(E_1)$             | [p.u.]    | `SE1`    | Saturation coefficient at E1               | 0.08          |
$E_2$                  | [p.u.]    | `E2`     | Second saturation voltage point            | 2.33          |
$S_E(E_2)$             | [p.u.]    | `SE2`    | Saturation coefficient at E2               | 0.27          |
$K_P$                  | [p.u.]    | `Kp`     | Potential source gain                      | 1.0           |
$K_I$                  | [p.u.]    | `Ki`     | Current source gain                        | 0.0           |
$X_L$                  | [p.u.]    | `XL`     | Potential source reactance                 | 0.0           |
$\theta_P$             | [deg]     | `ThetaP` | Potential source phase angle               | 0.0           |
$K_\mathrm{C1}$        | [p.u.]    | `KC1`    | Rectifier loading factor                   | 0.0           |
$V_B^{\max}$           | [p.u.]    | `Vbmax`  | Maximum rectified source voltage           | 1.25          |
$s_\mathrm{spd}$       | [boolean] | `Spdmlt` | Speed-multiplier flag                      | `false`       |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_\mathrm{DR}, T_A, T_E, T_F\} \\
  S^\mathrm{rate} &> 0 \\
  K_\mathrm{IR}, K_P, K_I, K_\mathrm{C1} &\ge 0 \\
  s_\mathrm{spd} &\in \{0, 1\} \\
  I_\mathrm{oel} &\in \{0, 1, 2\} \\
  I_\mathrm{uel} &\in \{0, 1, 2\} \\
  I_\mathrm{scl} &\in \{0, 1, 2\} \\
  K_A &> 0 \\
  \lvert K_\mathrm{PR}\rvert + K_\mathrm{IR} &> 0 \\
  V_R^{\min} &< V_R^{\max} \\
  S_\mathrm{W1} &\in \{1, 2\} \\
  K_P + s_\mathrm{W1} K_I &> 0 \\
  V_B^{\max} &> 0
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
  s_{\mathrm{oel},k} &= \begin{cases} 1 & I_\mathrm{oel} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2\} \\
  s_{\mathrm{uel},k} &= \begin{cases} 1 & I_\mathrm{uel} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2\} \\
  s_{\mathrm{scl},k} &= \begin{cases} 1 & I_\mathrm{scl} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2\} \\
  K_{P,r} &= K_P \cos\left(\dfrac{\pi}{180}\theta_P\right) \\
  K_{P,i} &= K_P \sin\left(\dfrac{\pi}{180}\theta_P\right) \\
  K_{I,r} &= K_I + K_{P,r} X_L \\
  K_{I,i} &= K_{P,i} X_L \\
  s_\mathrm{W1} &= \begin{cases} 1 & S_\mathrm{W1} = 1\\ 0 & \text{otherwise} \end{cases} \\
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

Symbol           | Units  | Description                                 | Note
-----------------|--------|---------------------------------------------|------------------
$E_\mathrm{fd}'$ | [p.u.] | Exciter voltage before the speed multiplier | State 1 in Fig. 1
$V_C$            | [p.u.] | Filtered terminal voltage                   | State 2 in Fig. 1
$x_I$            | [p.u.] | Regulator integral state                    | State 3 in Fig. 1
$x_D$            | [p.u.] | Regulator derivative state                  | State 4 in Fig. 1
$V_R$            | [p.u.] | Amplifier output                            | State 5 in Fig. 1
$x_F$            | [p.u.] | Rate feedback state                         | State 6 in Fig. 1

#### Algebraic

Symbol           | Units  | Description                  | Note
-----------------|--------|------------------------------|------------------------
$V_\mathrm{PID}$ | [p.u.] | Limited PID regulator output |
$V_\mathrm{HV}$  | [p.u.] | High-value gate output       |
$V_\mathrm{LV}$  | [p.u.] | Low-value gate output        |
$V_\mathrm{FE}$  | [p.u.] | Exciter feedback signal      |
$V_B$            | [p.u.] | Rectified source voltage     |
$E_\mathrm{fd}$  | [p.u.] | Field voltage                | Published through `efd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol            | Units  | Description                                        | Note
------------------|--------|----------------------------------------------------|------------------------------
$V_r$             | [p.u.] | Terminal voltage, real component                   | Bus input
$V_i$             | [p.u.] | Terminal voltage, imaginary component              | Bus input
$\omega$          | [p.u.] | Machine speed deviation                            | Signal port `speed`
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

The lower-limit rule $\text{awmin}$ is defined in
[Appendix B](#appendix-b-lower-limit-antiwindup).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_F &= \dfrac{K_F}{T_F}(E_\mathrm{fd}' - x_F) \\
  e_V &= V_\mathrm{ref} + V_S + s_{\mathrm{uel},1} V_\mathrm{uel} + s_{\mathrm{oel},1} V_\mathrm{oel} + s_{\mathrm{scl},1} V_\mathrm{scl} - V_C - V_F \\
  u_\mathrm{PID} &= K_\mathrm{PR} e_V + x_I + \dfrac{K_\mathrm{DR}}{T_\mathrm{DR}}(e_V - x_D) \\
  V_\mathrm{H} &= V_\mathrm{PID} + s_\mathrm{uel} s_{\mathrm{uel},2}\left[\dfrac{1}{K_A}\text{max}(K_A V_\mathrm{PID}, K_A V_\mathrm{uel}) - V_\mathrm{PID}\right] \\
  V_\mathrm{L} &= V_\mathrm{HV} + s_\mathrm{oel} s_{\mathrm{oel},2}\left[\dfrac{1}{K_A}\text{min}(K_A V_\mathrm{HV}, K_A V_\mathrm{oel}) - V_\mathrm{HV}\right] \\
  V_{E,r} &= K_{P,r} V_r - K_{P,i} V_i - k_\mathrm{base}(K_{I,r} I_i + K_{I,i} I_r) \\
  V_{E,i} &= K_{P,r} V_i + K_{P,i} V_r + k_\mathrm{base}(K_{I,r} I_r - K_{I,i} I_i) \\
  V_E &= \sqrt{s_\mathrm{W1}(V_{E,r}^2 + V_{E,i}^2) + (1 - s_\mathrm{W1}) K_P^2}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{E}_\mathrm{fd}' + \text{awmin}\left(E_\mathrm{fd}', \dfrac{1}{T_E}(V_R V_B - V_\mathrm{FE});\, E_\mathrm{fd}^{\min}\right) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{x}_I + \text{antiwindup}\left(u_\mathrm{PID}, K_\mathrm{IR} e_V;\, \dfrac{V_R^{\min}}{K_A}, \dfrac{V_R^{\max}}{K_A}\right) \\
  0 &= -\dot{x}_D + \dfrac{1}{T_\mathrm{DR}}(e_V - x_D) \\
  0 &= -\dot{V}_R + \text{antiwindup}\left(V_R, \dfrac{1}{T_A}(K_A V_\mathrm{LV} - V_R);\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_F}(E_\mathrm{fd}' - x_F)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_\mathrm{PID} + \text{clamp}\left(u_\mathrm{PID};\, \dfrac{V_R^{\min}}{K_A}, \dfrac{V_R^{\max}}{K_A}\right) \\
  0 &= -V_\mathrm{HV} + V_\mathrm{H} + s_\mathrm{sclu} s_{\mathrm{scl},2}\left[\dfrac{1}{K_A}\text{max}(K_A V_\mathrm{H}, K_A V_\mathrm{sclu}) - V_\mathrm{H}\right] \\
  0 &= -V_\mathrm{LV} + V_\mathrm{L} + s_\mathrm{sclo} s_{\mathrm{scl},2}\left[\dfrac{1}{K_A}\text{min}(K_A V_\mathrm{L}, K_A V_\mathrm{sclo}) - V_\mathrm{L}\right] \\
  0 &= -V_\mathrm{FE} + K_E E_\mathrm{fd}' + S_B\,\text{qramp}(E_\mathrm{fd}' - S_A) \\
  0 &= -V_B + \text{min}\left(V_E f\!\left(\dfrac{K_\mathrm{C1} V_\mathrm{FE}}{V_E}\right), V_B^{\max}\right) \\
  0 &= -E_\mathrm{fd} + (1 + s_\mathrm{spd}\omega) E_\mathrm{fd}'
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
$I_r$             | [p.u.] | `ir`      | Machine terminal current, real component           | 0.0
$I_i$             | [p.u.] | `ii`      | Machine terminal current, imaginary component      | 0.0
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
  E_\mathrm{fd}' &\leftarrow \dfrac{E_\mathrm{fd}}{1 + s_\mathrm{spd}\omega} \\
  V_\mathrm{FE} &\leftarrow K_E E_\mathrm{fd}' + S_B\,\text{qramp}(E_\mathrm{fd}' - S_A) \\
  V_{E,i} &\leftarrow K_{P,r} V_i + K_{P,i} V_r + k_\mathrm{base}(K_{I,r} I_r - K_{I,i} I_i) \\
  V_{E,r} &\leftarrow K_{P,r} V_r - K_{P,i} V_i - k_\mathrm{base}(K_{I,r} I_i + K_{I,i} I_r) \\
  V_E &\leftarrow \sqrt{s_\mathrm{W1}(V_{E,r}^2 + V_{E,i}^2) + (1 - s_\mathrm{W1}) K_P^2} \\
  V_B &\leftarrow \text{min}\left(V_E f\!\left(\dfrac{K_\mathrm{C1} V_\mathrm{FE}}{V_E}\right), V_B^{\max}\right) \\
  x_F &\leftarrow E_\mathrm{fd}' \\
  V_F &\leftarrow 0 \\
  e_V &\leftarrow V_\mathrm{ref} + V_S + s_{\mathrm{uel},1} V_\mathrm{uel} + s_{\mathrm{oel},1} V_\mathrm{oel} + s_{\mathrm{scl},1} V_\mathrm{scl} - V_C - V_F \\
  x_D &\leftarrow e_V \\
  V_R &\leftarrow \dfrac{V_\mathrm{FE}}{V_B} \\
  V_\mathrm{LV} &\leftarrow \dfrac{V_R}{K_A} \\
  V_\mathrm{HV} &\leftarrow V_\mathrm{LV} \\
  V_\mathrm{PID} &\leftarrow V_\mathrm{HV} \\
  u_\mathrm{PID} &\leftarrow V_\mathrm{PID} \\
  x_I &\leftarrow u_\mathrm{PID} - K_\mathrm{PR} e_V
\end{aligned}
```

## Monitors

Monitor | Units  | Description                  | Note
--------|--------|------------------------------|-----------------
`efd`   | [p.u.] | Field-voltage output         | $E_\mathrm{fd}$
`vr`    | [p.u.] | Amplifier output             | $V_R$
`vpid`  | [p.u.] | Limited PID regulator output | $V_\mathrm{PID}$
`vb`    | [p.u.] | Rectified source voltage     | $V_B$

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

## Appendix B: Lower-Limit Antiwindup

```math
\begin{aligned}
  \text{awmin}(x, f; \ell) =
    \begin{cases}
      f & x > \ell \\
      \text{max}(f, 0) & x \le \ell
    \end{cases}
\end{aligned}
```

The model evaluates this rule as
$\left[\text{above}(x; \ell) + (1 - \text{above}(x; \ell))\,\sigma(f)\right] f$ with the
smooth [`above`](../../../../CommonMath.md#above) and
[$\sigma$](../../../../CommonMath.md#logistic-function).
