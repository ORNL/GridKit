# ST8C

ST8C is the IEEE 421.5-2016 static excitation-system model with a
proportional-integral voltage regulator that sets the reference of an inner
proportional-integral field-current regulator, a controlled potential or
compound source, an added uncontrolled current source, and selectable limiter
input locations.

## Notes

- Limiter signals at the summing junction are added to the voltage error, so an
  over-excitation limiter must supply a negative signal there.
- `vscl` is the summation signal of the stator-current limiter; `vscluel` and
  `vscloel` are its take-over signals.
- The lower limit of 0.001 on $V_I$ is added in quadrature, which keeps its
  derivative finite at zero current.
- `KI2` of zero removes the added current source.

## Block Diagram

![ST8C exciter block diagram](../../../../../docs/Figures/PhasorDynamics/ST8C/diagram.png)

Figure 1: ST8C exciter model. Figure courtesy of the
[PowerWorld ST8C model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20ST8C.htm).

## Model Parameters

Symbol                 | Units     | JSON        | Description                               | Typical Value | Note
-----------------------|-----------|-------------|-------------------------------------------|---------------|----------------------------------------------------------------------------
$S^\mathrm{rate}$      | [MVA]     | `mva`       | Machine power base                        | 100.0         | Machine rating
$I_\mathrm{oel}$       | [integer] | `OEL`       | Over-excitation limiter input location    | 1             | 0: ignored, 1: voltage error, 2: gates at the field-current regulator input
$I_\mathrm{uel}$       | [integer] | `UEL`       | Under-excitation limiter input location   | 1             | 0: ignored, 1: voltage error, 2: gates at the field-current regulator input
$I_\mathrm{scl}$       | [integer] | `SCL`       | Stator-current limiter input location     | 1             | 0 or 1: voltage error, 2: gates at the field-current regulator input
$S_\mathrm{W1}$        | [integer] | `SW1`       | Power source selector                     | 1             | 1: terminal voltage and current, 2: constant source
$T_R$                  | [s]       | `Tr`        | Voltage transducer time constant          | 0.0226        |
$K_\mathrm{PR}$        | [p.u.]    | `Kpr`       | Voltage-regulator proportional gain       | 6.6           |
$K_\mathrm{IR}$        | [p.u./s]  | `Kir`       | Voltage-regulator integral gain           | 30.0          |
$V_\mathrm{PI}^{\max}$ | [p.u.]    | `VPImax`    | Maximum field-current reference           | 16.0          |
$V_\mathrm{PI}^{\min}$ | [p.u.]    | `VPImin`    | Minimum field-current reference           | -16.0         |
$K_\mathrm{PA}$        | [p.u.]    | `Kpa`       | Field-current regulator proportional gain | 2.38          |
$K_\mathrm{IA}$        | [p.u./s]  | `Kia`       | Field-current regulator integral gain     | 0.0           |
$V_A^{\max}$           | [p.u.]    | `VaMax`     | Maximum field-current regulator output    | 1.0           |
$V_A^{\min}$           | [p.u.]    | `VaMin`     | Minimum field-current regulator output    | -1.0          |
$K_A$                  | [p.u.]    | `Ka`        | Rectifier gain                            | 4.295         |
$T_A$                  | [s]       | `Ta`        | Rectifier time constant                   | 0.0017        |
$V_R^{\max}$           | [p.u.]    | `Vrmax`     | Maximum rectifier control signal          | 4.27          |
$V_R^{\min}$           | [p.u.]    | `Vrmin`     | Minimum rectifier control signal          | -3.64         |
$K_F$                  | [p.u.]    | `Kf`        | Field-current feedback gain               | 1.0           |
$T_F$                  | [s]       | `Tf`        | Field-current feedback time constant      | 0.0226        |
$K_{C1}$               | [p.u.]    | `KC1`       | Potential source rectifier loading factor | 0.062         |
$K_P$                  | [p.u.]    | `Kp`        | Potential source gain                     | 1.0           |
$K_{I1}$               | [p.u.]    | `KI1`       | Potential circuit current gain            | 0.0           |
$X_L$                  | [p.u.]    | `Xl`        | Potential source reactance                | 0.0           |
$\theta_P$             | [deg]     | `ThetaPDeg` | Potential source phase angle              | 0.0           |
$V_{B1}^{\max}$        | [p.u.]    | `VB1max`    | Maximum potential source voltage          | 2.0           |
$K_{C2}$               | [p.u.]    | `KC2`       | Current source rectifier loading factor   | 0.0           |
$K_{I2}$               | [p.u.]    | `KI2`       | Current source gain                       | 0.0           |
$V_{B2}^{\max}$        | [p.u.]    | `VB2max`    | Maximum current source voltage            | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_A, T_F\} \\
  S^\mathrm{rate} &> 0 \\
  K_\mathrm{IR}, K_F, K_{C1}, K_P, K_{I1}, K_{C2}, K_{I2} &\ge 0 \\
  I_\mathrm{oel} &\in \{0, 1, 2\} \\
  I_\mathrm{uel} &\in \{0, 1, 2\} \\
  I_\mathrm{scl} &\in \{0, 1, 2\} \\
  \lvert K_\mathrm{PR}\rvert + K_\mathrm{IR} &> 0 \\
  K_\mathrm{PA} &> 0 \\
  K_A &> 0 \\
  V_\mathrm{PI}^{\min} &< V_\mathrm{PI}^{\max} \\
  V_A^{\min} &< V_A^{\max} \\
  V_R^{\min} &< V_R^{\max} \\
  S_\mathrm{W1} &\in \{1, 2\} \\
  K_P + s_\mathrm{W1} K_{I1} &> 0 \\
  V_{B1}^{\max} &> 0 \\
  V_{B2}^{\max} &> 0 \quad\text{if } K_{I2} > 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{rate}} \\
  s_{\mathrm{oel},k} &= \begin{cases} 1 & I_\mathrm{oel} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2\} \\
  s_{\mathrm{uel},k} &= \begin{cases} 1 & I_\mathrm{uel} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2\} \\
  s_{\mathrm{scl},1} &= \begin{cases} 1 & I_\mathrm{scl} < 2\\ 0 & \text{otherwise} \end{cases} \\
  s_{\mathrm{scl},2} &= \begin{cases} 1 & I_\mathrm{scl} = 2\\ 0 & \text{otherwise} \end{cases} \\
  s_{B2} &= \begin{cases} 1 & K_{I2} > 0\\ 0 & \text{otherwise} \end{cases} \\
  V_I^{\min} &= 10^{-3} \\
  K_{P,r} &= K_P \cos\left(\dfrac{\pi}{180}\theta_P\right) \\
  K_{P,i} &= K_P \sin\left(\dfrac{\pi}{180}\theta_P\right) \\
  K_{I,r} &= K_{I1} + K_{P,r} X_L \\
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

Symbol           | Units  | Description                            | Note
-----------------|--------|----------------------------------------|------------------
$V_R$            | [p.u.] | Rectifier control signal               | State 1 in Fig. 1
$V_C$            | [p.u.] | Filtered terminal voltage              | State 2 in Fig. 1
$x_A$            | [p.u.] | Field-current regulator integral state | State 3 in Fig. 1
$x_R$            | [p.u.] | Voltage-regulator integral state       | State 4 in Fig. 1
$I_\mathrm{FDF}$ | [p.u.] | Filtered field current                 | State 5 in Fig. 1

#### Algebraic

Symbol             | Units  | Description                                        | Note
-------------------|--------|----------------------------------------------------|---------------------------------
$I_\mathrm{FDref}$ | [p.u.] | Field-current reference                            |
$V_X$              | [p.u.] | High-value gate output plus filtered field current | $V_\mathrm{HV} + I_\mathrm{FDF}$
$V_A$              | [p.u.] | Limited field-current regulator output             |
$V_{B1}$           | [p.u.] | Potential source voltage                           |
$V_{B2}$           | [p.u.] | Current source voltage                             |
$E_\mathrm{fd}$    | [p.u.] | Field voltage                                      | Published through `efd`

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

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum).

The rectifier loading curve $f(I_N)$ is defined in
[Appendix A](#appendix-a-rectifier-loading).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  e_V &= V_\mathrm{ref} + V_S + s_{\mathrm{uel},1} V_\mathrm{uel} + s_{\mathrm{oel},1} V_\mathrm{oel} + s_{\mathrm{scl},1} V_\mathrm{scl} - V_C \\
  u_R &= K_\mathrm{PR} e_V + x_R \\
  e_F &= I_\mathrm{FDref} - I_\mathrm{FDF} \\
  V_\mathrm{H} &= e_F + s_\mathrm{uel} s_{\mathrm{uel},2}\left[\dfrac{1}{K_\mathrm{PA}}\text{max}(K_\mathrm{PA} e_F, K_\mathrm{PA} V_\mathrm{uel}) - e_F\right] \\
  V_\mathrm{HV} &= V_X - I_\mathrm{FDF} \\
  V_\mathrm{L} &= V_\mathrm{HV} + s_\mathrm{oel} s_{\mathrm{oel},2}\left[\dfrac{1}{K_\mathrm{PA}}\text{min}(K_\mathrm{PA} V_\mathrm{HV}, K_\mathrm{PA} V_\mathrm{oel}) - V_\mathrm{HV}\right] \\
  V_\mathrm{LV} &= V_\mathrm{L} + s_\mathrm{sclo} s_{\mathrm{scl},2}\left[\dfrac{1}{K_\mathrm{PA}}\text{min}(K_\mathrm{PA} V_\mathrm{L}, K_\mathrm{PA} V_\mathrm{sclo}) - V_\mathrm{L}\right] \\
  u_A &= K_\mathrm{PA} V_\mathrm{LV} + x_A \\
  V_{E,r} &= K_{P,r} V_r - K_{P,i} V_i - k_\mathrm{base}(K_{I,r} I_i + K_{I,i} I_r) \\
  V_{E,i} &= K_{P,r} V_i + K_{P,i} V_r + k_\mathrm{base}(K_{I,r} I_r - K_{I,i} I_i) \\
  V_E &= \sqrt{s_\mathrm{W1}(V_{E,r}^2 + V_{E,i}^2) + (1 - s_\mathrm{W1}) K_P^2} \\
  V_I &= \sqrt{\left(K_{I2} k_\mathrm{base}\right)^2 (I_r^2 + I_i^2) + \left(V_I^{\min}\right)^2}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_R + \text{antiwindup}\left(V_R, \dfrac{1}{T_A}(K_A V_A - V_R);\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{x}_A + \text{antiwindup}(u_A, K_\mathrm{IA} V_\mathrm{LV};\, V_A^{\min}, V_A^{\max}) \\
  0 &= -\dot{x}_R + \text{antiwindup}(u_R, K_\mathrm{IR} e_V;\, V_\mathrm{PI}^{\min}, V_\mathrm{PI}^{\max}) \\
  0 &= -\dot{I}_\mathrm{FDF} + \dfrac{1}{T_F}(K_F I_\mathrm{fd} - I_\mathrm{FDF})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -I_\mathrm{FDref} + \text{clamp}(u_R;\, V_\mathrm{PI}^{\min}, V_\mathrm{PI}^{\max}) \\
  0 &= -V_X + I_\mathrm{FDF} + V_\mathrm{H} + s_\mathrm{sclu} s_{\mathrm{scl},2}\left[\dfrac{1}{K_\mathrm{PA}}\text{max}(K_\mathrm{PA} V_\mathrm{H}, K_\mathrm{PA} V_\mathrm{sclu}) - V_\mathrm{H}\right] \\
  0 &= -V_A + \text{clamp}(u_A;\, V_A^{\min}, V_A^{\max}) \\
  0 &= -V_{B1} + \text{min}\left(V_E f\!\left(\dfrac{K_{C1} I_\mathrm{fd}}{V_E}\right), V_{B1}^{\max}\right) \\
  0 &= -V_{B2} + s_{B2}\,\text{min}\left(V_I f\!\left(\dfrac{K_{C2} I_\mathrm{fd}}{V_I}\right), V_{B2}^{\max}\right) \\
  0 &= -E_\mathrm{fd} + V_R V_{B1} + V_{B2}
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
  V_{B1} &\leftarrow \text{min}\left(V_E f\!\left(\dfrac{K_{C1} I_\mathrm{fd}}{V_E}\right), V_{B1}^{\max}\right) \\
  V_I &\leftarrow \sqrt{\left(K_{I2} k_\mathrm{base}\right)^2 (I_r^2 + I_i^2) + \left(V_I^{\min}\right)^2} \\
  V_{B2} &\leftarrow s_{B2}\,\text{min}\left(V_I f\!\left(\dfrac{K_{C2} I_\mathrm{fd}}{V_I}\right), V_{B2}^{\max}\right) \\
  I_\mathrm{FDF} &\leftarrow K_F I_\mathrm{fd} \\
  V_C &\leftarrow E_C \\
  V_R &\leftarrow \dfrac{E_\mathrm{fd} - V_{B2}}{V_{B1}} \\
  V_A &\leftarrow \dfrac{V_R}{K_A} \\
  u_A &\leftarrow V_A \\
  V_\mathrm{LV} &\leftarrow \begin{cases} 0 & K_\mathrm{IA} > 0 \\ \dfrac{u_A}{K_\mathrm{PA}} & K_\mathrm{IA} = 0 \end{cases} \\
  x_A &\leftarrow u_A - K_\mathrm{PA} V_\mathrm{LV} \\
  V_\mathrm{HV} &\leftarrow V_\mathrm{LV} \\
  V_X &\leftarrow I_\mathrm{FDF} + V_\mathrm{H} + s_\mathrm{sclu} s_{\mathrm{scl},2}\left[\dfrac{1}{K_\mathrm{PA}}\text{max}(K_\mathrm{PA} V_\mathrm{H}, K_\mathrm{PA} V_\mathrm{sclu}) - V_\mathrm{H}\right] \\
  e_F &\leftarrow V_\mathrm{HV} \\
  I_\mathrm{FDref} &\leftarrow e_F + I_\mathrm{FDF} \\
  e_V &\leftarrow V_\mathrm{ref} + V_S + s_{\mathrm{uel},1} V_\mathrm{uel} + s_{\mathrm{oel},1} V_\mathrm{oel} + s_{\mathrm{scl},1} V_\mathrm{scl} - V_C \\
  u_R &\leftarrow I_\mathrm{FDref} \\
  x_R &\leftarrow u_R - K_\mathrm{PR} e_V
\end{aligned}
```

## Monitors

Monitor  | Units  | Description                    | Note
---------|--------|--------------------------------|-------------------
`efd`    | [p.u.] | Field-voltage output           | $E_\mathrm{fd}$
`ifdref` | [p.u.] | Field-current reference        | $I_\mathrm{FDref}$
`va`     | [p.u.] | Field-current regulator output | $V_A$
`vr`     | [p.u.] | Rectifier control signal       | $V_R$
`vb1`    | [p.u.] | Potential source voltage       | $V_{B1}$
`vb2`    | [p.u.] | Current source voltage         | $V_{B2}$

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
