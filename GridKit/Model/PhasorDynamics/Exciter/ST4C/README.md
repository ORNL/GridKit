# ST4C

ST4C is the IEEE 421.5-2016 static excitation-system model with a potential,
compound, or constant source, a proportional-integral voltage regulator, a
proportional-integral inner regulator with field-voltage feedback, and
selectable limiter and stabilizer input locations.

## Notes

- Limiter signals at the summing junction are added to the voltage error, so an
  over-excitation limiter must supply a negative signal there.
- `vscl` is the summation signal of the stator-current limiter; `vscluel` and
  `vscloel` are its take-over signals.

## Block Diagram

![ST4C exciter block diagram](../../../../../docs/Figures/PhasorDynamics/ST4C/diagram.png)

Figure 1: ST4C exciter model. Figure courtesy of the
[PowerWorld ST4C model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20ST4C.htm).

## Model Parameters

Symbol            | Units     | JSON        | Description                             | Typical Value | Note
------------------|-----------|-------------|-----------------------------------------|---------------|------------------------------------------------------------------------------------------------------
$S^\mathrm{rate}$ | [MVA]     | `mva`       | Machine power base                      | 100.0         | Machine rating
$I_\mathrm{vos}$  | [integer] | `VOS`       | Stabilizer input location               | 1             | 0: ignored, 1: voltage error, 2: after the first high-value gate
$I_\mathrm{oel}$  | [integer] | `OEL`       | Over-excitation limiter input location  | 1             | 0: ignored, 1: voltage error, 2: gates at the regulator input, 3: gates at the inner regulator output
$I_\mathrm{uel}$  | [integer] | `UEL`       | Under-excitation limiter input location | 1             | 0: ignored, 1: voltage error, 2: gates at the regulator input, 3: gates at the inner regulator output
$I_\mathrm{scl}$  | [integer] | `SCL`       | Stator-current limiter input location   | 1             | 0: ignored, 1: voltage error, 2: gates at the regulator input, 3: gates at the inner regulator output
$S_\mathrm{W1}$   | [integer] | `SW1`       | Power source selector                   | 1             | 1: terminal voltage and current, 2: constant source
$T_R$             | [s]       | `Tr`        | Voltage transducer time constant        | 0.0           |
$K_\mathrm{PR}$   | [p.u.]    | `Kpr`       | Voltage-regulator proportional gain     | 10.75         |
$K_\mathrm{IR}$   | [p.u./s]  | `Kir`       | Voltage-regulator integral gain         | 10.75         |
$V_R^{\max}$      | [p.u.]    | `Vrmax`     | Maximum regulator output                | 1.0           |
$V_R^{\min}$      | [p.u.]    | `Vrmin`     | Minimum regulator output                | -0.87         |
$K_\mathrm{PM}$   | [p.u.]    | `Kpm`       | Inner regulator proportional gain       | 1.0           |
$K_\mathrm{IM}$   | [p.u./s]  | `Kim`       | Inner regulator integral gain           | 0.0           |
$V_M^{\max}$      | [p.u.]    | `VmMax`     | Maximum inner regulator output          | 99.0          |
$V_M^{\min}$      | [p.u.]    | `VmMin`     | Minimum inner regulator output          | -99.0         |
$T_A$             | [s]       | `Ta`        | Rectifier firing time constant          | 0.02          |
$V_A^{\max}$      | [p.u.]    | `VaMax`     | Maximum rectifier control signal        | 99.0          |
$V_A^{\min}$      | [p.u.]    | `VaMin`     | Minimum rectifier control signal        | -99.0         |
$K_G$             | [p.u.]    | `Kg`        | Field-voltage feedback gain             | 0.0           |
$T_G$             | [s]       | `Tg`        | Field-voltage feedback time constant    | 0.02          |
$V_G^{\max}$      | [p.u.]    | `VgMax`     | Maximum field-voltage feedback          | 99.0          |
$K_P$             | [p.u.]    | `Kp`        | Potential source gain                   | 9.3           |
$K_I$             | [p.u.]    | `Ki`        | Current source gain                     | 0.0           |
$X_L$             | [p.u.]    | `Xl`        | Potential source reactance              | 0.124         |
$\theta_P$        | [deg]     | `ThetaPDeg` | Potential source phase angle            | 0.0           |
$K_C$             | [p.u.]    | `Kc`        | Rectifier loading factor                | 0.113         |
$V_B^{\max}$      | [p.u.]    | `VbMax`     | Maximum rectified source voltage        | 11.63         |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_A, T_G\} \\
  S^\mathrm{rate} &> 0 \\
  K_\mathrm{IR}, K_\mathrm{IM}, K_G, K_P, K_I, K_C &\ge 0 \\
  I_\mathrm{vos} &\in \{0, 1, 2\} \\
  I_\mathrm{oel} &\in \{0, 1, 2, 3\} \\
  I_\mathrm{uel} &\in \{0, 1, 2, 3\} \\
  I_\mathrm{scl} &\in \{0, 1, 2, 3\} \\
  K_\mathrm{PR} &> 0 \\
  \lvert K_\mathrm{PM}\rvert + K_\mathrm{IM} &> 0 \\
  V_R^{\min} &< V_R^{\max} \\
  V_M^{\min} &< V_M^{\max} \\
  V_A^{\min} &< V_A^{\max} \\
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
  s_{\mathrm{vos},k} &= \begin{cases} 1 & I_\mathrm{vos} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2\} \\
  s_{\mathrm{oel},k} &= \begin{cases} 1 & I_\mathrm{oel} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2, 3\} \\
  s_{\mathrm{uel},k} &= \begin{cases} 1 & I_\mathrm{uel} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2, 3\} \\
  s_{\mathrm{scl},k} &= \begin{cases} 1 & I_\mathrm{scl} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2, 3\} \\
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

Symbol | Units  | Description                      | Note
-------|--------|----------------------------------|------------------
$x_M$  | [p.u.] | Inner regulator integral state   | State 1 in Fig. 1
$V_C$  | [p.u.] | Filtered terminal voltage        | State 2 in Fig. 1
$V_A$  | [p.u.] | Rectifier control signal         | State 3 in Fig. 1
$x_R$  | [p.u.] | Voltage-regulator integral state | State 4 in Fig. 1
$V_G$  | [p.u.] | Field-voltage feedback           | State 5 in Fig. 1

#### Algebraic

Symbol           | Units  | Description                                                 | Note
-----------------|--------|-------------------------------------------------------------|------------------------
$V_X$            | [p.u.] | First high-value gate output plus filtered terminal voltage | $V_\mathrm{HV2} + V_C$
$V_R$            | [p.u.] | Limited voltage-regulator output                            |
$V_M$            | [p.u.] | Limited inner regulator output                              |
$V_\mathrm{HV3}$ | [p.u.] | High-value gate output                                      |
$V_\mathrm{LV3}$ | [p.u.] | Low-value gate output                                       |
$V_B$            | [p.u.] | Rectified source voltage                                    |
$E_\mathrm{fd}$  | [p.u.] | Field voltage                                               | Published through `efd`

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
  e_V &= V_\mathrm{ref} + s_{\mathrm{vos},1} V_S + s_{\mathrm{uel},1} V_\mathrm{uel} + s_{\mathrm{oel},1} V_\mathrm{oel} + s_{\mathrm{scl},1} V_\mathrm{scl} - V_C \\
  V_\mathrm{H2} &= e_V + s_\mathrm{uel} s_{\mathrm{uel},2}\left[\dfrac{1}{K_\mathrm{PR}}\text{max}(K_\mathrm{PR} e_V, K_\mathrm{PR} V_\mathrm{uel}) - e_V\right] \\
  V_P &= V_X - V_C + s_{\mathrm{vos},2} V_S \\
  V_\mathrm{L2} &= V_P + s_\mathrm{oel} s_{\mathrm{oel},2}\left[\dfrac{1}{K_\mathrm{PR}}\text{min}(K_\mathrm{PR} V_P, K_\mathrm{PR} V_\mathrm{oel}) - V_P\right] \\
  V_\mathrm{LV2} &= V_\mathrm{L2} + s_\mathrm{sclo} s_{\mathrm{scl},2}\left[\dfrac{1}{K_\mathrm{PR}}\text{min}(K_\mathrm{PR} V_\mathrm{L2}, K_\mathrm{PR} V_\mathrm{sclo}) - V_\mathrm{L2}\right] \\
  u_R &= K_\mathrm{PR} V_\mathrm{LV2} + x_R \\
  e_M &= V_R - \text{min}(V_G, V_G^{\max}) \\
  u_M &= K_\mathrm{PM} e_M + x_M \\
  V_\mathrm{H3} &= V_M + s_\mathrm{uel} s_{\mathrm{uel},3}\left[\text{max}(V_M, V_\mathrm{uel}) - V_M\right] \\
  V_\mathrm{L3} &= V_\mathrm{HV3} + s_\mathrm{oel} s_{\mathrm{oel},3}\left[\text{min}(V_\mathrm{HV3}, V_\mathrm{oel}) - V_\mathrm{HV3}\right] \\
  V_{E,r} &= K_{P,r} V_r - K_{P,i} V_i - k_\mathrm{base}(K_{I,r} I_i + K_{I,i} I_r) \\
  V_{E,i} &= K_{P,r} V_i + K_{P,i} V_r + k_\mathrm{base}(K_{I,r} I_r - K_{I,i} I_i) \\
  V_E &= \sqrt{s_\mathrm{W1}(V_{E,r}^2 + V_{E,i}^2) + (1 - s_\mathrm{W1}) K_P^2}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_M + \text{antiwindup}(u_M, K_\mathrm{IM} e_M;\, V_M^{\min}, V_M^{\max}) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{V}_A + \text{antiwindup}\left(V_A, \dfrac{1}{T_A}(V_\mathrm{LV3} - V_A);\, V_A^{\min}, V_A^{\max}\right) \\
  0 &= -\dot{x}_R + \text{antiwindup}(u_R, K_\mathrm{IR} V_\mathrm{LV2};\, V_R^{\min}, V_R^{\max}) \\
  0 &= -\dot{V}_G + \dfrac{1}{T_G}(K_G E_\mathrm{fd} - V_G)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_X + V_C + V_\mathrm{H2} + s_\mathrm{sclu} s_{\mathrm{scl},2}\left[\dfrac{1}{K_\mathrm{PR}}\text{max}(K_\mathrm{PR} V_\mathrm{H2}, K_\mathrm{PR} V_\mathrm{sclu}) - V_\mathrm{H2}\right] \\
  0 &= -V_R + \text{clamp}(u_R;\, V_R^{\min}, V_R^{\max}) \\
  0 &= -V_M + \text{clamp}(u_M;\, V_M^{\min}, V_M^{\max}) \\
  0 &= -V_\mathrm{HV3} + V_\mathrm{H3} + s_\mathrm{sclu} s_{\mathrm{scl},3}\left[\text{max}(V_\mathrm{H3}, V_\mathrm{sclu}) - V_\mathrm{H3}\right] \\
  0 &= -V_\mathrm{LV3} + V_\mathrm{L3} + s_\mathrm{sclo} s_{\mathrm{scl},3}\left[\text{min}(V_\mathrm{L3}, V_\mathrm{sclo}) - V_\mathrm{L3}\right] \\
  0 &= -V_B + \text{min}\left(V_E f\!\left(\dfrac{K_C I_\mathrm{fd}}{V_E}\right), V_B^{\max}\right) \\
  0 &= -E_\mathrm{fd} + V_A V_B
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
  V_G &\leftarrow K_G E_\mathrm{fd} \\
  V_C &\leftarrow E_C \\
  e_V &\leftarrow V_\mathrm{ref} + s_{\mathrm{vos},1} V_S + s_{\mathrm{uel},1} V_\mathrm{uel} + s_{\mathrm{oel},1} V_\mathrm{oel} + s_{\mathrm{scl},1} V_\mathrm{scl} - V_C \\
  V_\mathrm{H2} &\leftarrow e_V + s_\mathrm{uel} s_{\mathrm{uel},2}\left[\dfrac{1}{K_\mathrm{PR}}\text{max}(K_\mathrm{PR} e_V, K_\mathrm{PR} V_\mathrm{uel}) - e_V\right] \\
  V_X &\leftarrow V_C + V_\mathrm{H2} + s_\mathrm{sclu} s_{\mathrm{scl},2}\left[\dfrac{1}{K_\mathrm{PR}}\text{max}(K_\mathrm{PR} V_\mathrm{H2}, K_\mathrm{PR} V_\mathrm{sclu}) - V_\mathrm{H2}\right] \\
  V_A &\leftarrow \dfrac{E_\mathrm{fd}}{V_B} \\
  V_\mathrm{LV3} &\leftarrow V_A \\
  V_\mathrm{HV3} &\leftarrow V_\mathrm{LV3} \\
  V_M &\leftarrow V_\mathrm{HV3} \\
  u_M &\leftarrow V_M \\
  e_M &\leftarrow \begin{cases} 0 & K_\mathrm{IM} > 0 \\ \dfrac{u_M}{K_\mathrm{PM}} & K_\mathrm{IM} = 0 \end{cases} \\
  x_M &\leftarrow u_M - K_\mathrm{PM} e_M \\
  V_R &\leftarrow e_M + \text{min}(V_G, V_G^{\max}) \\
  u_R &\leftarrow V_R \\
  V_P &\leftarrow V_X - V_C + s_{\mathrm{vos},2} V_S \\
  V_\mathrm{L2} &\leftarrow V_P + s_\mathrm{oel} s_{\mathrm{oel},2}\left[\dfrac{1}{K_\mathrm{PR}}\text{min}(K_\mathrm{PR} V_P, K_\mathrm{PR} V_\mathrm{oel}) - V_P\right] \\
  V_\mathrm{LV2} &\leftarrow V_\mathrm{L2} + s_\mathrm{sclo} s_{\mathrm{scl},2}\left[\dfrac{1}{K_\mathrm{PR}}\text{min}(K_\mathrm{PR} V_\mathrm{L2}, K_\mathrm{PR} V_\mathrm{sclo}) - V_\mathrm{L2}\right] \\
  x_R &\leftarrow u_R - K_\mathrm{PR} V_\mathrm{LV2}
\end{aligned}
```

## Monitors

Monitor | Units  | Description              | Note
--------|--------|--------------------------|----------------
`efd`   | [p.u.] | Field-voltage output     | $E_\mathrm{fd}$
`vr`    | [p.u.] | Voltage-regulator output | $V_R$
`vm`    | [p.u.] | Inner regulator output   | $V_M$
`vg`    | [p.u.] | Field-voltage feedback   | $V_G$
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
