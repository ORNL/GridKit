# ST6CPTI

ST6C_PTI is the PSS/E variant of the IEEE 421.5-2016 ST6C static
excitation-system model: ST6C with a derivative branch in the voltage
regulator.

## Notes

- Limiter signals at the summing junction are added to the voltage error, so an
  over-excitation limiter must supply a negative signal there.
- `vscl` is the summation signal of the stator-current limiter; `vscluel` and
  `vscloel` are its take-over signals.
- Locations 1, 2, 3, and 4 are marked a, b, c, and d in Fig. 1.
- `Klr` of zero disables the field-current limiter.
- The field-current limiter output $V_\mathrm{LR}$ also lowers the upper limit
  of the voltage regulator. It acts through a 1 ms lag.

## Block Diagram

![ST6CPTI exciter block diagram](../../../../../docs/Figures/PhasorDynamics/ST6CPTI/diagram.png)

Figure 1: ST6CPTI exciter model. Figure courtesy of the
[PowerWorld ST6CPTI model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20ST6C_PTI.htm).

## Model Parameters

Symbol            | Units     | JSON        | Description                                | Typical Value | Note
------------------|-----------|-------------|--------------------------------------------|---------------|--------------------------------------------------------------------------------------------------------------------------------
$S^\mathrm{rate}$ | [MVA]     | `mva`       | Machine power base                         | 100.0         | Machine rating
$I_\mathrm{oel}$  | [integer] | `OEL`       | Over-excitation limiter input location     | 1             | 0: ignored, 1: voltage error, 2: gates at the regulator input, 3: after the first gates, 4: gates at the inner regulator output
$I_\mathrm{uel}$  | [integer] | `UEL`       | Under-excitation limiter input location    | 1             | 0: ignored, 1: voltage error, 2: gates at the regulator input, 3: after the first gates, 4: gates at the inner regulator output
$I_\mathrm{scl}$  | [integer] | `SCL`       | Stator-current limiter input location      | 1             | 0: ignored, 1: voltage error, 2: gates at the regulator input, 3: after the first gates, 4: gates at the inner regulator output
$S_\mathrm{W1}$   | [integer] | `SW1`       | Power source selector                      | 1             | 1: terminal voltage and current, 2: constant source
$T_R$             | [s]       | `Tr`        | Voltage transducer time constant           | 0.012         |
$K_\mathrm{PA}$   | [p.u.]    | `Kpa`       | Voltage-regulator proportional gain        | 18.038        |
$K_\mathrm{IA}$   | [p.u./s]  | `Kia`       | Voltage-regulator integral gain            | 45.094        |
$K_\mathrm{DA}$   | [s]       | `Kda`       | Voltage-regulator derivative gain          | 0.0           |
$T_\mathrm{DA}$   | [s]       | `Tda`       | Voltage-regulator derivative time constant | 0.0           |
$V_A^{\max}$      | [p.u.]    | `VaMax`     | Maximum voltage-regulator output           | 4.81          |
$V_A^{\min}$      | [p.u.]    | `VaMin`     | Minimum voltage-regulator output           | -3.85         |
$K_\mathrm{FF}$   | [p.u.]    | `Kff`       | Inner regulator feedforward gain           | 1.0           |
$K_M$             | [p.u.]    | `Km`        | Inner regulator gain                       | 1.0           |
$K_\mathrm{CL}$   | [p.u.]    | `Kcl`       | Field-current limiter conversion factor    | 1.0577        |
$K_\mathrm{LR}$   | [p.u.]    | `Klr`       | Field-current limiter gain                 | 17.33         |
$I_\mathrm{LR}$   | [p.u.]    | `Ilr`       | Field-current limiter setpoint             | 4.164         |
$V_R^{\max}$      | [p.u.]    | `Vrmax`     | Maximum inner regulator output             | 4.81          |
$V_R^{\min}$      | [p.u.]    | `Vrmin`     | Minimum inner regulator output             | -3.85         |
$K_G$             | [p.u.]    | `Kg`        | Field-voltage feedback gain                | 1.0           |
$T_G$             | [s]       | `Tg`        | Field-voltage feedback time constant       | 0.02          |
$V_M^{\max}$      | [p.u.]    | `VmMax`     | Maximum rectifier control signal           | 4.81          |
$V_M^{\min}$      | [p.u.]    | `VmMin`     | Minimum rectifier control signal           | -3.85         |
$T_A$             | [s]       | `Ta`        | Rectifier firing time constant             | 0.02          |
$K_P$             | [p.u.]    | `Kp`        | Potential source gain                      | 1.0           |
$K_I$             | [p.u.]    | `Ki`        | Current source gain                        | 0.0           |
$X_L$             | [p.u.]    | `Xl`        | Potential source reactance                 | 0.0           |
$\theta_P$        | [deg]     | `ThetaPDeg` | Potential source phase angle               | 0.0           |
$K_C$             | [p.u.]    | `Kc`        | Rectifier loading factor                   | 0.04          |
$V_B^{\max}$      | [p.u.]    | `VbMax`     | Maximum rectified source voltage           | 1.5           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_\mathrm{DA}, T_G, T_A\} \\
  S^\mathrm{rate} &> 0 \\
  K_\mathrm{FF}, K_M, K_\mathrm{LR}, K_G, K_P, K_I, K_C &\ge 0 \\
  I_\mathrm{oel} &\in \{0, 1, 2, 3, 4\} \\
  I_\mathrm{uel} &\in \{0, 1, 2, 3, 4\} \\
  I_\mathrm{scl} &\in \{0, 1, 2, 3, 4\} \\
  K_\mathrm{PA}, K_\mathrm{IA} &> 0 \\
  K_\mathrm{FF} + K_M &> 0 \\
  V_A^{\min} &< V_A^{\max} \\
  V_R^{\min} &< V_R^{\max} \\
  V_M^{\min} &< V_M^{\max} \\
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
  s_{\mathrm{oel},k} &= \begin{cases} 1 & I_\mathrm{oel} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2, 3, 4\} \\
  s_{\mathrm{uel},k} &= \begin{cases} 1 & I_\mathrm{uel} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2, 3, 4\} \\
  s_{\mathrm{scl},k} &= \begin{cases} 1 & I_\mathrm{scl} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2, 3, 4\} \\
  s_\mathrm{LR} &= \begin{cases} 1 & K_\mathrm{LR} > 0\\ 0 & \text{otherwise} \end{cases} \\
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

Symbol          | Units  | Description                        | Note
----------------|--------|------------------------------------|------------------
$V_M$           | [p.u.] | Rectifier control signal           | State 1 in Fig. 1
$V_C$           | [p.u.] | Filtered terminal voltage          | State 2 in Fig. 1
$V_\mathrm{LR}$ | [p.u.] | Field-current limiter output       |
$x_I$           | [p.u.] | Voltage-regulator integral state   | State 3 in Fig. 1
$V_G$           | [p.u.] | Field-voltage feedback             | State 4 in Fig. 1
$x_D$           | [p.u.] | Voltage-regulator derivative state | State 5 in Fig. 1

#### Algebraic

Symbol           | Units  | Description                                                 | Note
-----------------|--------|-------------------------------------------------------------|------------------------
$V_X$            | [p.u.] | First high-value gate output plus filtered terminal voltage | $V_\mathrm{HV2} + V_C$
$V_A$            | [p.u.] | Limited voltage-regulator output                            |
$V_\mathrm{HV4}$ | [p.u.] | High-value gate output                                      |
$V_R$            | [p.u.] | Second low-value gate output                                |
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
  e_V &= V_\mathrm{ref} + s_{\mathrm{uel},1} V_\mathrm{uel} + s_{\mathrm{oel},1} V_\mathrm{oel} + s_{\mathrm{scl},1} V_\mathrm{scl} - V_C \\
  V_\mathrm{H2} &= e_V + s_\mathrm{uel} s_{\mathrm{uel},2}\left[\dfrac{1}{K_\mathrm{PA}}\text{max}(K_\mathrm{PA} e_V, K_\mathrm{PA} V_\mathrm{uel}) - e_V\right] \\
  V_\mathrm{HV2} &= V_X - V_C \\
  V_\mathrm{L2} &= V_\mathrm{HV2} + s_\mathrm{oel} s_{\mathrm{oel},2}\left[\dfrac{1}{K_\mathrm{PA}}\text{min}(K_\mathrm{PA} V_\mathrm{HV2}, K_\mathrm{PA} V_\mathrm{oel}) - V_\mathrm{HV2}\right] \\
  e_P &= V_\mathrm{L2} + s_\mathrm{sclo} s_{\mathrm{scl},2}\left[\dfrac{1}{K_\mathrm{PA}}\text{min}(K_\mathrm{PA} V_\mathrm{L2}, K_\mathrm{PA} V_\mathrm{sclo}) - V_\mathrm{L2}\right] + V_S + s_{\mathrm{uel},3} V_\mathrm{uel} + s_{\mathrm{oel},3} V_\mathrm{oel} + s_{\mathrm{scl},3} V_\mathrm{scl} \\
  V_\mathrm{PID} &= K_\mathrm{PA} e_P + x_I + \dfrac{K_\mathrm{DA}}{T_\mathrm{DA}}(e_P - x_D) \\
  \overline{V}_A &= V_A^{\max} + s_\mathrm{LR}\left[\text{min}(V_A^{\max}, V_\mathrm{LR}) - V_A^{\max}\right] \\
  V_I &= \text{clamp}\left(K_\mathrm{FF} V_A + K_M(V_A - V_G);\, V_R^{\min}, V_R^{\max}\right) \\
  V_\mathrm{H4} &= V_I + s_\mathrm{uel} s_{\mathrm{uel},4}\left[\text{max}(V_I, V_\mathrm{uel}) - V_I\right] \\
  V_\mathrm{L4} &= V_\mathrm{HV4} + s_\mathrm{oel} s_{\mathrm{oel},4}\left[\text{min}(V_\mathrm{HV4}, V_\mathrm{oel}) - V_\mathrm{HV4}\right] \\
  V_{E,r} &= K_{P,r} V_r - K_{P,i} V_i - k_\mathrm{base}(K_{I,r} I_i + K_{I,i} I_r) \\
  V_{E,i} &= K_{P,r} V_i + K_{P,i} V_r + k_\mathrm{base}(K_{I,r} I_r - K_{I,i} I_i) \\
  V_E &= \sqrt{s_\mathrm{W1}(V_{E,r}^2 + V_{E,i}^2) + (1 - s_\mathrm{W1}) K_P^2}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_M + \text{antiwindup}\left(V_M, \dfrac{1}{T_A}\left\{V_R + s_\mathrm{LR}\left[\text{min}(V_R, V_\mathrm{LR}) - V_R\right] - V_M\right\};\, V_M^{\min}, V_M^{\max}\right) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{V}_\mathrm{LR} + \dfrac{1}{\epsilon_T}\left[\text{max}\left(K_\mathrm{LR}(K_\mathrm{CL} I_\mathrm{LR} - I_\mathrm{fd}), V_R^{\min}\right) - V_\mathrm{LR}\right] \\
  0 &= -\dot{x}_I + \text{antiwindup}\left(V_\mathrm{PID}, K_\mathrm{IA} e_P;\, V_A^{\min}, \overline{V}_A\right) \\
  0 &= -\dot{V}_G + \dfrac{1}{T_G}(K_G E_\mathrm{fd} - V_G) \\
  0 &= -\dot{x}_D + \dfrac{1}{T_\mathrm{DA}}(e_P - x_D)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_X + V_C + V_\mathrm{H2} + s_\mathrm{sclu} s_{\mathrm{scl},2}\left[\dfrac{1}{K_\mathrm{PA}}\text{max}(K_\mathrm{PA} V_\mathrm{H2}, K_\mathrm{PA} V_\mathrm{sclu}) - V_\mathrm{H2}\right] \\
  0 &= -V_A + \text{clamp}(V_\mathrm{PID};\, V_A^{\min}, \overline{V}_A) \\
  0 &= -V_\mathrm{HV4} + V_\mathrm{H4} + s_\mathrm{sclu} s_{\mathrm{scl},4}\left[\text{max}(V_\mathrm{H4}, V_\mathrm{sclu}) - V_\mathrm{H4}\right] \\
  0 &= -V_R + V_\mathrm{L4} + s_\mathrm{sclo} s_{\mathrm{scl},4}\left[\text{min}(V_\mathrm{L4}, V_\mathrm{sclo}) - V_\mathrm{L4}\right] \\
  0 &= -V_B + \text{min}\left(V_E f\!\left(\dfrac{K_C I_\mathrm{fd}}{V_E}\right), V_B^{\max}\right) \\
  0 &= -E_\mathrm{fd} + V_M V_B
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
  V_\mathrm{LR} &\leftarrow \text{max}\left(K_\mathrm{LR}(K_\mathrm{CL} I_\mathrm{LR} - I_\mathrm{fd}), V_R^{\min}\right) \\
  V_G &\leftarrow K_G E_\mathrm{fd} \\
  V_C &\leftarrow E_C \\
  e_V &\leftarrow V_\mathrm{ref} + s_{\mathrm{uel},1} V_\mathrm{uel} + s_{\mathrm{oel},1} V_\mathrm{oel} + s_{\mathrm{scl},1} V_\mathrm{scl} - V_C \\
  V_\mathrm{H2} &\leftarrow e_V + s_\mathrm{uel} s_{\mathrm{uel},2}\left[\dfrac{1}{K_\mathrm{PA}}\text{max}(K_\mathrm{PA} e_V, K_\mathrm{PA} V_\mathrm{uel}) - e_V\right] \\
  V_X &\leftarrow V_C + V_\mathrm{H2} + s_\mathrm{sclu} s_{\mathrm{scl},2}\left[\dfrac{1}{K_\mathrm{PA}}\text{max}(K_\mathrm{PA} V_\mathrm{H2}, K_\mathrm{PA} V_\mathrm{sclu}) - V_\mathrm{H2}\right] \\
  V_\mathrm{HV2} &\leftarrow V_X - V_C \\
  V_\mathrm{L2} &\leftarrow V_\mathrm{HV2} + s_\mathrm{oel} s_{\mathrm{oel},2}\left[\dfrac{1}{K_\mathrm{PA}}\text{min}(K_\mathrm{PA} V_\mathrm{HV2}, K_\mathrm{PA} V_\mathrm{oel}) - V_\mathrm{HV2}\right] \\
  e_P &\leftarrow V_\mathrm{L2} + s_\mathrm{sclo} s_{\mathrm{scl},2}\left[\dfrac{1}{K_\mathrm{PA}}\text{min}(K_\mathrm{PA} V_\mathrm{L2}, K_\mathrm{PA} V_\mathrm{sclo}) - V_\mathrm{L2}\right] + V_S + s_{\mathrm{uel},3} V_\mathrm{uel} + s_{\mathrm{oel},3} V_\mathrm{oel} + s_{\mathrm{scl},3} V_\mathrm{scl} \\
  x_D &\leftarrow e_P \\
  V_M &\leftarrow \dfrac{E_\mathrm{fd}}{V_B} \\
  V_R &\leftarrow V_M \\
  V_\mathrm{HV4} &\leftarrow V_\mathrm{LV4} \\
  V_I &\leftarrow V_\mathrm{HV4} \\
  V_A &\leftarrow \dfrac{V_I + K_M V_G}{K_\mathrm{FF} + K_M} \\
  x_I &\leftarrow V_A
\end{aligned}
```

## Monitors

Monitor | Units  | Description                  | Note
--------|--------|------------------------------|----------------
`efd`   | [p.u.] | Field-voltage output         | $E_\mathrm{fd}$
`va`    | [p.u.] | Voltage-regulator output     | $V_A$
`vr`    | [p.u.] | Second low-value gate output | $V_R$
`vm`    | [p.u.] | Rectifier control signal     | $V_M$
`vg`    | [p.u.] | Field-voltage feedback       | $V_G$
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
