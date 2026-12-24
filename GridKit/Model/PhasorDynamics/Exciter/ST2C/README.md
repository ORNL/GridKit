# ST2C

ST2C is the IEEE 421.5-2016 static excitation-system model with a compound
source of terminal voltage and current, a proportional-integral voltage
regulator, a saturable-reactor output stage, and selectable limiter input
locations.

## Notes

- Limiter signals at the summing junction are added to the voltage error, so an
  over-excitation limiter must supply a negative signal there.
- `vscl` is the summation signal of the stator-current limiter; `vscluel` and
  `vscloel` are its take-over signals.
- `SCL` selects the stator-current limiter location drawn in Fig. 1; the
  PowerWorld parameter list has no name for it.
- `Vpidmax` and `Vpidmin` are the limits of the proportional-integral regulator
  in Fig. 1.

## Block Diagram

![ST2C exciter block diagram](../../../../../docs/Figures/PhasorDynamics/ST2C/diagram.png)

Figure 1: ST2C exciter model. Figure courtesy of the
[PowerWorld ST2C model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20ST2C.htm).

## Model Parameters

Symbol                 | Units     | JSON        | Description                             | Typical Value | Note
-----------------------|-----------|-------------|-----------------------------------------|---------------|-------------------------------------------------
$S^\mathrm{rate}$      | [MVA]     | `mva`       | Machine power base                      | 100.0         | Machine rating
$I_\mathrm{oel}$       | [integer] | `OEL`       | Over-excitation limiter input location  | 1             | 0: ignored, 1: voltage error, 2: low-value gate
$I_\mathrm{uel}$       | [integer] | `UEL`       | Under-excitation limiter input location | 1             | 0: ignored, 1: voltage error, 2: high-value gate
$I_\mathrm{scl}$       | [integer] | `SCL`       | Stator-current limiter input location   | 1             | 0: ignored, 1: voltage error, 2: gates
$T_R$                  | [s]       | `Tr`        | Voltage transducer time constant        | 0.0           |
$K_A$                  | [p.u.]    | `Ka`        | Voltage-regulator gain                  | 120.0         |
$T_A$                  | [s]       | `Ta`        | Voltage-regulator time constant         | 0.15          |
$V_R^{\max}$           | [p.u.]    | `Vrmax`     | Maximum regulator output                | 1.2           |
$V_R^{\min}$           | [p.u.]    | `Vrmin`     | Minimum regulator output                | -1.2          |
$K_E$                  | [p.u.]    | `Ke`        | Exciter field resistance constant       | 1.0           |
$T_E$                  | [s]       | `Te`        | Exciter time constant                   | 0.5           |
$K_F$                  | [p.u.]    | `Kf`        | Rate feedback gain                      | 0.05          |
$T_F$                  | [s]       | `Tf`        | Rate feedback time constant             | 1.0           |
$K_P$                  | [p.u.]    | `Kp`        | Potential source gain                   | 4.88          |
$\theta_P$             | [deg]     | `ThetaPDeg` | Potential source phase angle            | 0.0           |
$K_I$                  | [p.u.]    | `Ki`        | Current source gain                     | 8.0           |
$X_L$                  | [p.u.]    | `Xl`        | Potential source reactance              | 0.0           |
$K_C$                  | [p.u.]    | `Kc`        | Rectifier loading factor                | 1.82          |
$E_\mathrm{fd}^{\max}$ | [p.u.]    | `Efdmax`    | Maximum field voltage                   | 6.0           |
$V_B^{\max}$           | [p.u.]    | `VbMax`     | Maximum rectified source voltage        | 99.0          |
$K_\mathrm{PR}$        | [p.u.]    | `Kpr`       | Voltage-regulator proportional gain     | 1.0           |
$K_\mathrm{IR}$        | [p.u./s]  | `Kir`       | Voltage-regulator integral gain         | 0.0           |
$V_\mathrm{PI}^{\max}$ | [p.u.]    | `Vpidmax`   | Maximum PI regulator output             | 99.0          |
$V_\mathrm{PI}^{\min}$ | [p.u.]    | `Vpidmin`   | Minimum PI regulator output             | -99.0         |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_A, T_E, T_F\} \\
  S^\mathrm{rate} &> 0 \\
  K_P, K_I, K_C, K_\mathrm{IR} &\ge 0 \\
  I_\mathrm{oel} &\in \{0, 1, 2\} \\
  I_\mathrm{uel} &\in \{0, 1, 2\} \\
  I_\mathrm{scl} &\in \{0, 1, 2\} \\
  K_A &> 0 \\
  K_\mathrm{PR} &> 0 \\
  V_R^{\min} &< V_R^{\max} \\
  V_\mathrm{PI}^{\min} &< V_\mathrm{PI}^{\max} \\
  E_\mathrm{fd}^{\max} &> 0 \\
  K_P + K_I &> 0 \\
  V_B^{\max} &> 0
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
  s_{\mathrm{scl},k} &= \begin{cases} 1 & I_\mathrm{scl} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2\} \\
  K_\Sigma &= K_A K_\mathrm{PR} \\
  K_{P,r} &= K_P \cos\left(\dfrac{\pi}{180}\theta_P\right) \\
  K_{P,i} &= K_P \sin\left(\dfrac{\pi}{180}\theta_P\right) \\
  K_{I,r} &= K_I + K_{P,r} X_L \\
  K_{I,i} &= K_{P,i} X_L \\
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

Symbol          | Units  | Description               | Note
----------------|--------|---------------------------|-------------------------------------------
$E_\mathrm{fd}$ | [p.u.] | Field voltage             | State 1 in Fig. 1; published through `efd`
$V_C$           | [p.u.] | Filtered terminal voltage | State 2 in Fig. 1
$V_R$           | [p.u.] | Regulator output          | State 3 in Fig. 1
$x_F$           | [p.u.] | Rate feedback state       | State 4 in Fig. 1
$x_I$           | [p.u.] | Regulator integral state  | State 5 in Fig. 1

#### Algebraic

Symbol          | Units  | Description                                           | Note
----------------|--------|-------------------------------------------------------|----------------------
$V_\mathrm{PI}$ | [p.u.] | Limited PI regulator output                           |
$V_X$           | [p.u.] | High-value gate output plus filtered terminal voltage | $V_\mathrm{HV} + V_C$
$V_B$           | [p.u.] | Rectified source voltage                              |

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
  V_F &= \dfrac{K_F}{T_F}(E_\mathrm{fd} - x_F) \\
  e_V &= V_\mathrm{ref} + V_S + s_{\mathrm{uel},1} V_\mathrm{uel} + s_{\mathrm{oel},1} V_\mathrm{oel} + s_{\mathrm{scl},1} V_\mathrm{scl} - V_C - V_F \\
  V_\mathrm{H} &= e_V + s_\mathrm{uel} s_{\mathrm{uel},2}\left[\dfrac{1}{K_\Sigma}\text{max}(K_\Sigma e_V, K_\Sigma V_\mathrm{uel}) - e_V\right] \\
  V_\mathrm{HV} &= V_X - V_C \\
  V_\mathrm{L} &= V_\mathrm{HV} + s_\mathrm{oel} s_{\mathrm{oel},2}\left[\dfrac{1}{K_\Sigma}\text{min}(K_\Sigma V_\mathrm{HV}, K_\Sigma V_\mathrm{oel}) - V_\mathrm{HV}\right] \\
  V_\mathrm{LV} &= V_\mathrm{L} + s_\mathrm{sclo} s_{\mathrm{scl},2}\left[\dfrac{1}{K_\Sigma}\text{min}(K_\Sigma V_\mathrm{L}, K_\Sigma V_\mathrm{sclo}) - V_\mathrm{L}\right] \\
  u_\mathrm{PI} &= K_\mathrm{PR} V_\mathrm{LV} + x_I \\
  V_{E,r} &= K_{P,r} V_r - K_{P,i} V_i - k_\mathrm{base}(K_{I,r} I_i + K_{I,i} I_r) \\
  V_{E,i} &= K_{P,r} V_i + K_{P,i} V_r + k_\mathrm{base}(K_{I,r} I_r - K_{I,i} I_i) \\
  V_E &= \sqrt{V_{E,r}^2 + V_{E,i}^2}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{E}_\mathrm{fd} + \text{antiwindup}\left(E_\mathrm{fd}, \dfrac{1}{T_E}(V_R V_B - K_E E_\mathrm{fd});\, 0, E_\mathrm{fd}^{\max}\right) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{V}_R + \text{antiwindup}\left(V_R, \dfrac{1}{T_A}(K_A V_\mathrm{PI} - V_R);\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_F}(E_\mathrm{fd} - x_F) \\
  0 &= -\dot{x}_I + \text{antiwindup}\left(u_\mathrm{PI}, K_\mathrm{IR} V_\mathrm{LV};\, V_\mathrm{PI}^{\min}, V_\mathrm{PI}^{\max}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_\mathrm{PI} + \text{clamp}(u_\mathrm{PI};\, V_\mathrm{PI}^{\min}, V_\mathrm{PI}^{\max}) \\
  0 &= -V_X + V_C + V_\mathrm{H} + s_\mathrm{sclu} s_{\mathrm{scl},2}\left[\dfrac{1}{K_\Sigma}\text{max}(K_\Sigma V_\mathrm{H}, K_\Sigma V_\mathrm{sclu}) - V_\mathrm{H}\right] \\
  0 &= -V_B + \text{min}\left(V_E f\!\left(\dfrac{K_C I_\mathrm{fd}}{V_E}\right), V_B^{\max}\right)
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
  V_E &\leftarrow \sqrt{V_{E,r}^2 + V_{E,i}^2} \\
  V_B &\leftarrow \text{min}\left(V_E f\!\left(\dfrac{K_C I_\mathrm{fd}}{V_E}\right), V_B^{\max}\right) \\
  x_F &\leftarrow E_\mathrm{fd} \\
  V_C &\leftarrow E_C \\
  V_F &\leftarrow 0 \\
  e_V &\leftarrow V_\mathrm{ref} + V_S + s_{\mathrm{uel},1} V_\mathrm{uel} + s_{\mathrm{oel},1} V_\mathrm{oel} + s_{\mathrm{scl},1} V_\mathrm{scl} - V_C - V_F \\
  V_\mathrm{H} &\leftarrow e_V + s_\mathrm{uel} s_{\mathrm{uel},2}\left[\dfrac{1}{K_\Sigma}\text{max}(K_\Sigma e_V, K_\Sigma V_\mathrm{uel}) - e_V\right] \\
  V_X &\leftarrow V_C + V_\mathrm{H} + s_\mathrm{sclu} s_{\mathrm{scl},2}\left[\dfrac{1}{K_\Sigma}\text{max}(K_\Sigma V_\mathrm{H}, K_\Sigma V_\mathrm{sclu}) - V_\mathrm{H}\right] \\
  V_R &\leftarrow \dfrac{K_E E_\mathrm{fd}}{V_B} \\
  V_\mathrm{PI} &\leftarrow \dfrac{V_R}{K_A} \\
  u_\mathrm{PI} &\leftarrow V_\mathrm{PI} \\
  V_\mathrm{HV} &\leftarrow V_X - V_C \\
  V_\mathrm{L} &\leftarrow V_\mathrm{HV} + s_\mathrm{oel} s_{\mathrm{oel},2}\left[\dfrac{1}{K_\Sigma}\text{min}(K_\Sigma V_\mathrm{HV}, K_\Sigma V_\mathrm{oel}) - V_\mathrm{HV}\right] \\
  V_\mathrm{LV} &\leftarrow V_\mathrm{L} + s_\mathrm{sclo} s_{\mathrm{scl},2}\left[\dfrac{1}{K_\Sigma}\text{min}(K_\Sigma V_\mathrm{L}, K_\Sigma V_\mathrm{sclo}) - V_\mathrm{L}\right] \\
  x_I &\leftarrow u_\mathrm{PI} - K_\mathrm{PR} V_\mathrm{LV}
\end{aligned}
```

## Monitors

Monitor | Units  | Description                 | Note
--------|--------|-----------------------------|----------------
`efd`   | [p.u.] | Field-voltage output        | $E_\mathrm{fd}$
`vr`    | [p.u.] | Regulator output            | $V_R$
`vpi`   | [p.u.] | Limited PI regulator output | $V_\mathrm{PI}$
`vb`    | [p.u.] | Rectified source voltage    | $V_B$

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
