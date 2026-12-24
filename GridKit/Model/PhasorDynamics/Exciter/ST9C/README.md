# ST9C

ST9C is the IEEE 421.5-2016 static excitation-system model with a potential,
compound, or constant source, a proportional-integral voltage regulator with a
deadband differential part, an integral time constant that changes when the
under-excitation limiter takes over, and selectable limiter input locations.

## Notes

- Limiter signals at the summing junction are added to the voltage error, so an
  over-excitation limiter must supply a negative signal there.
- `vscl` is the summation signal of the stator-current limiter; `vscluel` and
  `vscloel` are its take-over signals.
- Fig. 1 draws the summation signal of the stator-current limiter at the
  voltage-measurement junction, where its sign would be reversed; it is added
  to the voltage error, as the PowerWorld text and the other C-type models do.
- The integral state follows $V_\mathrm{LV}$, so it needs no limits of its own.

## Block Diagram

![ST9C exciter block diagram](../../../../../docs/Figures/PhasorDynamics/ST9C/diagram.png)

Figure 1: ST9C exciter model. Figure courtesy of the
[PowerWorld ST9C model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20ST9C.htm).

## Model Parameters

Symbol            | Units     | JSON        | Description                                     | Typical Value | Note
------------------|-----------|-------------|-------------------------------------------------|---------------|----------------------------------------------------
$S^\mathrm{rate}$ | [MVA]     | `mva`       | Machine power base                              | 100.0         | Machine rating
$I_\mathrm{oel}$  | [integer] | `OEL`       | Over-excitation limiter input location          | 1             | 0: ignored, 1: voltage error, 2: take-over gate
$I_\mathrm{uel}$  | [integer] | `UEL`       | Under-excitation limiter input location         | 1             | 0: ignored, 1: voltage error, 2: take-over gate
$I_\mathrm{scl}$  | [integer] | `SCL`       | Stator-current limiter input location           | 1             | 0 or 1: voltage error, 2: take-over gates
$S_\mathrm{W1}$   | [integer] | `SW1`       | Power source selector                           | 1             | 1: terminal voltage and current, 2: constant source
$T_R$             | [s]       | `Tr`        | Voltage transducer time constant                | 0.0           |
$T_\mathrm{CD}$   | [s]       | `Tcd`       | Differential part time constant                 | 0.06          |
$T_\mathrm{BD}$   | [s]       | `Tbd`       | Differential part filter time constant          | 0.03          |
$Z_A$             | [p.u.]    | `Za`        | Differential part deadband                      | 0.036         |
$K_A$             | [p.u.]    | `Ka`        | Voltage-regulator gain                          | 12.0          |
$K_U$             | [p.u.]    | `Ku`        | Under-excitation take-over activation gain      | 10000.0       |
$T_A$             | [s]       | `Ta`        | Voltage-regulator integral time constant        | 2.0           |
$T_\mathrm{AUEL}$ | [s]       | `Tauel`     | Under-excitation limiter integral time constant | 2.0           |
$V_R^{\max}$      | [p.u.]    | `Vrmax`     | Maximum regulator output                        | 1.0           |
$V_R^{\min}$      | [p.u.]    | `Vrmin`     | Minimum regulator output                        | -0.866        |
$K_\mathrm{AS}$   | [p.u.]    | `Kas`       | Power converter gain                            | 6.1           |
$T_\mathrm{AS}$   | [s]       | `Tas`       | Power converter firing time constant            | 0.0018        |
$K_P$             | [p.u.]    | `Kp`        | Potential source gain                           | 1.0           |
$\theta_P$        | [deg]     | `ThetaPDeg` | Potential source phase angle                    | 0.0           |
$K_I$             | [p.u.]    | `Ki`        | Current source gain                             | 0.0           |
$X_L$             | [p.u.]    | `Xl`        | Potential source reactance                      | 0.0           |
$K_C$             | [p.u.]    | `Kc`        | Rectifier loading factor                        | 0.0           |
$V_B^{\max}$      | [p.u.]    | `VbMax`     | Maximum rectified source voltage                | 11.63         |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_\mathrm{BD}, T_A, T_\mathrm{AUEL}, T_\mathrm{AS}\} \\
  S^\mathrm{rate} &> 0 \\
  T_\mathrm{CD}, Z_A, K_U, K_P, K_I, K_C &\ge 0 \\
  I_\mathrm{oel} &\in \{0, 1, 2\} \\
  I_\mathrm{uel} &\in \{0, 1, 2\} \\
  I_\mathrm{scl} &\in \{0, 1, 2\} \\
  K_A &> 0 \\
  K_\mathrm{AS} &> 0 \\
  V_R^{\min} &< V_R^{\max} \\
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
  s_{\mathrm{oel},k} &= \begin{cases} 1 & I_\mathrm{oel} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2\} \\
  s_{\mathrm{uel},k} &= \begin{cases} 1 & I_\mathrm{uel} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2\} \\
  s_{\mathrm{scl},1} &= \begin{cases} 1 & I_\mathrm{scl} < 2\\ 0 & \text{otherwise} \end{cases} \\
  s_{\mathrm{scl},2} &= \begin{cases} 1 & I_\mathrm{scl} = 2\\ 0 & \text{otherwise} \end{cases} \\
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

Symbol          | Units  | Description                    | Note
----------------|--------|--------------------------------|------------------
$V_\mathrm{AS}$ | [p.u.] | Power converter control signal | State 1 in Fig. 1
$V_C$           | [p.u.] | Filtered terminal voltage      | State 2 in Fig. 1
$x_I$           | [p.u.] | Integral state                 | State 3 in Fig. 1
$x_D$           | [p.u.] | Differential part state        | State 4 in Fig. 1

#### Algebraic

Symbol          | Units  | Description                                | Note
----------------|--------|--------------------------------------------|------------------------
$V_\Sigma$      | [p.u.] | High-value gate output plus integral state | $V_\mathrm{HV} + x_I$
$V_B$           | [p.u.] | Rectified source voltage                   |
$E_\mathrm{fd}$ | [p.u.] | Field voltage                              | Published through `efd`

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

Functions: [`clamp`](../../../../CommonMath.md#clamp), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum).

The rectifier loading curve $f(I_N)$ is defined in
[Appendix A](#appendix-a-rectifier-loading).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_D &= \dfrac{T_\mathrm{CD}}{T_\mathrm{BD}}(V_C - x_D) \\
  e_V &= V_\mathrm{ref} + V_S + s_{\mathrm{uel},1} V_\mathrm{uel} + s_{\mathrm{oel},1} V_\mathrm{oel} + s_{\mathrm{scl},1} V_\mathrm{scl} - V_C - \left[V_D - \text{clamp}(V_D;\, -Z_A, Z_A)\right] \\
  u_A &= K_A e_V \\
  V_\mathrm{H} &= u_A + s_\mathrm{uel} s_{\mathrm{uel},2}\left[\text{max}(u_A, V_\mathrm{uel}) - u_A\right] \\
  k_B &= \text{min}\left(K_U(V_\Sigma - x_I - u_A), 1\right) \\
  V_R &= \text{clamp}(V_\Sigma;\, V_R^{\min}, V_R^{\max}) \\
  V_\mathrm{L} &= V_R + s_\mathrm{oel} s_{\mathrm{oel},2}\left[\text{min}(V_R, V_\mathrm{oel}) - V_R\right] \\
  V_\mathrm{LV} &= V_\mathrm{L} + s_\mathrm{sclo} s_{\mathrm{scl},2}\left[\text{min}(V_\mathrm{L}, V_\mathrm{sclo}) - V_\mathrm{L}\right] \\
  V_{E,r} &= K_{P,r} V_r - K_{P,i} V_i - k_\mathrm{base}(K_{I,r} I_i + K_{I,i} I_r) \\
  V_{E,i} &= K_{P,r} V_i + K_{P,i} V_r + k_\mathrm{base}(K_{I,r} I_r - K_{I,i} I_i) \\
  V_E &= \sqrt{s_\mathrm{W1}(V_{E,r}^2 + V_{E,i}^2) + (1 - s_\mathrm{W1}) K_P^2}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_\mathrm{AS} + \dfrac{1}{T_\mathrm{AS}}(K_\mathrm{AS} V_\mathrm{LV} - V_\mathrm{AS}) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{x}_I + \left(\dfrac{k_B}{T_\mathrm{AUEL}} + \dfrac{1 - k_B}{T_A}\right)(V_\mathrm{LV} - x_I) \\
  0 &= -\dot{x}_D + \dfrac{1}{T_\mathrm{BD}}(V_C - x_D)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_\Sigma + x_I + V_\mathrm{H} + s_\mathrm{sclu} s_{\mathrm{scl},2}\left[\text{max}(V_\mathrm{H}, V_\mathrm{sclu}) - V_\mathrm{H}\right] \\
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
  x_D &\leftarrow V_C \\
  V_\mathrm{AS} &\leftarrow \dfrac{E_\mathrm{fd}}{V_B} \\
  V_D &\leftarrow 0 \\
  e_V &\leftarrow V_\mathrm{ref} + V_S + s_{\mathrm{uel},1} V_\mathrm{uel} + s_{\mathrm{oel},1} V_\mathrm{oel} + s_{\mathrm{scl},1} V_\mathrm{scl} - V_C - \left[V_D - \text{clamp}(V_D;\, -Z_A, Z_A)\right] \\
  u_A &\leftarrow K_A e_V \\
  V_\mathrm{H} &\leftarrow u_A + s_\mathrm{uel} s_{\mathrm{uel},2}\left[\text{max}(u_A, V_\mathrm{uel}) - u_A\right] \\
  V_\mathrm{LV} &\leftarrow \dfrac{V_\mathrm{AS}}{K_\mathrm{AS}} \\
  x_I &\leftarrow V_\mathrm{LV} \\
  V_\Sigma &\leftarrow x_I + V_\mathrm{H} + s_\mathrm{sclu} s_{\mathrm{scl},2}\left[\text{max}(V_\mathrm{H}, V_\mathrm{sclu}) - V_\mathrm{H}\right]
\end{aligned}
```

## Monitors

Monitor | Units  | Description                    | Note
--------|--------|--------------------------------|----------------
`efd`   | [p.u.] | Field-voltage output           | $E_\mathrm{fd}$
`vas`   | [p.u.] | Power converter control signal | $V_\mathrm{AS}$
`vb`    | [p.u.] | Rectified source voltage       | $V_B$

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
