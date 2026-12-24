# DC2C

DC2C is the IEEE 421.5-2016 excitation-system model of a DC commutator exciter
whose voltage regulator is supplied from the generator terminals, with rate
feedback and selectable limiter input locations.

## Notes

- Limiter signals at the summing junction are added to the voltage error, so an
  over-excitation limiter must supply a negative signal there.
- `vscl` is the summation signal of the stator-current limiter; `vscluel` and
  `vscloel` are its take-over signals.
- `Ke` is used as given; a value of 0 is not replaced by a calculated one.

## Block Diagram

![DC2C exciter block diagram](../../../../../docs/Figures/PhasorDynamics/DC2C/diagram.png)

Figure 1: DC2C exciter model. Figure courtesy of the
[PowerWorld DC2C model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20DC2C.htm).

## Model Parameters

Symbol           | Units     | JSON     | Description                             | Typical Value | Note
-----------------|-----------|----------|-----------------------------------------|---------------|---------------------------------------------
$I_\mathrm{oel}$ | [integer] | `OEL`    | Over-excitation limiter input location  | 1             | 0: ignored, 1: error sum, 2: low-value gate
$I_\mathrm{uel}$ | [integer] | `UEL`    | Under-excitation limiter input location | 1             | 0: ignored, 1: error sum, 2: high-value gate
$I_\mathrm{scl}$ | [integer] | `SCL`    | Stator-current limiter input location   | 1             | 0: ignored, 1: error sum, 2: gates
$T_R$            | [s]       | `Tr`     | Voltage transducer time constant        | 0.0           |
$K_A$            | [p.u.]    | `Ka`     | Voltage-regulator gain                  | 300.0         |
$T_A$            | [s]       | `Ta`     | Voltage-regulator time constant         | 0.01          |
$T_B$            | [s]       | `Tb`     | Lead-lag denominator time constant      | 0.0           |
$T_C$            | [s]       | `Tc`     | Lead-lag numerator time constant        | 0.0           |
$V_R^{\max}$     | [p.u.]    | `Vrmax`  | Maximum regulator output                | 4.95          |
$V_R^{\min}$     | [p.u.]    | `Vrmin`  | Minimum regulator output                | -4.9          |
$K_E$            | [p.u.]    | `Ke`     | Exciter field resistance constant       | 1.0           |
$T_E$            | [s]       | `Te`     | Exciter time constant                   | 1.33          |
$K_F$            | [p.u.]    | `Kf`     | Rate feedback gain                      | 0.1           |
$T_{F1}$         | [s]       | `Tf1`    | Rate feedback time constant             | 0.675         |
$E_1$            | [p.u.]    | `E1`     | First saturation voltage point          | 3.05          |
$S_E(E_1)$       | [p.u.]    | `SE1`    | Saturation coefficient at E1            | 0.279         |
$E_2$            | [p.u.]    | `E2`     | Second saturation voltage point         | 2.29          |
$S_E(E_2)$       | [p.u.]    | `SE2`    | Saturation coefficient at E2            | 0.117         |
$V_E^{\max}$     | [p.u.]    | `Vemax`  | Maximum exciter voltage                 | 99.0          |
$V_E^{\min}$     | [p.u.]    | `Vemin`  | Minimum exciter voltage                 | 0.0           |
$s_\mathrm{spd}$ | [boolean] | `Spdmlt` | Speed-multiplier flag                   | `false`       |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_A, T_B, T_E, T_{F1}\} \\
  T_C &\ge 0 \\
  s_\mathrm{spd} &\in \{0, 1\} \\
  I_\mathrm{oel} &\in \{0, 1, 2\} \\
  I_\mathrm{uel} &\in \{0, 1, 2\} \\
  I_\mathrm{scl} &\in \{0, 1, 2\} \\
  K_A &> 0 \\
  V_R^{\min} &< V_R^{\max} \\
  V_E^{\min} &< V_E^{\max}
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
  s_{\mathrm{oel},k} &= \begin{cases} 1 & I_\mathrm{oel} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2\} \\
  s_{\mathrm{uel},k} &= \begin{cases} 1 & I_\mathrm{uel} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2\} \\
  s_{\mathrm{scl},k} &= \begin{cases} 1 & I_\mathrm{scl} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2\} \\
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
----------------|--------|---------------------------|------------------
$V_E$           | [p.u.] | Exciter voltage           | State 1 in Fig. 1
$V_C$           | [p.u.] | Filtered terminal voltage | State 2 in Fig. 1
$x_A$           | [p.u.] | Amplifier state           | State 3 in Fig. 1
$x_F$           | [p.u.] | Rate feedback state       | State 4 in Fig. 1
$x_\mathrm{LL}$ | [p.u.] | Lead-lag state            | State 5 in Fig. 1

#### Algebraic

Symbol          | Units  | Description              | Note
----------------|--------|--------------------------|------------------------
$e_V$           | [p.u.] | Voltage error            |
$V_\mathrm{HV}$ | [p.u.] | High-value gate output   |
$V_\mathrm{LV}$ | [p.u.] | Low-value gate output    |
$V_R$           | [p.u.] | Limited regulator output |
$E_\mathrm{fd}$ | [p.u.] | Field voltage            | Published through `efd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol            | Units  | Description                                        | Note
------------------|--------|----------------------------------------------------|----------------------
$V_r$             | [p.u.] | Terminal voltage, real component                   | Bus input
$V_i$             | [p.u.] | Terminal voltage, imaginary component              | Bus input
$\omega$          | [p.u.] | Machine speed deviation                            | Signal port `speed`
$V_\mathrm{ref}$  | [p.u.] | Voltage-control reference                          | Signal port `vref`
$V_S$             | [p.u.] | Stabilizer input signal                            | Signal port `vs`
$V_\mathrm{uel}$  | [p.u.] | Under-excitation limiter input                     | Signal port `vuel`
$V_\mathrm{oel}$  | [p.u.] | Over-excitation limiter input                      | Signal port `voel`
$V_\mathrm{scl}$  | [p.u.] | Stator-current limiter summation input             | Signal port `vscl`
$V_\mathrm{sclu}$ | [p.u.] | Stator-current limiter under-excitation gate input | Signal port `vscluel`
$V_\mathrm{sclo}$ | [p.u.] | Stator-current limiter over-excitation gate input  | Signal port `vscloel`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum), [`qramp`](../../../../CommonMath.md#quadratic-ramp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_F &= \dfrac{K_F}{T_{F1}}(V_E - x_F) \\
  V_\mathrm{LL} &= \text{leadlag}(e_V, x_\mathrm{LL}; T_C, T_B) \\
  V_\mathrm{H} &= V_\mathrm{LL} + s_\mathrm{uel} s_{\mathrm{uel},2}\left[\dfrac{1}{K_A}\text{max}(K_A V_\mathrm{LL}, K_A V_\mathrm{uel}) - V_\mathrm{LL}\right] \\
  V_\mathrm{L} &= V_\mathrm{HV} + s_\mathrm{oel} s_{\mathrm{oel},2}\left[\dfrac{1}{K_A}\text{min}(K_A V_\mathrm{HV}, K_A V_\mathrm{oel}) - V_\mathrm{HV}\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_E + \text{antiwindup}\left(V_E, \dfrac{1}{T_E}\left[V_R - K_E V_E - S_B\,\text{qramp}(V_E - S_A)\right];\, V_E^{\min}, V_E^{\max}\right) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{x}_A + \text{antiwindup}\left(x_A, \dfrac{1}{T_A}(K_A V_\mathrm{LV} - x_A);\, E_C V_R^{\min}, E_C V_R^{\max}\right) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_{F1}}(V_E - x_F) \\
  0 &= -\dot{x}_\mathrm{LL} + \dfrac{1}{T_B}(e_V - x_\mathrm{LL})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + V_\mathrm{ref} + V_S + s_{\mathrm{uel},1} V_\mathrm{uel} + s_{\mathrm{oel},1} V_\mathrm{oel} + s_{\mathrm{scl},1} V_\mathrm{scl} - V_C - V_F \\
  0 &= -V_\mathrm{HV} + V_\mathrm{H} + s_\mathrm{sclu} s_{\mathrm{scl},2}\left[\dfrac{1}{K_A}\text{max}(K_A V_\mathrm{H}, K_A V_\mathrm{sclu}) - V_\mathrm{H}\right] \\
  0 &= -V_\mathrm{LV} + V_\mathrm{L} + s_\mathrm{sclo} s_{\mathrm{scl},2}\left[\dfrac{1}{K_A}\text{min}(K_A V_\mathrm{L}, K_A V_\mathrm{sclo}) - V_\mathrm{L}\right] \\
  0 &= -V_R + \text{clamp}(x_A;\, E_C V_R^{\min}, E_C V_R^{\max}) \\
  0 &= -E_\mathrm{fd} + (1 + s_\mathrm{spd}\omega) V_E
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
  V_E &\leftarrow \dfrac{E_\mathrm{fd}}{1 + s_\mathrm{spd}\omega} \\
  x_F &\leftarrow V_E \\
  V_F &\leftarrow 0 \\
  e_V &\leftarrow V_\mathrm{ref} + V_S + s_{\mathrm{uel},1} V_\mathrm{uel} + s_{\mathrm{oel},1} V_\mathrm{oel} + s_{\mathrm{scl},1} V_\mathrm{scl} - V_C - V_F \\
  x_\mathrm{LL} &\leftarrow e_V \\
  V_\mathrm{LL} &\leftarrow x_\mathrm{LL} \\
  V_\mathrm{H} &\leftarrow V_\mathrm{LL} + s_\mathrm{uel} s_{\mathrm{uel},2}\left[\dfrac{1}{K_A}\text{max}(K_A V_\mathrm{LL}, K_A V_\mathrm{uel}) - V_\mathrm{LL}\right] \\
  V_\mathrm{HV} &\leftarrow V_\mathrm{H} + s_\mathrm{sclu} s_{\mathrm{scl},2}\left[\dfrac{1}{K_A}\text{max}(K_A V_\mathrm{H}, K_A V_\mathrm{sclu}) - V_\mathrm{H}\right] \\
  V_\mathrm{L} &\leftarrow V_\mathrm{HV} + s_\mathrm{oel} s_{\mathrm{oel},2}\left[\dfrac{1}{K_A}\text{min}(K_A V_\mathrm{HV}, K_A V_\mathrm{oel}) - V_\mathrm{HV}\right] \\
  V_\mathrm{LV} &\leftarrow V_\mathrm{L} + s_\mathrm{sclo} s_{\mathrm{scl},2}\left[\dfrac{1}{K_A}\text{min}(K_A V_\mathrm{L}, K_A V_\mathrm{sclo}) - V_\mathrm{L}\right] \\
  x_A &\leftarrow \min\left(\max\left(K_A V_\mathrm{LV}, E_C V_R^{\min}\right), E_C V_R^{\max}\right) \\
  V_R &\leftarrow \text{clamp}(x_A;\, E_C V_R^{\min}, E_C V_R^{\max})
\end{aligned}
```

A limited state starts within its limits.

## Monitors

Monitor | Units  | Description          | Note
--------|--------|----------------------|----------------
`efd`   | [p.u.] | Field-voltage output | $E_\mathrm{fd}$
`ve`    | [p.u.] | Exciter voltage      | $V_E$
`vr`    | [p.u.] | Regulator output     | $V_R$
