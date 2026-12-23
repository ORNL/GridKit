# ESDC4B

ESDC4B is the IEEE DC4B excitation-system model, a DC commutator exciter with a
PID voltage regulator and an amplifier supplied from the generator terminals.

## Notes

- $V_\mathrm{oel}$ is subtracted from the voltage error, so a limiter summed
  there must supply a positive signal.

## Block Diagram

![ESDC4B exciter block diagram](../../../../../docs/Figures/PhasorDynamics/ESDC4B/diagram.png)

Figure 1: ESDC4B exciter model. Figure courtesy of the
[PowerWorld ESDC4B model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20DC4B%20and%20ESDC4B.htm).

## Model Parameters

Symbol           | Units     | JSON     | Description                               | Typical Value | Note
-----------------|-----------|----------|-------------------------------------------|---------------|-------------------------------------------------------------
$T_R$            | [s]       | `Tr`     | Voltage transducer time constant          | 0.0           |
$K_A$            | [p.u.]    | `Ka`     | Amplifier gain                            | 1.0           |
$T_A$            | [s]       | `Ta`     | Amplifier time constant                   | 0.2           |
$K_P$            | [p.u.]    | `Kp`     | Regulator proportional gain               | 80.0          |
$K_I$            | [p.u./s]  | `Ki`     | Regulator integral gain                   | 20.0          |
$K_D$            | [s]       | `Kd`     | Regulator derivative gain                 | 20.0          |
$T_D$            | [s]       | `Td`     | Regulator derivative time constant        | 0.01          |
$V_R^{\max}$     | [p.u.]    | `Vrmax`  | Maximum amplifier output at rated voltage | 2.7           |
$V_R^{\min}$     | [p.u.]    | `Vrmin`  | Minimum amplifier output at rated voltage | -0.9          |
$K_E$            | [p.u.]    | `Ke`     | Exciter field resistance constant         | 1.0           |
$T_E$            | [s]       | `Te`     | Exciter time constant                     | 0.8           |
$K_F$            | [p.u.]    | `Kf`     | Rate feedback gain                        | 0.0           |
$T_F$            | [s]       | `Tf`     | Rate feedback time constant               | 1.0           |
$E_1$            | [p.u.]    | `E1`     | First saturation voltage point            | 1.75          |
$S_E(E_1)$       | [p.u.]    | `SE1`    | Saturation coefficient at E1              | 0.08          |
$E_2$            | [p.u.]    | `E2`     | Second saturation voltage point           | 2.33          |
$S_E(E_2)$       | [p.u.]    | `SE2`    | Saturation coefficient at E2              | 0.27          |
$V_E^{\min}$     | [p.u.]    | `Vemin`  | Minimum exciter voltage                   | 0.0           |
$I_\mathrm{oel}$ | [integer] | `OEL`    | Over-excitation limiter input location    | 0             | 0 or 1: subtracted from the voltage error, 2: low-value gate
$I_\mathrm{uel}$ | [integer] | `UEL`    | Under-excitation limiter input location   | 0             | 0 or 1: added to the voltage error, 2: high-value gate
$s_\mathrm{spd}$ | [boolean] | `Spdmlt` | Speed-multiplier flag                     | `false`       |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_A, T_D, T_E, T_F\} \\
  s_\mathrm{spd} &\in \{0, 1\} \\
  I_\mathrm{oel} &\in \{0, 1, 2\} \\
  I_\mathrm{uel} &\in \{0, 1, 2\} \\
  K_A &> 0 \\
  \lvert K_P\rvert + \lvert K_I\rvert &> 0 \\
  V_R^{\min} &< V_R^{\max}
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
  s_{\mathrm{oel},2} &= \begin{cases} 1 & I_\mathrm{oel} = 2 \\
  0 & \text{otherwise} \end{cases} \\
  s_{\mathrm{uel},2} &= \begin{cases} 1 & I_\mathrm{uel} = 2 \\
  0 & \text{otherwise} \end{cases} \\
  s_\mathrm{uel} &= \begin{cases} 1 & \text{signal \texttt{vuel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  s_\mathrm{oel} &= \begin{cases} 1 & \text{signal \texttt{voel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  C &= \sqrt{\dfrac{E_2 S_E(E_2)}{E_1 S_E(E_1)}} \\
  S_A &= \dfrac{C E_1 - E_2}{C - 1} \\
  S_B &= \dfrac{E_1 S_E(E_1)}{(E_1 - S_A)^2}
\end{aligned}
```

A zero saturation value at one point places $S_A$ at that point.

## Model Ports

Name    | Port   | Init    | Description
--------|--------|---------|-------------------------------
`bus`   | Bus    | Known   | Terminal bus voltage
`speed` | Input  | Known   | Machine speed deviation
`vref`  | Input  | Unknown | Voltage-control reference
`vs`    | Input  | Known   | Stabilizer input signal
`vuel`  | Input  | Known   | Under-excitation limiter input
`voel`  | Input  | Known   | Over-excitation limiter input
`efd`   | Output | Known   | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description                | Note
-------|--------|----------------------------|------------------
$V_E$  | [p.u.] | Exciter voltage            | State 1 in Fig. 1
$V_C$  | [p.u.] | Filtered terminal voltage  | State 2 in Fig. 1
$x_I$  | [p.u.] | Regulator integral state   | State 3 in Fig. 1
$x_D$  | [p.u.] | Regulator derivative state | State 4 in Fig. 1
$x_A$  | [p.u.] | Amplifier state            | State 5 in Fig. 1
$x_F$  | [p.u.] | Rate feedback state        | State 6 in Fig. 1

#### Algebraic

Symbol           | Units  | Description                  | Note
-----------------|--------|------------------------------|------------------------
$e_V$            | [p.u.] | Voltage error                |
$V_\mathrm{PID}$ | [p.u.] | Limited PID regulator output |
$V_R$            | [p.u.] | Limited amplifier output     |
$E_\mathrm{fd}$  | [p.u.] | Field voltage                | Published through `efd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                           | Note
-----------------|--------|---------------------------------------|--------------------
$V_r$            | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$            | [p.u.] | Terminal voltage, imaginary component | Bus input
$\omega$         | [p.u.] | Machine speed deviation               | Signal port `speed`
$V_\mathrm{ref}$ | [p.u.] | Voltage-control reference             | Signal port `vref`
$V_S$            | [p.u.] | Stabilizer input signal               | Signal port `vs`
$V_\mathrm{uel}$ | [p.u.] | Under-excitation limiter input        | Signal port `vuel`
$V_\mathrm{oel}$ | [p.u.] | Over-excitation limiter input         | Signal port `voel`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum), [`qramp`](../../../../CommonMath.md#quadratic-ramp).

The lower-limit rule $\text{awmin}$ is defined in
[Appendix A](#appendix-a-lower-limit-antiwindup).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_F &= \dfrac{K_F}{T_F}(V_E - x_F) \\
  u_\mathrm{PID} &= K_P e_V + x_I + \dfrac{K_D}{T_D}(e_V - x_D) \\
  V_\mathrm{HV} &= V_\mathrm{PID} + s_{\mathrm{uel},2} s_\mathrm{uel}\left[\text{max}(V_\mathrm{PID}, V_\mathrm{uel}) - V_\mathrm{PID}\right] \\
  V_\mathrm{LV} &= V_\mathrm{HV} + s_{\mathrm{oel},2} s_\mathrm{oel}\left[\text{min}(V_\mathrm{HV}, V_\mathrm{oel}) - V_\mathrm{HV}\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_E + \text{awmin}\left(V_E, \dfrac{1}{T_E}\left[V_R - K_E V_E - S_B\,\text{qramp}(V_E - S_A)\right];\, V_E^{\min}\right) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{x}_I + \text{antiwindup}\left(u_\mathrm{PID}, K_I e_V;\, \dfrac{V_R^{\min}}{K_A}, \dfrac{V_R^{\max}}{K_A}\right) \\
  0 &= -\dot{x}_D + \dfrac{1}{T_D}(e_V - x_D) \\
  0 &= -\dot{x}_A + \text{antiwindup}\left(x_A, \dfrac{1}{T_A}(K_A E_C V_\mathrm{LV} - x_A);\, E_C V_R^{\min}, E_C V_R^{\max}\right) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_F}(V_E - x_F)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + V_\mathrm{ref} + V_S + (1 - s_{\mathrm{uel},2})V_\mathrm{uel} - (1 - s_{\mathrm{oel},2})V_\mathrm{oel} - V_C - V_F \\
  0 &= -V_\mathrm{PID} + \text{clamp}\left(u_\mathrm{PID};\, \dfrac{V_R^{\min}}{K_A}, \dfrac{V_R^{\max}}{K_A}\right) \\
  0 &= -V_R + \text{clamp}(x_A;\, E_C V_R^{\min}, E_C V_R^{\max}) \\
  0 &= -E_\mathrm{fd} + (1 + s_\mathrm{spd}\omega) V_E
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  V_r, V_i &\leftarrow \text{terminal bus voltage} \\
  E_\mathrm{fd} &\leftarrow \text{field voltage} \\
  \omega &\leftarrow \text{machine speed deviation or 0} \\
  V_S &\leftarrow \text{stabilizer input signal or 0} \\
  V_\mathrm{uel} &\leftarrow \text{under-excitation limiter input} \\
  V_\mathrm{oel} &\leftarrow \text{over-excitation limiter input}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  V_E &\leftarrow \dfrac{E_\mathrm{fd}}{1 + s_\mathrm{spd}\omega} \\
  V_R &\leftarrow K_E V_E + S_B\,\text{qramp}(V_E - S_A) \\
  x_A &\leftarrow \text{clamp}^{-1}(V_R;\, E_C V_R^{\min}, E_C V_R^{\max}) \\
  V_\mathrm{LV} &\leftarrow \dfrac{x_A}{K_A E_C} \\
  V_\mathrm{PID} &\leftarrow \text{gate input giving } V_\mathrm{LV} \\
  u_\mathrm{PID} &\leftarrow \text{clamp}^{-1}\left(V_\mathrm{PID};\, \dfrac{V_R^{\min}}{K_A}, \dfrac{V_R^{\max}}{K_A}\right) \\
  e_V &\leftarrow \begin{cases} 0 & K_I \ne 0 \\ \dfrac{u_\mathrm{PID}}{K_P} & K_I = 0 \end{cases} \\
  x_I &\leftarrow u_\mathrm{PID} - K_P e_V \\
  x_D &\leftarrow e_V \\
  x_F &\leftarrow V_E \\
  V_C &\leftarrow E_C
\end{aligned}
```

Initialization rejects $V_E$ below $V_E^{\min}$, $V_R$ or $V_\mathrm{PID}$
outside its limits, and an active limiter gate.

### Output Initialization

```math
\begin{aligned}
  V_\mathrm{ref} &\leftarrow e_V + V_C - V_S - (1 - s_{\mathrm{uel},2})V_\mathrm{uel} + (1 - s_{\mathrm{oel},2})V_\mathrm{oel}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor | Units  | Description                  | Note
--------|--------|------------------------------|-----------------
`efd`   | [p.u.] | Field-voltage output         | $E_\mathrm{fd}$
`ve`    | [p.u.] | Exciter voltage              | $V_E$
`vr`    | [p.u.] | Limited amplifier output     | $V_R$
`vpid`  | [p.u.] | Limited PID regulator output | $V_\mathrm{PID}$

## Appendix A: Lower-Limit Antiwindup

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
