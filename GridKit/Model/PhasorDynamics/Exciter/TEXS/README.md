# TEXS

TEXS is a general-purpose transformer-fed static excitation-system model with a
PID voltage regulator, an inner field-current feedback loop, and a
field-current limiter.

## Notes

- With `Flag` false the source voltage stays at the initial terminal voltage.

## Block Diagram

![TEXS exciter block diagram](../../../../../docs/Figures/PhasorDynamics/TEXS/diagram.png)

Figure 1: TEXS exciter model. Figure courtesy of the
[PowerWorld TEXS model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20TEXS.htm).

## Model Parameters

Symbol          | Units     | JSON    | Description                                | Typical Value | Note
----------------|-----------|---------|--------------------------------------------|---------------|-------------------------------------------------------
$T_R$           | [s]       | `Tr`    | Voltage transducer time constant           | 0.0           |
$K_\mathrm{VP}$ | [p.u.]    | `Kvp`   | Voltage-regulator proportional gain        | 60.0          |
$K_\mathrm{VI}$ | [p.u./s]  | `Kvi`   | Voltage-regulator integral gain            | 30.0          |
$K_\mathrm{VD}$ | [s]       | `Kvd`   | Voltage-regulator derivative gain          | 0.0           |
$T_\mathrm{VD}$ | [s]       | `Tvd`   | Voltage-regulator derivative time constant | 0.02          |
$V_I^{\max}$    | [p.u.]    | `ViMax` | Voltage-regulator input limit              | 0.1           |
$K_\mathrm{FF}$ | [p.u.]    | `Kff`   | Feedforward gain                           | 0.0           |
$K_M$           | [p.u.]    | `Km`    | DC converter gain                          | 1.0           |
$V_R^{\max}$    | [p.u.]    | `Vrmax` | Maximum control element output             | 6.0           |
$V_R^{\min}$    | [p.u.]    | `Vrmin` | Minimum control element output             | -5.0          |
$K_G$           | [p.u.]    | `Kg`    | Field-current regulator feedback gain      | 0.0           |
$T_G$           | [s]       | `Tg`    | Field-current feedback time constant       | 0.02          |
$K_\mathrm{CL}$ | [p.u.]    | `Kcl`   | Field-current limit setpoint gain          | 1.0           |
$K_\mathrm{LR}$ | [p.u.]    | `Klr`   | Gain on field-current limit                | 10.0          |
$I_\mathrm{LR}$ | [p.u.]    | `Ilr`   | Maximum field current                      | 5.0           |
$X_C$           | [p.u.]    | `Xc`    | Exciter compounding reactance              | 0.05          |
$s_V$           | [boolean] | `Flag`  | Excitation power source flag               | `true`        | true: terminal voltage, false: constant source voltage

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_\mathrm{VD}, T_G\} \\
  s_V &\in \{0, 1\} \\
  \lvert K_\mathrm{VP}\rvert + \lvert K_\mathrm{VI}\rvert &> 0 \\
  V_I^{\max} &> 0 \\
  K_\mathrm{FF} + K_M &> 0 \\
  V_R^{\min} &< V_R^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  s_\mathrm{uel} &= \begin{cases} 1 & \text{signal \texttt{vuel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  s_\mathrm{oel} &= \begin{cases} 1 & \text{signal \texttt{voel} attached} \\ 0 & \text{otherwise} \end{cases}
\end{aligned}
```

## Model Ports

Name   | Port   | Init    | Description
-------|--------|---------|--------------------------------
`bus`  | Bus    | Known   | Terminal bus voltage
`ifd`  | Input  | Known   | Machine field current; required
`vref` | Input  | Unknown | Voltage-control reference
`vs`   | Input  | Known   | Stabilizer input signal
`vuel` | Input  | Known   | Under-excitation limiter input
`voel` | Input  | Known   | Over-excitation limiter input
`efd`  | Output | Known   | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description                | Note
-------|--------|----------------------------|------------------
$x_G$  | [p.u.] | Field-current feedback     | State 1 in Fig. 1
$V_C$  | [p.u.] | Filtered terminal voltage  | State 2 in Fig. 1
$x_D$  | [p.u.] | Regulator derivative state | State 3 in Fig. 1
$x_I$  | [p.u.] | Regulator integral state   | State 4 in Fig. 1

#### Algebraic

Symbol           | Units  | Description                       | Note
-----------------|--------|-----------------------------------|------------------------
$e_V$            | [p.u.] | Limited voltage error             |
$V_\mathrm{PID}$ | [p.u.] | Voltage-regulator output          |
$V_A$            | [p.u.] | Limited converter control voltage |
$V_R$            | [p.u.] | Low-value gate output             |
$E_\mathrm{fd}$  | [p.u.] | Field voltage                     | Published through `efd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                           | Note
-----------------|--------|---------------------------------------|-------------------
$V_r$            | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$            | [p.u.] | Terminal voltage, imaginary component | Bus input
$I_\mathrm{fd}$  | [p.u.] | Machine field current                 | Signal port `ifd`
$V_\mathrm{ref}$ | [p.u.] | Voltage-control reference             | Signal port `vref`
$V_S$            | [p.u.] | Stabilizer input signal               | Signal port `vs`
$V_\mathrm{uel}$ | [p.u.] | Under-excitation limiter input        | Signal port `vuel`
$V_\mathrm{oel}$ | [p.u.] | Over-excitation limiter input         | Signal port `voel`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`min`](../../../../CommonMath.md#minimum), [`ramp`](../../../../CommonMath.md#ramp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  u_\mathrm{PI} &= K_\mathrm{VP} e_V + x_I \\
  V_\mathrm{LR} &= \text{ramp}\left(K_\mathrm{LR}(K_\mathrm{CL} I_\mathrm{LR} - I_\mathrm{fd})\right)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_G + \dfrac{1}{T_G}(K_G I_\mathrm{fd} - x_G) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{x}_D + \dfrac{1}{T_\mathrm{VD}}(e_V - x_D) \\
  0 &= -\dot{x}_I + \text{antiwindup}(u_\mathrm{PI}, K_\mathrm{VI} e_V;\, V_R^{\min}, V_R^{\max})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + \text{clamp}(V_\mathrm{ref} + V_S + s_\mathrm{uel} V_\mathrm{uel} + s_\mathrm{oel} V_\mathrm{oel} - V_C;\, -V_I^{\max}, V_I^{\max}) \\
  0 &= -V_\mathrm{PID} + \text{clamp}(u_\mathrm{PI};\, V_R^{\min}, V_R^{\max}) + \dfrac{K_\mathrm{VD}}{T_\mathrm{VD}}(e_V - x_D) \\
  0 &= -V_A + \text{clamp}\left(K_\mathrm{FF} V_\mathrm{PID} + K_M(V_\mathrm{PID} - x_G);\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -V_R + \text{min}(V_A, V_\mathrm{LR}) \\
  0 &= -E_\mathrm{fd} + \left[s_V E_C + (1 - s_V) V_\mathrm{src}\right] V_R - X_C I_\mathrm{fd}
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
  I_\mathrm{fd} &\leftarrow \text{machine field current} \\
  V_S &\leftarrow \text{stabilizer input signal or 0} \\
  V_\mathrm{uel} &\leftarrow \text{under-excitation limiter input} \\
  V_\mathrm{oel} &\leftarrow \text{over-excitation limiter input}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  V_\mathrm{src} &\leftarrow E_C \\
  V_R &\leftarrow \dfrac{1}{E_C}(E_\mathrm{fd} + X_C I_\mathrm{fd}) \\
  V_\mathrm{LR} &\leftarrow \text{ramp}\left(K_\mathrm{LR}(K_\mathrm{CL} I_\mathrm{LR} - I_\mathrm{fd})\right) \\
  V_A &\leftarrow \text{gate input giving } V_R \\
  x_G &\leftarrow K_G I_\mathrm{fd} \\
  V_\mathrm{PID} &\leftarrow \dfrac{1}{K_\mathrm{FF} + K_M}\left[\text{clamp}^{-1}(V_A;\, V_R^{\min}, V_R^{\max}) + K_M x_G\right] \\
  u_\mathrm{PI} &\leftarrow \text{clamp}^{-1}(V_\mathrm{PID};\, V_R^{\min}, V_R^{\max}) \\
  e_V &\leftarrow \begin{cases} 0 & K_\mathrm{VI} \ne 0 \\ \dfrac{u_\mathrm{PI}}{K_\mathrm{VP}} & K_\mathrm{VI} = 0 \end{cases} \\
  x_I &\leftarrow u_\mathrm{PI} - K_\mathrm{VP} e_V \\
  x_D &\leftarrow e_V \\
  V_C &\leftarrow E_C
\end{aligned}
```

Initialization rejects $V_A$, $V_\mathrm{PID}$, or $e_V$ outside its limits and
an active field-current limiter gate.

### Output Initialization

```math
\begin{aligned}
  V_\mathrm{ref} &\leftarrow \text{clamp}^{-1}(e_V;\, -V_I^{\max}, V_I^{\max}) + V_C - V_S - V_\mathrm{uel} - V_\mathrm{oel}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor | Units  | Description              | Note
--------|--------|--------------------------|-----------------
`efd`   | [p.u.] | Field-voltage output     | $E_\mathrm{fd}$
`vr`    | [p.u.] | Low-value gate output    | $V_R$
`vpid`  | [p.u.] | Voltage-regulator output | $V_\mathrm{PID}$
