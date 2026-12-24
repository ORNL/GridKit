# EXST4B

EXST4B is the IEEE type ST4B static excitation-system model with a potential-
or compound-source rectifier, a proportional-integral voltage regulator, and an
inner proportional-integral regulator of the field voltage.

## Notes

None.

## Block Diagram

![EXST4B exciter block diagram](../../../../../docs/Figures/PhasorDynamics/EXST4B/diagram.png)

Figure 1: EXST4B exciter model. Figure courtesy of the
[PowerWorld EXST4B model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20EXST4B.htm).

## Model Parameters

Symbol            | Units    | JSON        | Description                       | Typical Value | Note
------------------|----------|-------------|-----------------------------------|---------------|---------------
$S^\mathrm{rate}$ | [MVA]    | `mva`       | Machine power base                | 100.0         | Machine rating
$T_R$             | [s]      | `Tr`        | Voltage transducer time constant  | 0.0           |
$K_\mathrm{PR}$   | [p.u.]   | `Kpr`       | Regulator proportional gain       | 10.75         |
$K_\mathrm{IR}$   | [p.u./s] | `Kir`       | Regulator integral gain           | 10.75         |
$T_A$             | [s]      | `Ta`        | Voltage-regulator time constant   | 0.02          |
$V_R^{\max}$      | [p.u.]   | `Vrmax`     | Maximum regulator output          | 1.0           |
$V_R^{\min}$      | [p.u.]   | `Vrmin`     | Minimum regulator output          | -0.87         |
$K_\mathrm{PM}$   | [p.u.]   | `Kpm`       | Inner regulator proportional gain | 1.0           |
$K_\mathrm{IM}$   | [p.u./s] | `Kim`       | Inner regulator integral gain     | 0.0           |
$V_M^{\max}$      | [p.u.]   | `VmMax`     | Maximum inner regulator output    | 99.0          |
$V_M^{\min}$      | [p.u.]   | `VmMin`     | Minimum inner regulator output    | -99.0         |
$K_G$             | [p.u.]   | `Kg`        | Field-voltage feedback gain       | 0.0           |
$K_P$             | [p.u.]   | `Kp`        | Potential source gain             | 9.3           |
$\theta_P$        | [deg]    | `ThetaPDeg` | Potential source phase angle      | 0.0           |
$K_I$             | [p.u.]   | `Ki`        | Current source gain               | 0.0           |
$K_C$             | [p.u.]   | `Kc`        | Rectifier loading factor          | 0.113         |
$X_L$             | [p.u.]   | `Xl`        | Potential source reactance        | 0.124         |
$V_B^{\max}$      | [p.u.]   | `VbMax`     | Maximum rectified source voltage  | 11.63         |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_A\} \\
  S^\mathrm{rate} &> 0 \\
  K_\mathrm{PR}, K_\mathrm{IR}, K_\mathrm{PM}, K_\mathrm{IM}, K_G, K_P, K_I, K_C &\ge 0 \\
  K_\mathrm{PR} + K_\mathrm{IR} &> 0 \\
  K_\mathrm{PM} + K_\mathrm{IM} &> 0 \\
  K_P + K_I &> 0 \\
  V_B^{\max} &> 0 \\
  V_R^{\min} &< V_R^{\max} \\
  V_M^{\min} &< V_M^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{rate}} \\
  K_{P,r} &= K_P \cos\left(\dfrac{\pi}{180}\theta_P\right) \\
  K_{P,i} &= K_P \sin\left(\dfrac{\pi}{180}\theta_P\right) \\
  K_{I,r} &= K_I + K_{P,r} X_L \\
  K_{I,i} &= K_{P,i} X_L \\
  s_\mathrm{uel} &= \begin{cases} 1 & \text{signal \texttt{vuel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  s_\mathrm{oel} &= \begin{cases} 1 & \text{signal \texttt{voel} attached} \\ 0 & \text{otherwise} \end{cases}
\end{aligned}
```

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|----------------------------------------------
`bus`  | Bus    | Known | Terminal bus voltage
`ir`   | Input  | Known | Machine terminal current, real component
`ii`   | Input  | Known | Machine terminal current, imaginary component
`ifd`  | Input  | Known | Machine field current
`vref` | Input  | Known | Voltage-control reference
`vs`   | Input  | Known | Stabilizer input signal
`vuel` | Input  | Known | Under-excitation limiter input
`voel` | Input  | Known | Over-excitation limiter input
`efd`  | Output | Known | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description                    | Note
-------|--------|--------------------------------|------------------
$x_M$  | [p.u.] | Inner regulator integral state | State 1 in Fig. 1
$V_C$  | [p.u.] | Filtered terminal voltage      | State 2 in Fig. 1
$V_A$  | [p.u.] | Lagged regulator output        | State 3 in Fig. 1
$x_R$  | [p.u.] | Regulator integral state       | State 4 in Fig. 1

#### Algebraic

Symbol          | Units  | Description              | Note
----------------|--------|--------------------------|------------------------
$V_R$           | [p.u.] | Regulator output         |
$V_M$           | [p.u.] | Inner regulator output   |
$V_B$           | [p.u.] | Rectified source voltage |
$E_\mathrm{fd}$ | [p.u.] | Field voltage            | Published through `efd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                                   | Note
-----------------|--------|-----------------------------------------------|------------------------------
$V_r$            | [p.u.] | Terminal voltage, real component              | Bus input
$V_i$            | [p.u.] | Terminal voltage, imaginary component         | Bus input
$I_r$            | [p.u.] | Machine terminal current, real component      | Signal port `ir`; system base
$I_i$            | [p.u.] | Machine terminal current, imaginary component | Signal port `ii`; system base
$I_\mathrm{fd}$  | [p.u.] | Machine field current                         | Signal port `ifd`
$V_\mathrm{ref}$ | [p.u.] | Voltage-control reference                     | Signal port `vref`
$V_S$            | [p.u.] | Stabilizer input signal                       | Signal port `vs`
$V_\mathrm{uel}$ | [p.u.] | Under-excitation limiter input                | Signal port `vuel`
$V_\mathrm{oel}$ | [p.u.] | Over-excitation limiter input                 | Signal port `voel`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`min`](../../../../CommonMath.md#minimum).

The rectifier loading curve $f(I_N)$ is defined in
[Appendix A](#appendix-a-rectifier-loading).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  e_V &= V_\mathrm{ref} + V_S + s_\mathrm{uel} V_\mathrm{uel} + s_\mathrm{oel} V_\mathrm{oel} - V_C \\
  u_R &= K_\mathrm{PR} e_V + x_R \\
  e_M &= V_A - K_G E_\mathrm{fd} \\
  u_M &= K_\mathrm{PM} e_M + x_M \\
  V_{E,r} &= K_{P,r} V_r - K_{P,i} V_i - k_\mathrm{base}(K_{I,r} I_i + K_{I,i} I_r) \\
  V_{E,i} &= K_{P,r} V_i + K_{P,i} V_r + k_\mathrm{base}(K_{I,r} I_r - K_{I,i} I_i) \\
  V_E &= \sqrt{V_{E,r}^2 + V_{E,i}^2}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_M + \text{antiwindup}(u_M, K_\mathrm{IM} e_M;\, V_M^{\min}, V_M^{\max}) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{V}_A + \dfrac{1}{T_A}(V_R - V_A) \\
  0 &= -\dot{x}_R + \text{antiwindup}(u_R, K_\mathrm{IR} e_V;\, V_R^{\min}, V_R^{\max})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_R + \text{clamp}(u_R;\, V_R^{\min}, V_R^{\max}) \\
  0 &= -V_M + \text{clamp}(u_M;\, V_M^{\min}, V_M^{\max}) \\
  0 &= -V_B + \text{min}\left(V_E f\!\left(\dfrac{K_C I_\mathrm{fd}}{V_E}\right), V_B^{\max}\right) \\
  0 &= -E_\mathrm{fd} + V_M V_B
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol           | Units  | JSON   | Description                                   | Default
-----------------|--------|--------|-----------------------------------------------|--------
$E_\mathrm{fd}$  | [p.u.] | `efd`  | Field-voltage output                          |
$I_r$            | [p.u.] | `ir`   | Machine terminal current, real component      | 0.0
$I_i$            | [p.u.] | `ii`   | Machine terminal current, imaginary component | 0.0
$I_\mathrm{fd}$  | [p.u.] | `ifd`  | Machine field current                         | 0.0
$V_S$            | [p.u.] | `vs`   | Stabilizer input signal                       | 0.0
$V_\mathrm{uel}$ | [p.u.] | `vuel` | Under-excitation limiter input                | 0.0
$V_\mathrm{oel}$ | [p.u.] | `voel` | Over-excitation limiter input                 | 0.0
$V_\mathrm{ref}$ | [p.u.] | `vref` | Voltage-control reference                     | 0.0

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
  V_C &\leftarrow E_C \\
  V_M &\leftarrow \dfrac{E_\mathrm{fd}}{V_B} \\
  u_M &\leftarrow V_M \\
  e_M &\leftarrow \begin{cases} 0 & K_\mathrm{IM} \ne 0 \\ \dfrac{u_M}{K_\mathrm{PM}} & K_\mathrm{IM} = 0 \end{cases} \\
  x_M &\leftarrow u_M - K_\mathrm{PM} e_M \\
  V_A &\leftarrow e_M + K_G E_\mathrm{fd} \\
  V_R &\leftarrow V_A \\
  u_R &\leftarrow V_R \\
  e_V &\leftarrow V_\mathrm{ref} + V_S + s_\mathrm{uel} V_\mathrm{uel} + s_\mathrm{oel} V_\mathrm{oel} - V_C \\
  x_R &\leftarrow u_R - K_\mathrm{PR} e_V
\end{aligned}
```

## Monitors

Monitor | Units  | Description              | Note
--------|--------|--------------------------|----------------
`efd`   | [p.u.] | Field-voltage output     | $E_\mathrm{fd}$
`vr`    | [p.u.] | Regulator output         | $V_R$
`vm`    | [p.u.] | Inner regulator output   | $V_M$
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
