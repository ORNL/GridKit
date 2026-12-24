# ESST4B

ESST4B is the IEEE ST4B static excitation-system model with an outer
proportional-integral voltage regulator, a lag block, an inner
proportional-integral regulator with field-voltage feedback, a low-value gate
for the over-excitation limiter, and a potential- or compound-source rectifier.

## Notes

- The rectifier loading curve $F_\mathrm{ex} = f(I_N)$ is given in the
  appendix.

## Block Diagram

![ESST4B exciter block diagram](../../../../../docs/Figures/PhasorDynamics/ESST4B/diagram.png)

Figure 1: ESST4B exciter model. Figure courtesy of the
[PowerWorld ESST4B model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20ESST4B.htm).

## Model Parameters

Symbol            | Units    | JSON        | Description                       | Typical Value | Note
------------------|----------|-------------|-----------------------------------|---------------|---------------
$S^\mathrm{rate}$ | [MVA]    | `mva`       | Machine power base                | 100.0         | Machine rating
$T_R$             | [s]      | `Tr`        | Voltage transducer time constant  | 0.0           |
$K_\mathrm{pr}$   | [p.u.]   | `Kpr`       | Outer regulator proportional gain | 10.75         |
$K_\mathrm{ir}$   | [p.u./s] | `Kir`       | Outer regulator integral gain     | 10.75         |
$V_R^{\max}$      | [p.u.]   | `Vrmax`     | Maximum outer regulator output    | 1.0           |
$V_R^{\min}$      | [p.u.]   | `Vrmin`     | Minimum outer regulator output    | -0.87         |
$T_A$             | [s]      | `Ta`        | Regulator lag time constant       | 0.02          |
$K_\mathrm{pm}$   | [p.u.]   | `Kpm`       | Inner regulator proportional gain | 1.0           |
$K_\mathrm{im}$   | [p.u./s] | `Kim`       | Inner regulator integral gain     | 0.0           |
$V_M^{\max}$      | [p.u.]   | `VmMax`     | Maximum inner regulator output    | 99.0          |
$V_M^{\min}$      | [p.u.]   | `VmMin`     | Minimum inner regulator output    | -99.0         |
$K_G$             | [p.u.]   | `Kg`        | Field-voltage feedback gain       | 0.0           |
$K_P$             | [p.u.]   | `Kp`        | Potential source gain             | 9.3           |
$K_I$             | [p.u.]   | `Ki`        | Current source gain               | 0.0           |
$V_B^{\max}$      | [p.u.]   | `VbMax`     | Maximum rectified source voltage  | 11.63         |
$K_C$             | [p.u.]   | `Kc`        | Rectifier loading factor          | 0.113         |
$X_L$             | [p.u.]   | `Xl`        | Potential source reactance        | 0.124         |
$\theta_P$        | [deg]    | `ThetaPDeg` | Potential source phase angle      | 0.0           |
$V_G^{\max}$      | [p.u.]   | `VgMax`     | Maximum field-voltage feedback    | 999.0         |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_A\} \\
  S^\mathrm{rate} &> 0 \\
  K_\mathrm{ir}, K_\mathrm{im}, K_G, K_P, K_I, K_C &\ge 0 \\
  \lvert K_\mathrm{pr}\rvert + K_\mathrm{ir} &> 0 \\
  \lvert K_\mathrm{pm}\rvert + K_\mathrm{im} &> 0 \\
  V_R^{\min} &< V_R^{\max} \\
  V_M^{\min} &< V_M^{\max} \\
  V_G^{\max} &\ge 0 \\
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
`vref` | Input  | Known | Voltage-control reference
`vuel` | Input  | Known | Under-excitation limiter input
`vs`   | Input  | Known | Stabilizer input signal
`voel` | Input  | Known | Over-excitation limiter input
`ir`   | Input  | Known | Machine terminal current, real component
`ii`   | Input  | Known | Machine terminal current, imaginary component
`ifd`  | Input  | Known | Machine field current
`efd`  | Output | Known | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description                    | Note
-------|--------|--------------------------------|------------------
$x_M$  | [p.u.] | Inner regulator integral state | State 1 in Fig. 1
$V_C$  | [p.u.] | Filtered terminal voltage      | State 2 in Fig. 1
$V_A$  | [p.u.] | Lagged outer regulator output  | State 3 in Fig. 1
$x_R$  | [p.u.] | Outer regulator integral state | State 4 in Fig. 1

#### Algebraic

Symbol          | Units  | Description                          | Note
----------------|--------|--------------------------------------|------------------------
$V_R$           | [p.u.] | Limited outer regulator output       |
$V_G$           | [p.u.] | Limited field-voltage feedback       |
$V_M$           | [p.u.] | Limited inner regulator output       |
$V_\mathrm{lv}$ | [p.u.] | Low-value gate output                |
$V_E$           | [p.u.] | Source voltage magnitude             |
$I_N$           | [p.u.] | Normalized rectifier loading current |
$F_\mathrm{ex}$ | [-]    | Rectifier loading factor             |
$V_B$           | [p.u.] | Rectified source voltage             |
$E_\mathrm{fd}$ | [p.u.] | Field voltage                        | Published through `efd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                                   | Note
-----------------|--------|-----------------------------------------------|------------------------------
$V_r$            | [p.u.] | Terminal voltage, real component              | Bus input
$V_i$            | [p.u.] | Terminal voltage, imaginary component         | Bus input
$V_\mathrm{ref}$ | [p.u.] | Voltage-control reference                     | Signal port `vref`
$V_\mathrm{uel}$ | [p.u.] | Under-excitation limiter input                | Signal port `vuel`
$V_S$            | [p.u.] | Stabilizer input signal                       | Signal port `vs`
$V_\mathrm{oel}$ | [p.u.] | Over-excitation limiter input                 | Signal port `voel`
$I_r$            | [p.u.] | Machine terminal current, real component      | Signal port `ir`; system base
$I_i$            | [p.u.] | Machine terminal current, imaginary component | Signal port `ii`; system base
$I_\mathrm{fd}$  | [p.u.] | Machine field current                         | Signal port `ifd`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`min`](../../../../CommonMath.md#minimum).

The rectifier loading curve $f(I_N)$ is defined in
[Appendix A](#appendix-a-rectifier-loading).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  e_V &= V_\mathrm{ref} + s_\mathrm{uel} V_\mathrm{uel} + V_S - V_C \\
  u_R &= K_\mathrm{pr} e_V + x_R \\
  e_M &= V_A - V_G \\
  u_M &= K_\mathrm{pm} e_M + x_M \\
  V_{E,r} &= K_{P,r} V_r - K_{P,i} V_i - k_\mathrm{base}(K_{I,r} I_i + K_{I,i} I_r) \\
  V_{E,i} &= K_{P,r} V_i + K_{P,i} V_r + k_\mathrm{base}(K_{I,r} I_r - K_{I,i} I_i)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_M + \text{antiwindup}(u_M, K_\mathrm{im} e_M;\, V_M^{\min}, V_M^{\max}) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{V}_A + \dfrac{1}{T_A}(V_R - V_A) \\
  0 &= -\dot{x}_R + \text{antiwindup}(u_R, K_\mathrm{ir} e_V;\, V_R^{\min}, V_R^{\max})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_R + \text{clamp}(u_R;\, V_R^{\min}, V_R^{\max}) \\
  0 &= -V_G + \text{min}(K_G E_\mathrm{fd}, V_G^{\max}) \\
  0 &= -V_M + \text{clamp}(u_M;\, V_M^{\min}, V_M^{\max}) \\
  0 &= -V_\mathrm{lv} + V_M + s_\mathrm{oel}\left[\text{min}(V_M, V_\mathrm{oel}) - V_M\right] \\
  0 &= -V_E + \sqrt{V_{E,r}^2 + V_{E,i}^2} \\
  0 &= -I_N + \dfrac{K_C I_\mathrm{fd}}{V_E} \\
  0 &= -F_\mathrm{ex} + f(I_N) \\
  0 &= -V_B + \text{min}(V_E F_\mathrm{ex}, V_B^{\max}) \\
  0 &= -E_\mathrm{fd} + V_\mathrm{lv} V_B
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol           | Units  | JSON   | Description                                   | Default
-----------------|--------|--------|-----------------------------------------------|--------
$E_\mathrm{fd}$  | [p.u.] | `efd`  | Field-voltage output                          |
$V_\mathrm{uel}$ | [p.u.] | `vuel` | Under-excitation limiter input                | 0.0
$V_S$            | [p.u.] | `vs`   | Stabilizer input signal                       | 0.0
$V_\mathrm{oel}$ | [p.u.] | `voel` | Over-excitation limiter input                 | 0.0
$I_r$            | [p.u.] | `ir`   | Machine terminal current, real component      | 0.0
$I_i$            | [p.u.] | `ii`   | Machine terminal current, imaginary component | 0.0
$I_\mathrm{fd}$  | [p.u.] | `ifd`  | Machine field current                         | 0.0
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
  I_N &\leftarrow \dfrac{K_C I_\mathrm{fd}}{V_E} \\
  F_\mathrm{ex} &\leftarrow f(I_N) \\
  V_B &\leftarrow \text{min}(V_E F_\mathrm{ex}, V_B^{\max}) \\
  V_G &\leftarrow \text{min}(K_G E_\mathrm{fd}, V_G^{\max}) \\
  V_C &\leftarrow E_C \\
  V_\mathrm{lv} &\leftarrow \dfrac{E_\mathrm{fd}}{V_B} \\
  V_M &\leftarrow V_\mathrm{lv} \\
  u_M &\leftarrow V_M \\
  e_M &\leftarrow \begin{cases} 0 & K_\mathrm{im} > 0 \\ \dfrac{u_M}{K_\mathrm{pm}} & K_\mathrm{im} = 0 \end{cases} \\
  x_M &\leftarrow u_M - K_\mathrm{pm} e_M \\
  V_A &\leftarrow e_M + V_G \\
  V_R &\leftarrow V_A \\
  e_V &\leftarrow V_\mathrm{ref} + s_\mathrm{uel} V_\mathrm{uel} + V_S - V_C \\
  u_R &\leftarrow V_R \\
  x_R &\leftarrow u_R - K_\mathrm{pr} e_V
\end{aligned}
```

## Monitors

Monitor | Units  | Description                          | Note
--------|--------|--------------------------------------|----------------
`efd`   | [p.u.] | Field-voltage output                 | $E_\mathrm{fd}$
`vm`    | [p.u.] | Inner regulator output               | $V_M$
`vc`    | [p.u.] | Filtered terminal voltage            | $V_C$
`va`    | [p.u.] | Lagged outer regulator output        | $V_A$
`vr`    | [p.u.] | Outer regulator output               | $V_R$
`vg`    | [p.u.] | Field-voltage feedback               | $V_G$
`vlv`   | [p.u.] | Low-value gate output                | $V_\mathrm{lv}$
`ve`    | [p.u.] | Source voltage magnitude             | $V_E$
`vb`    | [p.u.] | Rectified source voltage             | $V_B$
`in`    | [p.u.] | Normalized rectifier loading current | $I_N$
`fex`   | [-]    | Rectifier loading factor             | $F_\mathrm{ex}$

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
