# BPAFL

BPAFL is the BPA type FL excitation-system model, the WSCC type L (ST3) model
of a static exciter with load compensation, a potential- or compound-source
rectifier, and an inner regulator that feeds back the field voltage.

## Notes

- $V_\mathrm{comp}$ is $V_C$ in Fig. 1, and $V_C$ is its filtered value.
- Fig. 1 draws $V_\mathrm{ref}$ at both summing points. The model adds it once.
- Fig. 1 gives no unit for $\theta_P$. The model takes degrees.
- PowerWorld lists no parameter names for this model. The names follow the
  labels of Fig. 1.

## Block Diagram

![BPAFL exciter block diagram](../../../../../docs/Figures/PhasorDynamics/BPAFL/diagram.png)

Figure 1: BPAFL exciter model. Figure courtesy of the
[PowerWorld BPAFL model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20BPA%20FL.htm).

## Model Parameters

Symbol                 | Units  | JSON        | Description                        | Typical Value | Note
-----------------------|--------|-------------|------------------------------------|---------------|---------------
$S^\mathrm{rate}$      | [MVA]  | `mva`       | Machine power base                 | 100.0         | Machine rating
$R_C$                  | [p.u.] | `Rc`        | Load compensation resistance       | 0.0           |
$X_C$                  | [p.u.] | `Xc`        | Load compensation reactance        | 0.0           |
$T_R$                  | [s]    | `Tr`        | Voltage transducer time constant   | 0.0           |
$V_I^{\max}$           | [p.u.] | `ViMax`     | Maximum voltage error              | 0.2           |
$V_I^{\min}$           | [p.u.] | `ViMin`     | Minimum voltage error              | -0.2          |
$K_J$                  | [p.u.] | `Kj`        | Voltage-regulator gain             | 200.0         |
$T_B$                  | [s]    | `Tb`        | Lead-lag denominator time constant | 10.0          |
$T_C$                  | [s]    | `Tc`        | Lead-lag numerator time constant   | 1.0           |
$K_A$                  | [p.u.] | `Ka`        | Inner regulator gain               | 7.93          |
$T_A$                  | [s]    | `Ta`        | Inner regulator time constant      | 0.4           |
$V_R^{\max}$           | [p.u.] | `Vrmax`     | Maximum inner regulator output     | 1.0           |
$V_R^{\min}$           | [p.u.] | `Vrmin`     | Minimum inner regulator output     | 0.0           |
$K_G$                  | [p.u.] | `Kg`        | Field-voltage feedback gain        | 1.0           |
$V_G^{\max}$           | [p.u.] | `VgMax`     | Maximum field-voltage feedback     | 5.8           |
$E_\mathrm{fd}^{\max}$ | [p.u.] | `Efdmax`    | Maximum field voltage              | 6.9           |
$K_P$                  | [p.u.] | `Kp`        | Potential source gain              | 6.15          |
$\theta_P$             | [deg]  | `ThetaPDeg` | Potential source phase angle       | 0.0           |
$K_I$                  | [p.u.] | `Ki`        | Current source gain                | 0.0           |
$X_L$                  | [p.u.] | `Xl`        | Potential source reactance         | 0.081         |
$K_C$                  | [p.u.] | `Kc`        | Rectifier loading factor           | 0.2           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_B, T_A\} \\
  S^\mathrm{rate} &> 0 \\
  T_C, K_G, K_P, K_I, K_C &\ge 0 \\
  K_J &> 0 \\
  K_A &> 0 \\
  K_P + K_I &> 0 \\
  E_\mathrm{fd}^{\max} &> 0 \\
  V_I^{\min} &< V_I^{\max} \\
  V_R^{\min} &< V_R^{\max}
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
  K_{I,i} &= K_{P,i} X_L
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
`efd`  | Output | Known | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description                  | Note
----------------|--------|------------------------------|------------------
$V_R$           | [p.u.] | Inner regulator output       | State 1 in Fig. 1
$V_C$           | [p.u.] | Filtered compensated voltage | State 2 in Fig. 1
$x_\mathrm{LL}$ | [p.u.] | Lead-lag state               | State 3 in Fig. 1

#### Algebraic

Symbol          | Units  | Description              | Note
----------------|--------|--------------------------|------------------------
$V_I$           | [p.u.] | Limited voltage error    |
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

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag), [`min`](../../../../CommonMath.md#minimum).

The rectifier loading curve $f(I_N)$ is defined in
[Appendix A](#appendix-a-rectifier-loading).

```math
\begin{aligned}
  V_{\mathrm{comp},r} &= V_r + k_\mathrm{base}(R_C I_r - X_C I_i) \\
  V_{\mathrm{comp},i} &= V_i + k_\mathrm{base}(R_C I_i + X_C I_r) \\
  V_\mathrm{comp} &= \sqrt{V_{\mathrm{comp},r}^2 + V_{\mathrm{comp},i}^2} \\
  V_A &= K_J\,\text{leadlag}(V_I, x_\mathrm{LL}; T_C, T_B) \\
  V_G &= \text{min}(K_G E_\mathrm{fd}, V_G^{\max}) \\
  V_{E,r} &= K_{P,r} V_r - K_{P,i} V_i - k_\mathrm{base}(K_{I,r} I_i + K_{I,i} I_r) \\
  V_{E,i} &= K_{P,r} V_i + K_{P,i} V_r + k_\mathrm{base}(K_{I,r} I_r - K_{I,i} I_i) \\
  V_E &= \sqrt{V_{E,r}^2 + V_{E,i}^2}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_R + \text{antiwindup}\left(V_R, \dfrac{1}{T_A}\left[K_A(V_A - V_G) - V_R\right];\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(V_\mathrm{comp} - V_C) \\
  0 &= -\dot{x}_\mathrm{LL} + \dfrac{1}{T_B}(V_I - x_\mathrm{LL})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_I + \text{clamp}(V_\mathrm{ref} + V_S - V_C;\, V_I^{\min}, V_I^{\max}) \\
  0 &= -V_B + V_E f\!\left(\dfrac{K_C I_\mathrm{fd}}{V_E}\right) \\
  0 &= -E_\mathrm{fd} + \text{min}(V_R V_B, E_\mathrm{fd}^{\max})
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
  V_B &\leftarrow V_E f\!\left(\dfrac{K_C I_\mathrm{fd}}{V_E}\right) \\
  V_{\mathrm{comp},i} &\leftarrow V_i + k_\mathrm{base}(R_C I_i + X_C I_r) \\
  V_{\mathrm{comp},r} &\leftarrow V_r + k_\mathrm{base}(R_C I_r - X_C I_i) \\
  V_\mathrm{comp} &\leftarrow \sqrt{V_{\mathrm{comp},r}^2 + V_{\mathrm{comp},i}^2} \\
  V_C &\leftarrow V_\mathrm{comp} \\
  V_I &\leftarrow \text{clamp}(V_\mathrm{ref} + V_S - V_C;\, V_I^{\min}, V_I^{\max}) \\
  x_\mathrm{LL} &\leftarrow V_I \\
  V_A &\leftarrow K_J\,x_\mathrm{LL} \\
  V_G &\leftarrow \text{min}(K_G E_\mathrm{fd}, V_G^{\max}) \\
  V_R &\leftarrow \min\left(\max\left(K_A(V_A - V_G), V_R^{\min}\right), V_R^{\max}\right)
\end{aligned}
```

A limited state starts within its limits.

## Monitors

Monitor | Units  | Description              | Note
--------|--------|--------------------------|----------------
`efd`   | [p.u.] | Field-voltage output     | $E_\mathrm{fd}$
`vr`    | [p.u.] | Inner regulator output   | $V_R$
`vb`    | [p.u.] | Rectified source voltage | $V_B$
`vi`    | [p.u.] | Limited voltage error    | $V_I$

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
