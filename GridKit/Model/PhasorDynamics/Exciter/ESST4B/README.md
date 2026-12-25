# ESST4B

ESST4B is a static excitation system with terminal-voltage sensing, a
proportional/integral voltage regulator, a lag block, a proportional/integral
field regulator with field-voltage feedback, low-value over-excitation limiter
gating, and potential- or compound-source rectifier scaling.

## Notes

- Voltage and current signals are on the machine rating unless otherwise stated.
- PowerWorld senses the compensated voltage $V_{\mathrm{comp}}$. GridKit senses
  the terminal voltage magnitude $V_t$.
- IEEE Std 421.5 gives the rectifier regulation constants as 0.433, 0.577 and
  1.732. GridKit uses $\sqrt{3}/4$, $1/\sqrt{3}$ and $\sqrt{3}$, so
  $F_{\mathrm{ex}}$ is continuous.

## Block Diagram

![](../../../../../docs/Figures/PhasorDynamics/ESST4B_diagram.png)

Figure 1: Exciter ESST4B model. Figure courtesy of [PowerWorld](https://www.powerworld.com/WebHelp/)

## Model Parameters

Symbol            | Units      | JSON     | Description                         | Typical Value | Note
------------------|------------|----------|-------------------------------------|---------------|------------------------------------------------------
$T_R$             | [sec]      | `Tr`     | Time constant for voltage sensing   | 0.0           |
$K_{\mathrm{pr}}$ | [p.u.]     | `Kpr`    | Voltage regulator proportional gain | 1.0           | Source label: `KPR`
$K_{\mathrm{ir}}$ | [p.u./sec] | `Kir`    | Voltage regulator integral gain     | 0.0           | Source label: `KIR`
$V_R^{\max}$      | [p.u.]     | `Vrmax`  | Maximum voltage regulator output    | 1.0           | Source label: `VRMAX`
$V_R^{\min}$      | [p.u.]     | `Vrmin`  | Minimum voltage regulator output    | -1.0          | Source label: `VRMIN`
$T_A$             | [sec]      | `Ta`     | Voltage regulator time constant     | 0.0           |
$K_{\mathrm{pm}}$ | [p.u.]     | `Kpm`    | Field regulator proportional gain   | 1.0           | Source label: `KPM`
$K_{\mathrm{im}}$ | [p.u./sec] | `Kim`    | Field regulator integral gain       | 0.0           | Source label: `KIM`
$V_M^{\max}$      | [p.u.]     | `Vmmax`  | Maximum field regulator output      | 1.0           | Source label: `VMMAX`
$V_M^{\min}$      | [p.u.]     | `Vmmin`  | Minimum field regulator output      | 0.0           | Source label: `VMMIN`
$K_G$             | [p.u.]     | `Kg`     | Field voltage feedback gain         | 0.0           | Source label: `KG`
$K_P$             | [p.u.]     | `Kp`     | Potential source gain magnitude     | 1.0           | Source label: `KP`
$K_I$             | [p.u.]     | `Ki`     | Current source gain                 | 0.0           | Source label: `KI`
$V_B^{\max}$      | [p.u.]     | `Vbmax`  | Maximum rectifier source voltage    | 999.0         | Source label: `VBMAX`
$K_C$             | [p.u.]     | `Kc`     | Rectifier loading factor            | 0.0           | forms $I_N$
$X_L$             | [p.u.]     | `Xl`     | Potential source reactance          | 0.0           | Source label: `XL`
$\theta_P$        | [deg]      | `ThetaP` | Potential source gain angle         | 0.0           | Source label: `thetaP`; forms $K_P^r$ and $K_P^i$
$V_G^{\max}$      | [p.u.]     | `Vgmax`  | Maximum field voltage feedback      | 999.0         | Source label: `VGMAX`; ceiling on $K_G E_{\mathrm{fd}}$

### Parameter Validation

A valid ESST4B parameter set must satisfy the following conditions:

```math
\begin{aligned}
  K_{\mathrm{pr}}, K_{\mathrm{ir}}, K_{\mathrm{pm}}, K_{\mathrm{im}}, K_C, V_G^{\max} &\ge 0 \\
  V_B^{\max} &> 0 \\
  V_R^{\min} &\le V_R^{\max} \\
  V_M^{\min} &\le V_M^{\max}
\end{aligned}
```

### Model Derived Parameters

Let $\epsilon_T = 10^{-3}$ [sec]. A time constant below $\epsilon_T$ is raised
to that floor in place, so every equation below uses the raised value:

```math
\begin{aligned}
  T_x &\leftarrow \text{max}(T_x, \epsilon_T), \quad x \in \{R, A\} \\
  K_P^r &= K_P\cos\theta_P \\
  K_P^i &= K_P\sin\theta_P
\end{aligned}
```

Here $\theta_P$ is converted from degrees before evaluating the trigonometric
functions.

## Model Ports

Name   | Port   | Init    | Description
-------|--------|---------|---------------------------------------
`vt`   | Input  | Known   | Terminal voltage magnitude
`vr`   | Input  | Known   | Real part of the terminal voltage
`vi`   | Input  | Known   | Imaginary part of the terminal voltage
`ir`   | Input  | Known   | Real part of the terminal current
`ii`   | Input  | Known   | Imaginary part of the terminal current
`ifd`  | Input  | Known   | Field current on the exciter base
`vref` | Input  | Unknown | Voltage reference
`vs`   | Input  | Known   | Stabilizer signal
`vuel` | Input  | Known   | Underexcitation limiter signal
`voel` | Input  | Known   | Overexcitation limiter signal
`efd`  | Output | Known   | Field voltage

`Known` values are seeded before initialization and preserved.

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description                      | Note
-------|--------|----------------------------------|------------------------------------------------
$V_C$  | [p.u.] | Sensed terminal voltage          | State 2 in Fig. 1; Source label: `Sensed Vt`
$x_R$  | [p.u.] | Voltage regulator integral state | State 4 in Fig. 1
$V_A$  | [p.u.] | Voltage regulator output         | State 3 in Fig. 1
$x_M$  | [p.u.] | Field regulator integral state   | State 1 in Fig. 1

#### Algebraic

Symbol            | Units  | Description              | Note
------------------|--------|--------------------------|------------------------
$V_B$             | [p.u.] | Rectifier source voltage |
$E_{\mathrm{fd}}$ | [p.u.] | Field voltage            | Published through `efd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol             | Units  | Description                            | Note
-------------------|--------|----------------------------------------|-------------------
$V_t$              | [p.u.] | Terminal voltage magnitude             | Signal port `vt`
$V_r$              | [p.u.] | Real part of the terminal voltage      | Signal port `vr`
$V_i$              | [p.u.] | Imaginary part of the terminal voltage | Signal port `vi`
$I_r$              | [p.u.] | Real part of the terminal current      | Signal port `ir`
$I_i$              | [p.u.] | Imaginary part of the terminal current | Signal port `ii`
$I_{\mathrm{fd}}$  | [p.u.] | Field current on the exciter base      | Signal port `ifd`
$V_{\mathrm{ref}}$ | [p.u.] | Voltage reference                      | Signal port `vref`
$V_S$              | [p.u.] | Stabilizer signal                      | Signal port `vs`
$V_{\mathrm{uel}}$ | [p.u.] | Underexcitation limiter signal         | Signal port `vuel`
$V_{\mathrm{oel}}$ | [p.u.] | Overexcitation limiter signal          | Signal port `voel`

## Model Equations

Smooth functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`min`](../../../../CommonMath.md#minimum).

Define the errors and the regulator outputs before their limits:

```math
\begin{aligned}
  e_V &= V_{\mathrm{ref}} + V_S + V_{\mathrm{uel}} - V_C \\
  V_R &= K_{\mathrm{pr}}e_V + x_R \\
  e_M &= V_A - \text{min}(K_G E_{\mathrm{fd}}, V_G^{\max}) \\
  V_M &= K_{\mathrm{pm}}e_M + x_M
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(V_t - V_C) \\
  0 &= -\dot{x}_R + \text{antiwindup}(V_R, K_{\mathrm{ir}}e_V; V_R^{\min}, V_R^{\max}) \\
  0 &= -\dot{V}_A + \dfrac{1}{T_A}(\text{clamp}(V_R; V_R^{\min}, V_R^{\max}) - V_A) \\
  0 &= -\dot{x}_M + \text{antiwindup}(V_M, K_{\mathrm{im}}e_M; V_M^{\min}, V_M^{\max})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_B + \text{min}(V_{\mathrm{src}}, V_B^{\max}) \\
  0 &= -E_{\mathrm{fd}} + V_B\,\text{min}(\text{clamp}(V_M; V_M^{\min}, V_M^{\max}), V_{\mathrm{oel}})
\end{aligned}
```

[Appendix A](#appendix-a-source-voltage) defines $V_{\mathrm{src}}$.

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  V_t &\leftarrow \text{terminal voltage magnitude} \\
  V_r, V_i &\leftarrow \text{terminal voltage} \\
  I_r, I_i &\leftarrow \text{terminal current} \\
  I_{\mathrm{fd}} &\leftarrow \text{machine field current} \\
  E_{\mathrm{fd}} &\leftarrow \text{machine field voltage} \\
  V_S &\leftarrow \text{stabilizer signal} \\
  V_{\mathrm{uel}} &\leftarrow \text{underexcitation limiter signal} \\
  V_{\mathrm{oel}} &\leftarrow \text{overexcitation limiter signal}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero. The low-value gate and the limits
use the inverse smooth [ramp](../../../../CommonMath.md#ramp) $\rho^{-1}$ and
[clamp](../../../../CommonMath.md#clamp) $\text{clamp}^{-1}$:

```math
\begin{aligned}
  V_C &\leftarrow V_t \\
  V_B &\leftarrow \text{min}(V_{\mathrm{src}}, V_B^{\max}) \\
  V_A &\leftarrow \text{min}(K_G E_{\mathrm{fd}}, V_G^{\max}) \\
  x_M &\leftarrow \text{clamp}^{-1}(V_{\mathrm{oel}} - \rho^{-1}(V_{\mathrm{oel}} - \dfrac{E_{\mathrm{fd}}}{V_B}); V_M^{\min}, V_M^{\max}) \\
  x_R &\leftarrow \text{clamp}^{-1}(V_A; V_R^{\min}, V_R^{\max})
\end{aligned}
```

This steady state requires $V_B > 0$, $E_{\mathrm{fd}} < V_B V_{\mathrm{oel}}$,
and each argument of $\text{clamp}^{-1}$ strictly inside its limits.

### Output Initialization

```math
V_{\mathrm{ref}} \leftarrow V_C - V_S - V_{\mathrm{uel}}
```

## Monitors

Monitor | Units  | Description                      | Note
--------|--------|----------------------------------|------------------
`efd`   | [p.u.] | Field voltage                    | $E_{\mathrm{fd}}$
`vc`    | [p.u.] | Sensed terminal voltage          | $V_C$
`xr`    | [p.u.] | Voltage regulator integral state | $x_R$
`va`    | [p.u.] | Voltage regulator output         | $V_A$
`xm`    | [p.u.] | Field regulator integral state   | $x_M$
`vb`    | [p.u.] | Rectifier source voltage         | $V_B$

## Appendix A: Source Voltage

The potential and current source gives

```math
\begin{aligned}
  V_E^r &= K_P^r V_r - K_P^i V_i - X_L K_P^i I_r - (K_I + X_L K_P^r)I_i \\
  V_E^i &= K_P^i V_r + K_P^r V_i + (K_I + X_L K_P^r)I_r - X_L K_P^i I_i \\
  V_E &= \sqrt{(V_E^r)^2 + (V_E^i)^2}
\end{aligned}
```

The rectifier regulation of Fig. 1 is

```math
\begin{aligned}
  I_N &= \dfrac{K_C I_{\mathrm{fd}}}{V_E} \\
  F_{\mathrm{ex}} &=
    \begin{cases}
      1 - \dfrac{1}{\sqrt{3}}I_N & I_N \le \dfrac{\sqrt{3}}{4} \\
      \sqrt{\dfrac{3}{4} - I_N^2} & \dfrac{\sqrt{3}}{4} < I_N < \dfrac{3}{4} \\
      \sqrt{3}(1 - I_N) & \dfrac{3}{4} \le I_N \le 1 \\
      0 & I_N > 1
    \end{cases} \\
  V_{\mathrm{src}} &= V_E F_{\mathrm{ex}}
\end{aligned}
```

The model evaluates this rule without dividing by $V_E$:

```math
V_{\mathrm{src}} = V_E - \dfrac{1}{\sqrt{3}}\text{min}(K_C I_{\mathrm{fd}}, \dfrac{\sqrt{3}}{4}V_E) + \sqrt{\dfrac{3}{4}V_E^2 - \text{clamp}(K_C I_{\mathrm{fd}}; \dfrac{\sqrt{3}}{4}V_E, \dfrac{3}{4}V_E)^2} - \dfrac{3}{4}V_E - \sqrt{3}(\text{clamp}(K_C I_{\mathrm{fd}}; \dfrac{3}{4}V_E, V_E) - \dfrac{3}{4}V_E)
```
