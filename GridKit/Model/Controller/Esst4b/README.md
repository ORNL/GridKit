# ESST4B

ESST4B is an IEEE ST4B static excitation-system model with voltage sensing, a
proportional-integral voltage regulator, a lag block, a proportional-integral
field regulator with field-voltage feedback, a low-value gate for the
over-excitation limiter, and a potential or compound source with rectifier
regulation.

## Notes

- The machine current is on the machine base $S^{\mathrm{base}}$.
- PowerWorld senses the compensated voltage $V_{\mathrm{comp}}$. GridKit senses
  the terminal voltage $V_t$.
- IEEE Std 421.5 gives the rectifier regulation constants as 0.433, 0.577 and
  1.732. GridKit uses $\sqrt{3}/4$, $1/\sqrt{3}$ and $\sqrt{3}$, so
  $F_{\mathrm{ex}}$ is continuous.

## Block Diagram

![](../../../../docs/Figures/PhasorDynamics/ESST4B_diagram.png)

Figure 1: Exciter ESST4B model. Figure courtesy of [PowerWorld](https://www.powerworld.com/WebHelp/)

## Model Parameters

Symbol              | Units    | JSON     | Description                         | Typical Value | Note
--------------------|----------|----------|-------------------------------------|---------------|---------------------------------
$S^{\mathrm{base}}$ | [MVA]    | `mva`    | Machine power base                  | 100.0         |
$T_R$               | [s]      | `Tr`     | Time constant for voltage sensing   | 0.0           |
$K_{\mathrm{pr}}$   | [p.u.]   | `Kpr`    | Voltage regulator proportional gain | 1.0           |
$K_{\mathrm{ir}}$   | [p.u./s] | `Kir`    | Voltage regulator integral gain     | 0.0           |
$V_R^{\max}$        | [p.u.]   | `Vrmax`  | Maximum voltage regulator output    | 1.0           |
$V_R^{\min}$        | [p.u.]   | `Vrmin`  | Minimum voltage regulator output    | -1.0          |
$T_A$               | [s]      | `Ta`     | Voltage regulator time constant     | 0.0           |
$K_{\mathrm{pm}}$   | [p.u.]   | `Kpm`    | Field regulator proportional gain   | 1.0           |
$K_{\mathrm{im}}$   | [p.u./s] | `Kim`    | Field regulator integral gain       | 0.0           |
$V_M^{\max}$        | [p.u.]   | `Vmmax`  | Maximum field regulator output      | 1.0           |
$V_M^{\min}$        | [p.u.]   | `Vmmin`  | Minimum field regulator output      | 0.0           |
$K_G$               | [p.u.]   | `Kg`     | Field voltage feedback gain         | 0.0           |
$K_P$               | [p.u.]   | `Kp`     | Potential source gain magnitude     | 1.0           |
$K_I$               | [p.u.]   | `Ki`     | Current source gain                 | 0.0           |
$V_B^{\max}$        | [p.u.]   | `Vbmax`  | Maximum rectifier source voltage    | 999.0         |
$K_C$               | [p.u.]   | `Kc`     | Rectifier loading factor            | 0.0           | forms $I_N$
$X_L$               | [p.u.]   | `Xl`     | Potential source reactance          | 0.0           |
$\theta_P$          | [deg]    | `ThetaP` | Potential source gain angle         | 0.0           | forms $K_P^r$ and $K_P^i$
$V_G^{\max}$        | [p.u.]   | `Vgmax`  | Maximum field voltage feedback      | 999.0         | Ceiling of $K_G E_{\mathrm{fd}}$

Every parameter is optional.

### Parameter Validation

A valid ESST4B parameter set must satisfy the following conditions:

```math
\begin{aligned}
  S^{\mathrm{base}} &> 0 \\
  T_R, T_A &\ge 0 \\
  K_{\mathrm{pr}}, K_{\mathrm{ir}}, K_{\mathrm{pm}}, K_{\mathrm{im}}, K_G, K_C, V_G^{\max} &\ge 0 \\
  K_{\mathrm{pm}} + K_{\mathrm{im}} &> 0 \\
  V_B^{\max} &> 0 \\
  V_R^{\min} &\le V_R^{\max} \\
  V_M^{\min} &\le V_M^{\max}
\end{aligned}
```

### Model Derived Parameters

Let $\epsilon_T = 10^{-3}\ \mathrm{s}$. A time constant below $\epsilon_T$ is
raised to that floor in place, so every equation below uses the raised value:

```math
\begin{aligned}
  T_x &\leftarrow \text{max}(T_x, \epsilon_T), \quad x \in \{R, A\} \\
  K_P^r &= K_P\cos\theta_P \\
  K_P^i &= K_P\sin\theta_P \\
  k_{\mathrm{base}} &= \dfrac{S^{\mathrm{sys}}}{10^6 S^{\mathrm{base}}}
\end{aligned}
```

Multiplying by $k_{\mathrm{base}}$ converts a power from the system base to the
machine base. $S^{\mathrm{sys}}$ is the system power base in VA.

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|---------------------------------------------
`ec`   | Input  | Known | Terminal-voltage magnitude
`p`    | Input  | Known | Active power of the machine on system base
`q`    | Input  | Known | Reactive power of the machine on system base
`ifd`  | Input  | Known | Field current on the exciter base
`vref` | Input  | Known | Voltage-control reference
`vs`   | Input  | Known | Stabilizer signal
`vuel` | Input  | Known | Under-excitation limiter signal
`voel` | Input  | Known | Over-excitation limiter signal
`efd`  | Output | Known | Field voltage

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description                      | Note
-------|--------|----------------------------------|------------------
$V_C$  | [p.u.] | Sensed terminal voltage          | State 2 in Fig. 1
$x_R$  | [p.u.] | Voltage regulator integral state | State 4 in Fig. 1
$V_A$  | [p.u.] | Voltage regulator output         | State 3 in Fig. 1
$x_M$  | [p.u.] | Field regulator integral state   | State 1 in Fig. 1

#### Algebraic

Symbol            | Units  | Description                          | Note
------------------|--------|--------------------------------------|------------------------
$V_E$             | [p.u.] | Potential and current source voltage |
$V_B$             | [p.u.] | Rectifier source voltage             |
$E_{\mathrm{fd}}$ | [p.u.] | Field voltage                        | Published through `efd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol             | Units  | Description                                  | Note
-------------------|--------|----------------------------------------------|-------------------
$V_t$              | [p.u.] | Terminal-voltage magnitude                   | Signal port `ec`
$P$                | [p.u.] | Active power of the machine on system base   | Signal port `p`
$Q$                | [p.u.] | Reactive power of the machine on system base | Signal port `q`
$I_{\mathrm{fd}}$  | [p.u.] | Field current on the exciter base            | Signal port `ifd`
$V_{\mathrm{ref}}$ | [p.u.] | Voltage-control reference                    | Signal port `vref`
$V_S$              | [p.u.] | Stabilizer signal                            | Signal port `vs`
$V_{\mathrm{uel}}$ | [p.u.] | Under-excitation limiter signal              | Signal port `vuel`
$V_{\mathrm{oel}}$ | [p.u.] | Over-excitation limiter signal               | Signal port `voel`

## Model Equations

Smooth functions: [`antiwindup`](../../../CommonMath.md#antiwindup), [`clamp`](../../../CommonMath.md#clamp), [`max`](../../../CommonMath.md#maximum), [`min`](../../../CommonMath.md#minimum).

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
  0 &= -V_E + \sqrt{(V_E^r)^2 + (V_E^i)^2} \\
  0 &= -V_B + \text{min}(V_{\mathrm{src}}, V_B^{\max}) \\
  0 &= -E_{\mathrm{fd}} + V_B\,\text{min}(\text{clamp}(V_M; V_M^{\min}, V_M^{\max}), V_{\mathrm{oel}})
\end{aligned}
```

[Appendix A](#appendix-a-source-voltage) defines $V_E^r$ and $V_E^i$, and
[Appendix B](#appendix-b-rectifier-regulation) defines $V_{\mathrm{src}}$.

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  V_t &\leftarrow \text{terminal-voltage magnitude} \\
  P, Q &\leftarrow \text{power of the machine on system base} \\
  I_{\mathrm{fd}} &\leftarrow \text{field current on the exciter base} \\
  V_{\mathrm{ref}} &\leftarrow \text{voltage-control reference} \\
  V_S &\leftarrow \text{stabilizer signal} \\
  V_{\mathrm{uel}} &\leftarrow \text{under-excitation limiter signal} \\
  V_{\mathrm{oel}} &\leftarrow \text{over-excitation limiter signal} \\
  E_{\mathrm{fd}} &\leftarrow \text{field voltage}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero. `inverseClamp` inverts the smooth
[`clamp`](../../../CommonMath.md#clamp). With a lower limit of $-\infty$ it
inverts the smooth [`min`](../../../CommonMath.md#minimum).

```math
\begin{aligned}
  V_C &\leftarrow V_t \\
  V_E &\leftarrow \sqrt{(V_E^r)^2 + (V_E^i)^2} \\
  V_B &\leftarrow \text{min}(V_{\mathrm{src}}, V_B^{\max}) \\
  V_M &\leftarrow \text{inverseClamp}(\text{inverseClamp}(\dfrac{1}{V_B}E_{\mathrm{fd}}; -\infty, V_{\mathrm{oel}}); V_M^{\min}, V_M^{\max}) \\
  (x_M, V_A) &\leftarrow
    \begin{cases}
      (V_M, \text{min}(K_G E_{\mathrm{fd}}, V_G^{\max})) & K_{\mathrm{im}} > 0 \\
      (0, \text{min}(K_G E_{\mathrm{fd}}, V_G^{\max}) + \dfrac{1}{K_{\mathrm{pm}}}V_M) & K_{\mathrm{im}} = 0
    \end{cases} \\
  x_R &\leftarrow \text{inverseClamp}(V_A; V_R^{\min}, V_R^{\max}) - K_{\mathrm{pr}}(V_{\mathrm{ref}} + V_S + V_{\mathrm{uel}} - V_t)
\end{aligned}
```

Initialization rejects values that do not satisfy

```math
\begin{aligned}
  0 &< V_B \\
  0 &= K_{\mathrm{ir}}(V_{\mathrm{ref}} + V_S + V_{\mathrm{uel}} - V_t) \\
  V_R^{\min} &\le V_A \le V_R^{\max} \\
  V_M^{\min} &\le \dfrac{1}{V_B}E_{\mathrm{fd}} \le \text{min}(V_M^{\max}, V_{\mathrm{oel}})
\end{aligned}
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

The source voltage is $K_P\angle\theta_P(V_t + \mathrm{j}X_L I_t) + \mathrm{j}K_I I_t$.
With the terminal voltage on the real axis, the machine current $I_t$ is
$k_{\mathrm{base}}(P - \mathrm{j}Q)/V_t$, so

```math
\begin{aligned}
  V_E^r &= K_P^r V_t + \dfrac{k_{\mathrm{base}}}{\text{max}(V_t, \epsilon_V)}\left[(K_I + X_L K_P^r)Q - X_L K_P^i P\right] \\
  V_E^i &= K_P^i V_t + \dfrac{k_{\mathrm{base}}}{\text{max}(V_t, \epsilon_V)}\left[(K_I + X_L K_P^r)P + X_L K_P^i Q\right]
\end{aligned}
```

The floor $\epsilon_V = 0.01$ avoids a division by zero in a fault.

## Appendix B: Rectifier Regulation

The rectifier regulation of Fig. 1 is

```math
\begin{aligned}
  I_N &= \dfrac{1}{V_E}K_C I_{\mathrm{fd}} \\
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

The model evaluates this rule without dividing by $V_E$. With

```math
\begin{aligned}
  V_1 &= \text{min}(K_C I_{\mathrm{fd}}, \dfrac{\sqrt{3}}{4}V_E) \\
  V_2 &= \text{max}(\dfrac{\sqrt{3}}{4}V_E, \text{min}(K_C I_{\mathrm{fd}}, \dfrac{3}{4}V_E)) \\
  V_3 &= \text{max}(\dfrac{3}{4}V_E, \text{min}(K_C I_{\mathrm{fd}}, V_E))
\end{aligned}
```

the source voltage after the rectifier is

```math
V_{\mathrm{src}} = V_E - \dfrac{1}{\sqrt{3}}V_1 + \sqrt{\dfrac{3}{4}V_E^2 - V_2^2} - \dfrac{3}{4}V_E - \sqrt{3}\left(V_3 - \dfrac{3}{4}V_E\right)
```
