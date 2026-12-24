# BPAFD

BPAFD is the BPA type FD excitation-system model, the WSCC type D (ST2) model
of a static exciter with load compensation. A rectified compound source of
terminal voltage and current is added to the voltage-regulator output.

## Notes

- $V_\mathrm{comp}$ is $V_C$ in Fig. 1, and $V_C$ is its filtered value.
- PowerWorld lists no parameter names for this model. The names follow the
  labels of Fig. 1.

## Block Diagram

![BPAFD exciter block diagram](../../../../../docs/Figures/PhasorDynamics/BPAFD/diagram.png)

Figure 1: BPAFD exciter model. Figure courtesy of the
[PowerWorld BPAFD model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20BPA%20FD.htm).

## Model Parameters

Symbol                 | Units  | JSON     | Description                       | Typical Value | Note
-----------------------|--------|----------|-----------------------------------|---------------|---------------
$S^\mathrm{rate}$      | [MVA]  | `mva`    | Machine power base                | 100.0         | Machine rating
$R_C$                  | [p.u.] | `Rc`     | Load compensation resistance      | 0.0           |
$X_C$                  | [p.u.] | `Xc`     | Load compensation reactance       | 0.0           |
$T_R$                  | [s]    | `Tr`     | Voltage transducer time constant  | 0.0           |
$K_A$                  | [p.u.] | `Ka`     | Voltage-regulator gain            | 120.0         |
$T_A$                  | [s]    | `Ta`     | Voltage-regulator time constant   | 0.15          |
$V_R^{\max}$           | [p.u.] | `Vrmax`  | Maximum voltage-regulator output  | 1.2           |
$V_R^{\min}$           | [p.u.] | `Vrmin`  | Minimum voltage-regulator output  | -1.2          |
$K_E$                  | [p.u.] | `Ke`     | Exciter field resistance constant | 1.0           |
$T_E$                  | [s]    | `Te`     | Exciter time constant             | 0.5           |
$E_\mathrm{fd}^{\max}$ | [p.u.] | `Efdmax` | Maximum field voltage             | 6.0           |
$K_F$                  | [p.u.] | `Kf`     | Rate feedback gain                | 0.05          |
$T_F$                  | [s]    | `Tf`     | Rate feedback time constant       | 1.0           |
$K_P$                  | [p.u.] | `Kp`     | Potential source gain             | 1.7           |
$K_I$                  | [p.u.] | `Ki`     | Current source gain               | 1.7           |
$K_C$                  | [p.u.] | `Kc`     | Rectifier loading factor          | 0.4           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_A, T_E, T_F\} \\
  S^\mathrm{rate} &> 0 \\
  K_P, K_I, K_C &\ge 0 \\
  K_A &> 0 \\
  V_R^{\min} &< V_R^{\max} \\
  E_\mathrm{fd}^{\max} &> 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{rate}} \\
  s_\mathrm{src} &= \begin{cases} 1 & K_P > 0 \text{ or } K_I > 0\\ 0 & \text{otherwise} \end{cases}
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
----------------|--------|------------------------------|-------------------------------------------
$E_\mathrm{fd}$ | [p.u.] | Field voltage                | State 1 in Fig. 1; published through `efd`
$V_C$           | [p.u.] | Filtered compensated voltage | State 2 in Fig. 1
$V_R$           | [p.u.] | Voltage-regulator output     | State 3 in Fig. 1
$x_F$           | [p.u.] | Rate feedback state          | State 4 in Fig. 1

#### Algebraic

Symbol | Units  | Description              | Note
-------|--------|--------------------------|-----
$e_V$  | [p.u.] | Voltage error            |
$V_B$  | [p.u.] | Rectified source voltage |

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

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup).

The rectifier loading curve $f(I_N)$ is defined in
[Appendix A](#appendix-a-rectifier-loading).

```math
\begin{aligned}
  V_{\mathrm{comp},r} &= V_r + k_\mathrm{base}(R_C I_r - X_C I_i) \\
  V_{\mathrm{comp},i} &= V_i + k_\mathrm{base}(R_C I_i + X_C I_r) \\
  V_\mathrm{comp} &= \sqrt{V_{\mathrm{comp},r}^2 + V_{\mathrm{comp},i}^2} \\
  V_F &= \dfrac{K_F}{T_F}(E_\mathrm{fd} - x_F) \\
  V_{E,r} &= K_P V_r - K_I k_\mathrm{base} I_i \\
  V_{E,i} &= K_P V_i + K_I k_\mathrm{base} I_r \\
  V_E &= \sqrt{V_{E,r}^2 + V_{E,i}^2 + 1 - s_\mathrm{src}}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{E}_\mathrm{fd} + \text{antiwindup}\left(E_\mathrm{fd}, \dfrac{1}{T_E}(V_R + V_B - K_E E_\mathrm{fd});\, 0, E_\mathrm{fd}^{\max}\right) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(V_\mathrm{comp} - V_C) \\
  0 &= -\dot{V}_R + \text{antiwindup}\left(V_R, \dfrac{1}{T_A}\left[K_A e_V - V_R\right];\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_F}(E_\mathrm{fd} - x_F)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + V_\mathrm{ref} + V_S - V_C - V_F \\
  0 &= -V_B + s_\mathrm{src} V_E f\!\left(\dfrac{K_C I_\mathrm{fd}}{V_E}\right) + 1 - s_\mathrm{src}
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
  V_{E,i} &\leftarrow K_P V_i + K_I k_\mathrm{base} I_r \\
  V_{E,r} &\leftarrow K_P V_r - K_I k_\mathrm{base} I_i \\
  V_E &\leftarrow \sqrt{V_{E,r}^2 + V_{E,i}^2 + 1 - s_\mathrm{src}} \\
  V_B &\leftarrow s_\mathrm{src} V_E f\!\left(\dfrac{K_C I_\mathrm{fd}}{V_E}\right) + 1 - s_\mathrm{src} \\
  V_{\mathrm{comp},i} &\leftarrow V_i + k_\mathrm{base}(R_C I_i + X_C I_r) \\
  V_{\mathrm{comp},r} &\leftarrow V_r + k_\mathrm{base}(R_C I_r - X_C I_i) \\
  V_\mathrm{comp} &\leftarrow \sqrt{V_{\mathrm{comp},r}^2 + V_{\mathrm{comp},i}^2} \\
  V_C &\leftarrow V_\mathrm{comp} \\
  x_F &\leftarrow E_\mathrm{fd} \\
  V_F &\leftarrow 0 \\
  e_V &\leftarrow V_\mathrm{ref} + V_S - V_C - V_F \\
  V_R &\leftarrow \min\left(\max\left(K_A e_V, V_R^{\min}\right), V_R^{\max}\right)
\end{aligned}
```

A limited state starts within its limits.

## Monitors

Monitor | Units  | Description              | Note
--------|--------|--------------------------|----------------
`efd`   | [p.u.] | Field-voltage output     | $E_\mathrm{fd}$
`vr`    | [p.u.] | Voltage-regulator output | $V_R$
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
