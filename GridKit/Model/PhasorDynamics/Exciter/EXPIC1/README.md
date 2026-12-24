# EXPIC1

EXPIC1 is a proportional-integral excitation-system model with cascaded
regulator filters, rate feedback of the regulator output, and a rectifier
supplied by a potential or compound source.

## Notes

None.

## Block Diagram

![EXPIC1 exciter block diagram](../../../../../docs/Figures/PhasorDynamics/EXPIC1/diagram.png)

Figure 1: EXPIC1 exciter model. Figure courtesy of the
[PowerWorld EXPIC1 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20EXPIC1.htm).

## Model Parameters

Symbol                 | Units    | JSON     | Description                                              | Typical Value | Note
-----------------------|----------|----------|----------------------------------------------------------|---------------|-------------------------------
$S^\mathrm{rate}$      | [MVA]    | `mva`    | Machine power base                                       | 100.0         | Machine rating
$T_R$                  | [s]      | `Tr`     | Voltage transducer time constant                         | 0.0           |
$K_A$                  | [p.u./s] | `Ka`     | Integral gain of the PI regulator                        | 3.15          |
$T_\mathrm{A1}$        | [s]      | `Ta1`    | Numerator time constant of the PI regulator              | 1.0           |
$V_\mathrm{R1}^{\max}$ | [p.u.]   | `Vr1`    | Maximum PI regulator output                              | 1.0           |
$V_\mathrm{R2}^{\min}$ | [p.u.]   | `Vr2`    | Minimum PI regulator output                              | -0.87         |
$T_\mathrm{A2}$        | [s]      | `Ta2`    | First denominator time constant of the regulator filter  | 0.01          |
$T_\mathrm{A3}$        | [s]      | `Ta3`    | Numerator time constant of the regulator filter          | 0.0           |
$T_\mathrm{A4}$        | [s]      | `Ta4`    | Second denominator time constant of the regulator filter | 0.0           |
$V_R^{\max}$           | [p.u.]   | `Vrmax`  | Maximum regulator output                                 | 1.0           |
$V_R^{\min}$           | [p.u.]   | `Vrmin`  | Minimum regulator output                                 | -0.87         |
$K_F$                  | [p.u.]   | `Kf`     | Rate feedback gain                                       | 0.0           |
$T_\mathrm{F1}$        | [s]      | `Tf1`    | First rate feedback time constant                        | 1.0           |
$T_\mathrm{F2}$        | [s]      | `Tf2`    | Second rate feedback time constant                       | 0.1           |
$E_\mathrm{fd}^{\max}$ | [p.u.]   | `Efdmax` | Maximum exciter input                                    | 8.0           |
$E_\mathrm{fd}^{\min}$ | [p.u.]   | `Efdmin` | Minimum exciter input                                    | -0.87         |
$K_E$                  | [p.u.]   | `Ke`     | Exciter field resistance line slope margin               | 1.0           |
$T_E$                  | [s]      | `Te`     | Exciter time constant                                    | 0.02          | 0: $E_\mathrm{fd} = E_0$
$E_1$                  | [p.u.]   | `E1`     | First saturation voltage point                           | 0.0           |
$S_E(E_1)$             | [p.u.]   | `SE1`    | Saturation coefficient at E1                             | 0.0           |
$E_2$                  | [p.u.]   | `E2`     | Second saturation voltage point                          | 0.0           |
$S_E(E_2)$             | [p.u.]   | `SE2`    | Saturation coefficient at E2                             | 0.0           |
$K_P$                  | [p.u.]   | `Kp`     | Potential source gain                                    | 6.5           |
$K_I$                  | [p.u.]   | `Ki`     | Current source gain                                      | 0.0           | $V_B = 1$ when $K_P = K_I = 0$
$K_C$                  | [p.u.]   | `Kc`     | Rectifier loading factor                                 | 0.08          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_\mathrm{A2}, T_\mathrm{A4}, T_\mathrm{F1}, T_\mathrm{F2}\} \\
  S^\mathrm{rate} &> 0 \\
  T_\mathrm{A1}, T_\mathrm{A3}, T_E, K_P, K_I, K_C &\ge 0 \\
  K_A &> 0 \\
  V_\mathrm{R2}^{\min} &< V_\mathrm{R1}^{\max} \\
  V_R^{\min} &< V_R^{\max} \\
  E_\mathrm{fd}^{\min} &< E_\mathrm{fd}^{\max}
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
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{rate}} \\
  s_\mathrm{src} &= \begin{cases} 1 & K_P > 0 \text{ or } K_I > 0 \\
  0 & \text{otherwise} \end{cases} \\
  s_\mathrm{exc} &= \begin{cases} 1 & T_E > 0 \\
  0 & \text{otherwise} \end{cases} \\
  T_E' &= \max(T_E, \epsilon_T) \\
  s_\mathrm{uel} &= \begin{cases} 1 & \text{signal \texttt{vuel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  s_\mathrm{oel} &= \begin{cases} 1 & \text{signal \texttt{voel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  C &= \sqrt{\dfrac{E_2 S_E(E_2)}{E_1 S_E(E_1)}} \\
  S_A &= \dfrac{C E_1 - E_2}{C - 1} \\
  S_B &= \dfrac{E_1 S_E(E_1)}{(E_1 - S_A)^2}
\end{aligned}
```

A zero saturation value at one point places $S_A$ at that point.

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

Symbol          | Units  | Description                   | Note
----------------|--------|-------------------------------|-------------------------------------------
$E_\mathrm{fd}$ | [p.u.] | Field voltage                 | State 1 in Fig. 1; published through `efd`
$E_T$           | [p.u.] | Sensed terminal voltage       | State 2 in Fig. 1
$x_A$           | [p.u.] | PI regulator integral state   | State 3 in Fig. 1
$x_\mathrm{R1}$ | [p.u.] | First regulator filter state  | State 4 in Fig. 1
$x_\mathrm{R2}$ | [p.u.] | Second regulator filter state | State 5 in Fig. 1
$V_\mathrm{F1}$ | [p.u.] | First rate feedback state     | State 6 in Fig. 1
$x_\mathrm{F2}$ | [p.u.] | Second rate feedback state    | State 7 in Fig. 1

#### Algebraic

Symbol           | Units  | Description                                   | Note
-----------------|--------|-----------------------------------------------|-----------------------------------
$e_V$            | [p.u.] | Voltage error                                 |
$V_A$            | [p.u.] | Limited PI regulator output                   |
$V_R$            | [p.u.] | Limited regulator output                      |
$s_E$            | [p.u.] | Exciter saturation contribution               | $E_\mathrm{fd} S_E(E_\mathrm{fd})$
$V_\mathrm{src}$ | [p.u.] | Magnitude of the potential and current source |
$F_\mathrm{ex}$  | [p.u.] | Rectifier loading factor                      |
$V_B$            | [p.u.] | Rectified source voltage                      |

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

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag), [`qramp`](../../../../CommonMath.md#quadratic-ramp).

The rectifier loading curve $f(I_N)$ is defined in
[Appendix A](#appendix-a-rectifier-loading).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  u_\mathrm{PI} &= K_A T_\mathrm{A1} e_V + x_A \\
  V_F &= \dfrac{K_F}{T_\mathrm{F2}}(V_\mathrm{F1} - x_\mathrm{F2}) \\
  V_{\mathrm{src},r} &= K_P V_r - K_I k_\mathrm{base} I_i \\
  V_{\mathrm{src},i} &= K_P V_i + K_I k_\mathrm{base} I_r \\
  E_0 &= \text{clamp}(V_B V_R;\, E_\mathrm{fd}^{\min}, E_\mathrm{fd}^{\max})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{E}_\mathrm{fd} + \dfrac{1}{T_E'}\left[E_0 - s_\mathrm{exc}(K_E E_\mathrm{fd} + s_E) - (1 - s_\mathrm{exc})E_\mathrm{fd}\right] \\
  0 &= -\dot{E}_T + \dfrac{1}{T_R}(E_C - E_T) \\
  0 &= -\dot{x}_A + \text{antiwindup}(u_\mathrm{PI}, K_A e_V;\, V_\mathrm{R2}^{\min}, V_\mathrm{R1}^{\max}) \\
  0 &= -\dot{x}_\mathrm{R1} + \dfrac{1}{T_\mathrm{A2}}(V_A - x_\mathrm{R1}) \\
  0 &= -\dot{x}_\mathrm{R2} + \dfrac{1}{T_\mathrm{A4}}(x_\mathrm{R1} - x_\mathrm{R2}) \\
  0 &= -\dot{V}_\mathrm{F1} + \dfrac{1}{T_\mathrm{F1}}(V_R - V_\mathrm{F1}) \\
  0 &= -\dot{x}_\mathrm{F2} + \dfrac{1}{T_\mathrm{F2}}(V_\mathrm{F1} - x_\mathrm{F2})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + V_\mathrm{ref} + V_S + s_\mathrm{uel} V_\mathrm{uel} + s_\mathrm{oel} V_\mathrm{oel} - E_T - V_F \\
  0 &= -V_A + \text{clamp}(u_\mathrm{PI};\, V_\mathrm{R2}^{\min}, V_\mathrm{R1}^{\max}) \\
  0 &= -V_R + \text{clamp}\left(\text{leadlag}(x_\mathrm{R1}, x_\mathrm{R2}; T_\mathrm{A3}, T_\mathrm{A4});\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -s_E + S_B\,\text{qramp}(E_\mathrm{fd} - S_A) \\
  0 &= -V_\mathrm{src} + \sqrt{V_{\mathrm{src},r}^2 + V_{\mathrm{src},i}^2} \\
  0 &= -F_\mathrm{ex} + f\!\left(s_\mathrm{src}\dfrac{K_C I_\mathrm{fd}}{V_\mathrm{src}}\right) \\
  0 &= -V_B + s_\mathrm{src} V_\mathrm{src} F_\mathrm{ex} + 1 - s_\mathrm{src}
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
  V_{\mathrm{src},i} &\leftarrow K_P V_i + K_I k_\mathrm{base} I_r \\
  V_{\mathrm{src},r} &\leftarrow K_P V_r - K_I k_\mathrm{base} I_i \\
  V_\mathrm{src} &\leftarrow \sqrt{V_{\mathrm{src},r}^2 + V_{\mathrm{src},i}^2} \\
  F_\mathrm{ex} &\leftarrow f\!\left(s_\mathrm{src}\dfrac{K_C I_\mathrm{fd}}{V_\mathrm{src}}\right) \\
  V_B &\leftarrow s_\mathrm{src} V_\mathrm{src} F_\mathrm{ex} + 1 - s_\mathrm{src} \\
  s_E &\leftarrow S_B\,\text{qramp}(E_\mathrm{fd} - S_A) \\
  E_T &\leftarrow E_C \\
  E_0 &\leftarrow s_\mathrm{exc}(K_E E_\mathrm{fd} + s_E) + (1 - s_\mathrm{exc})E_\mathrm{fd} \\
  V_R &\leftarrow \dfrac{1}{V_B}\,E_0 \\
  V_\mathrm{F1} &\leftarrow V_R \\
  x_\mathrm{F2} &\leftarrow V_\mathrm{F1} \\
  V_F &\leftarrow 0 \\
  e_V &\leftarrow V_\mathrm{ref} + V_S + s_\mathrm{uel} V_\mathrm{uel} + s_\mathrm{oel} V_\mathrm{oel} - E_T - V_F \\
  x_\mathrm{R1}, x_\mathrm{R2}, V_A &\leftarrow V_R \\
  x_\mathrm{R2} &\leftarrow x_\mathrm{R1} \\
  V_A &\leftarrow V_R \\
  x_A &\leftarrow V_A
\end{aligned}
```

## Monitors

Monitor | Units  | Description                     | Note
--------|--------|---------------------------------|--------------------------------------------------
`efd`   | [p.u.] | Field-voltage output            | $E_\mathrm{fd}$
`et`    | [p.u.] | Sensed terminal voltage         | $E_T$
`va`    | [p.u.] | Limited PI regulator output     | $V_A$
`vr1`   | [p.u.] | First regulator filter state    | $x_\mathrm{R1}$
`vr`    | [p.u.] | Limited regulator output        | $V_R$
`vf1`   | [p.u.] | First rate feedback state       | $V_\mathrm{F1}$
`vf`    | [p.u.] | Rate feedback output            | $V_F$
`vb`    | [p.u.] | Rectified source voltage        | $V_B$
`in`    | [p.u.] | Normalized rectifier current    | $s_\mathrm{src} K_C I_\mathrm{fd}/V_\mathrm{src}$
`fex`   | [p.u.] | Rectifier loading factor        | $F_\mathrm{ex}$
`se`    | [p.u.] | Exciter saturation contribution | $s_E$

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
