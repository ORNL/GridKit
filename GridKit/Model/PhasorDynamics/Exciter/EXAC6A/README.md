# EXAC6A

EXAC6A is the IEEE type AC6A excitation-system model with a rotating
alternator, an uncontrolled rectifier, a regulator supplied from the generator
terminals, and an exciter field-current limiter.

## Notes

None.

## Block Diagram

![EXAC6A exciter block diagram](../../../../../docs/Figures/PhasorDynamics/EXAC6A/diagram.png)

Figure 1: EXAC6A exciter model. Figure courtesy of the
[PowerWorld EXAC6A model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20EXAC6A.htm).

## Model Parameters

Symbol                       | Units  | JSON     | Description                                             | Typical Value | Note
-----------------------------|--------|----------|---------------------------------------------------------|---------------|-----
$T_R$                        | [s]    | `Tr`     | Voltage transducer time constant                        | 0.02          |
$K_A$                        | [p.u.] | `Ka`     | Voltage-regulator gain                                  | 536.0         |
$T_A$                        | [s]    | `Ta`     | Voltage-regulator lag time constant                     | 0.086         |
$T_K$                        | [s]    | `Tk`     | Voltage-regulator lead time constant                    | 0.18          |
$T_B$                        | [s]    | `Tb`     | Lead-lag denominator time constant                      | 9.0           |
$T_C$                        | [s]    | `Tc`     | Lead-lag numerator time constant                        | 3.0           |
$V_A^{\max}$                 | [p.u.] | `VaMax`  | Maximum voltage-regulator output                        | 75.0          |
$V_A^{\min}$                 | [p.u.] | `VaMin`  | Minimum voltage-regulator output                        | -75.0         |
$V_R^{\max}$                 | [p.u.] | `Vrmax`  | Maximum exciter field voltage at rated terminal voltage | 44.0          |
$V_R^{\min}$                 | [p.u.] | `Vrmin`  | Minimum exciter field voltage at rated terminal voltage | -36.0         |
$T_E$                        | [s]    | `Te`     | Exciter time constant                                   | 1.0           |
$K_H$                        | [p.u.] | `Kh`     | Field-current limiter gain                              | 92.0          |
$T_J$                        | [s]    | `Tj`     | Field-current limiter lead time constant                | 0.02          |
$T_H$                        | [s]    | `Th`     | Field-current limiter lag time constant                 | 0.08          |
$V_\mathrm{FE}^\mathrm{lim}$ | [p.u.] | `Vfelim` | Exciter field-current limit                             | 19.0          |
$V_H^{\max}$                 | [p.u.] | `Vhmax`  | Maximum field-current limiter output                    | 75.0          |
$K_C$                        | [p.u.] | `Kc`     | Rectifier loading factor                                | 0.173         |
$K_D$                        | [p.u.] | `Kd`     | Demagnetizing factor                                    | 1.91          |
$K_E$                        | [p.u.] | `Ke`     | Exciter field resistance constant                       | 1.6           |
$E_1$                        | [p.u.] | `E1`     | First saturation voltage point                          | 7.4           |
$S_E(E_1)$                   | [p.u.] | `SE1`    | Saturation coefficient at E1                            | 0.214         |
$E_2$                        | [p.u.] | `E2`     | Second saturation voltage point                         | 5.55          |
$S_E(E_2)$                   | [p.u.] | `SE2`    | Saturation coefficient at E2                            | 0.044         |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_A, T_B, T_E, T_H\} \\
  T_K, T_C, K_H, T_J, K_C &\ge 0 \\
  K_A &> 0 \\
  V_A^{\min} &< V_A^{\max} \\
  V_R^{\min} &< V_R^{\max} \\
  V_H^{\max} &> 0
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
  s_\mathrm{uel} &= \begin{cases} 1 & \text{signal \texttt{vuel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  s_\mathrm{oel} &= \begin{cases} 1 & \text{signal \texttt{voel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  C &= \sqrt{\dfrac{E_2 S_E(E_2)}{E_1 S_E(E_1)}} \\
  S_A &= \dfrac{C E_1 - E_2}{C - 1} \\
  S_B &= \dfrac{E_1 S_E(E_1)}{(E_1 - S_A)^2}
\end{aligned}
```

A zero saturation value at one point places $S_A$ at that point.

## Model Ports

Name    | Port   | Init  | Description
--------|--------|-------|-------------------------------
`bus`   | Bus    | Known | Terminal bus voltage
`speed` | Input  | Known | Machine speed deviation
`ifd`   | Input  | Known | Machine field current
`vref`  | Input  | Known | Voltage-control reference
`vs`    | Input  | Known | Stabilizer input signal
`vuel`  | Input  | Known | Under-excitation limiter input
`voel`  | Input  | Known | Over-excitation limiter input
`efd`   | Output | Known | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description                           | Note
----------------|--------|---------------------------------------|------------------
$V_E$           | [p.u.] | Alternator voltage behind commutation | State 1 in Fig. 1
$V_C$           | [p.u.] | Filtered terminal voltage             | State 2 in Fig. 1
$x_A$           | [p.u.] | Voltage-regulator state               | State 3 in Fig. 1
$x_\mathrm{LL}$ | [p.u.] | Lead-lag state                        | State 4 in Fig. 1
$x_H$           | [p.u.] | Field-current limiter state           | State 5 in Fig. 1

#### Algebraic

Symbol            | Units  | Description                    | Note
------------------|--------|--------------------------------|------------------------
$e_V$             | [p.u.] | Voltage error                  |
$V_A$             | [p.u.] | Voltage-regulator output       |
$V_R$             | [p.u.] | Exciter field voltage          |
$V_\mathrm{FE}$   | [p.u.] | Exciter field-current feedback |
$V_\mathrm{rect}$ | [p.u.] | Rectifier output voltage       |
$E_\mathrm{fd}$   | [p.u.] | Field voltage                  | Published through `efd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                           | Note
-----------------|--------|---------------------------------------|--------------------
$V_r$            | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$            | [p.u.] | Terminal voltage, imaginary component | Bus input
$\omega$         | [p.u.] | Machine speed deviation               | Signal port `speed`
$I_\mathrm{fd}$  | [p.u.] | Machine field current                 | Signal port `ifd`
$V_\mathrm{ref}$ | [p.u.] | Voltage-control reference             | Signal port `vref`
$V_S$            | [p.u.] | Stabilizer input signal               | Signal port `vs`
$V_\mathrm{uel}$ | [p.u.] | Under-excitation limiter input        | Signal port `vuel`
$V_\mathrm{oel}$ | [p.u.] | Over-excitation limiter input         | Signal port `voel`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag), [`qramp`](../../../../CommonMath.md#quadratic-ramp).

The rectifier loading curve $f(I_N)$ is defined in
[Appendix A](#appendix-a-rectifier-loading).

The lower-limit rule $\text{awmin}$ is defined in
[Appendix B](#appendix-b-lower-limit-antiwindup).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_1 &= \text{leadlag}(K_A e_V, x_A; T_K, T_A) \\
  V_H &= \text{clamp}\left(K_H(V_\mathrm{FE} - V_\mathrm{FE}^\mathrm{lim});\, 0, V_H^{\max}\right) \\
  V_F &= \text{leadlag}(V_H, x_H; T_J, T_H)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_E + \text{awmin}\left(V_E, \dfrac{1}{T_E}(V_R - V_\mathrm{FE});\, 0\right) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{x}_A + \dfrac{1}{T_A}(K_A e_V - x_A) \\
  0 &= -\dot{x}_\mathrm{LL} + \text{antiwindup}\left(x_\mathrm{LL}, \dfrac{1}{T_B}(V_1 - x_\mathrm{LL});\, V_A^{\min}, V_A^{\max}\right) \\
  0 &= -\dot{x}_H + \dfrac{1}{T_H}(V_H - x_H)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + V_\mathrm{ref} + V_S + s_\mathrm{uel} V_\mathrm{uel} + s_\mathrm{oel} V_\mathrm{oel} - V_C \\
  0 &= -V_A + \text{clamp}\left(\text{leadlag}(V_1, x_\mathrm{LL}; T_C, T_B);\, V_A^{\min}, V_A^{\max}\right) \\
  0 &= -V_R + \text{clamp}(V_A - V_F;\, E_C V_R^{\min}, E_C V_R^{\max}) \\
  0 &= -V_\mathrm{FE} + K_E V_E + S_B\,\text{qramp}(V_E - S_A) + K_D I_\mathrm{fd} \\
  0 &= -V_\mathrm{rect} + V_E f\!\left(\dfrac{K_C I_\mathrm{fd}}{V_E}\right) \\
  0 &= -E_\mathrm{fd} + (1 + \omega)V_\mathrm{rect}
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol           | Units  | JSON    | Description                           | Default
-----------------|--------|---------|---------------------------------------|--------
$E_\mathrm{fd}$  | [p.u.] | `efd`   | Field-voltage output                  |
$\omega$         | [p.u.] | `speed` | Machine speed deviation               | 0.0
$I_\mathrm{fd}$  | [p.u.] | `ifd`   | Machine field current                 | 0.0
$V_S$            | [p.u.] | `vs`    | Stabilizer input signal               | 0.0
$V_\mathrm{uel}$ | [p.u.] | `vuel`  | Under-excitation limiter input        | 0.0
$V_\mathrm{oel}$ | [p.u.] | `voel`  | Over-excitation limiter input         | 0.0
$V_\mathrm{ref}$ | [p.u.] | `vref`  | Voltage-control reference             | 0.0
$V_E$            | [p.u.] | `ve`    | Alternator voltage behind commutation |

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
  V_\mathrm{rect} &\leftarrow V_E f\!\left(\dfrac{K_C I_\mathrm{fd}}{V_E}\right) \\
  V_\mathrm{FE} &\leftarrow K_E V_E + S_B\,\text{qramp}(V_E - S_A) + K_D I_\mathrm{fd} \\
  V_C &\leftarrow E_C \\
  e_V &\leftarrow V_\mathrm{ref} + V_S + s_\mathrm{uel} V_\mathrm{uel} + s_\mathrm{oel} V_\mathrm{oel} - V_C \\
  x_A &\leftarrow K_A e_V \\
  V_1 &\leftarrow x_A \\
  x_\mathrm{LL} &\leftarrow \min\left(\max\left(V_1, V_A^{\min}\right), V_A^{\max}\right) \\
  V_A &\leftarrow \text{clamp}\left(\text{leadlag}(V_1, x_\mathrm{LL}; T_C, T_B);\, V_A^{\min}, V_A^{\max}\right) \\
  V_H &\leftarrow \text{clamp}\left(K_H(V_\mathrm{FE} - V_\mathrm{FE}^\mathrm{lim});\, 0, V_H^{\max}\right) \\
  x_H &\leftarrow V_H \\
  V_F &\leftarrow x_H \\
  V_R &\leftarrow \text{clamp}(V_A - V_F;\, E_C V_R^{\min}, E_C V_R^{\max})
\end{aligned}
```

A limited state starts within its limits.

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|----------------
`efd`   | [p.u.] | Field-voltage output                  | $E_\mathrm{fd}$
`ve`    | [p.u.] | Alternator voltage behind commutation | $V_E$
`va`    | [p.u.] | Voltage-regulator output              | $V_A$
`vr`    | [p.u.] | Exciter field voltage                 | $V_R$
`vfe`   | [p.u.] | Exciter field-current feedback        | $V_\mathrm{FE}$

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

## Appendix B: Lower-Limit Antiwindup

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
