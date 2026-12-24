# REXSY1

REXSY1 is the REXSYS excitation-system model with terminal-current compounding
of the exciter field.

## Notes

- $V_E$ has the lower limit 0 of an alternator behind a rectifier, which Fig. 1
  does not draw.

## Block Diagram

![REXSY1 exciter block diagram](../../../../../docs/Figures/PhasorDynamics/REXSY1/diagram.png)

Figure 1: REXSY1 exciter model. Figure courtesy of the
[PowerWorld REXSY1 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20REXSY1.htm).

## Model Parameters

Symbol            | Units     | JSON    | Description                               | Typical Value | Note
------------------|-----------|---------|-------------------------------------------|---------------|----------------------------------------------------------------
$S^\mathrm{rate}$ | [MVA]     | `mva`   | Machine power base                        | 100.0         | Machine rating
$T_R$             | [s]       | `Tr`    | Voltage transducer time constant          | 0.0           |
$K_\mathrm{VP}$   | [p.u.]    | `Kvp`   | Voltage-regulator proportional gain       | 800.0         |
$K_\mathrm{VI}$   | [p.u./s]  | `Kvi`   | Voltage-regulator integral gain           | 0.0           |
$V_I^{\max}$      | [p.u.]    | `ViMax` | Voltage-regulator input limit             | 0.1           |
$T_A$             | [s]       | `Ta`    | Voltage-regulator time constant           | 0.01          |
$T_\mathrm{B1}$   | [s]       | `Tb1`   | First lag time constant                   | 0.0           |
$T_\mathrm{C1}$   | [s]       | `Tc1`   | First lead time constant                  | 0.0           |
$T_\mathrm{B2}$   | [s]       | `Tb2`   | Second lag time constant                  | 0.0           |
$T_\mathrm{C2}$   | [s]       | `Tc2`   | Second lead time constant                 | 0.0           |
$V_R^{\max}$      | [p.u.]    | `Vrmax` | Maximum voltage-regulator output          | 8.0           | Multiplied by $F$
$V_R^{\min}$      | [p.u.]    | `Vrmin` | Minimum voltage-regulator output          | -4.0          | Multiplied by $F$
$K_F$             | [p.u.]    | `Kf`    | Rate feedback gain                        | 0.05          |
$T_F$             | [s]       | `Tf`    | Rate feedback time constant               | 1.0           |
$T_\mathrm{F1}$   | [s]       | `Tf1`   | Feedback lead time constant               | 0.0           |
$T_\mathrm{F2}$   | [s]       | `Tf2`   | Feedback lag time constant                | 0.0           |
$I_\mathrm{fb}$   | [integer] | `Fbf`   | Rate feedback signal flag                 | 1             | 0: regulator output, 1: exciter field current, 2: field voltage
$K_\mathrm{IP}$   | [p.u.]    | `Kip`   | Field-current regulator proportional gain | 1.0           |
$K_\mathrm{II}$   | [p.u./s]  | `Kii`   | Field-current regulator integral gain     | 0.0           |
$T_P$             | [s]       | `Tp`    | Field-current bridge time constant        | 0.01          |
$V_F^{\max}$      | [p.u.]    | `VfMax` | Maximum field-current bridge output       | 8.0           | Multiplied by $F$
$V_F^{\min}$      | [p.u.]    | `VfMin` | Minimum field-current bridge output       | -4.0          | Multiplied by $F$
$K_H$             | [p.u.]    | `Kh`    | Field-current feedback gain               | 0.0           |
$K_E$             | [p.u.]    | `Ke`    | Exciter field proportional constant       | 1.0           |
$T_E$             | [s]       | `Te`    | Exciter field time constant               | 1.2           |
$K_C$             | [p.u.]    | `Kc`    | Rectifier regulation factor               | 0.05          |
$K_D$             | [p.u.]    | `Kd`    | Exciter regulation factor                 | 2.0           |
$E_1$             | [p.u.]    | `E1`    | Exciter flux at knee of curve             | 3.0           |
$S_E(E_1)$        | [p.u.]    | `SE1`   | Saturation factor at E1                   | 0.0001        |
$E_2$             | [p.u.]    | `E2`    | Maximum exciter flux                      | 4.0           |
$S_E(E_2)$        | [p.u.]    | `SE2`   | Saturation factor at E2                   | 0.001         |
$s_\mathrm{lim}$  | [boolean] | `Flimf` | Limit type flag                           | `false`       | true: limits scale with terminal voltage
$X_C$             | [p.u.]    | `Xc`    | Exciter compounding reactance             | 0.0           |
$V_C^{\max}$      | [p.u.]    | `VcMax` | Maximum compounding voltage               | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_A, T_\mathrm{B1}, T_\mathrm{B2}, T_F, T_\mathrm{F2}, T_P, T_E\} \\
  S^\mathrm{rate} &> 0 \\
  T_\mathrm{C1}, T_\mathrm{C2}, T_\mathrm{F1}, K_C, X_C, V_C^{\max} &\ge 0 \\
  s_\mathrm{lim} &\in \{0, 1\} \\
  \lvert K_\mathrm{VP}\rvert + \lvert K_\mathrm{VI}\rvert &> 0 \\
  \lvert K_\mathrm{IP}\rvert + \lvert K_\mathrm{II}\rvert &> 0 \\
  K_E + K_D &> 0 \\
  V_I^{\max} &> 0 \\
  V_R^{\min} &< V_R^{\max} \\
  V_F^{\min} &< V_F^{\max} \\
  I_\mathrm{fb} &\in \{0, 1, 2\}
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
  s_{\mathrm{fb},k} &= \begin{cases} 1 & I_\mathrm{fb} = k \\
  0 & \text{otherwise} \end{cases}, \quad k \in \{0, 1, 2\} \\
  s_\mathrm{c} &= \begin{cases} 1 & X_C > 0 \\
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

Symbol          | Units  | Description                            | Note
----------------|--------|----------------------------------------|-------------------
$V_E$           | [p.u.] | Alternator voltage behind commutation  | State 1 in Fig. 1
$V_C$           | [p.u.] | Filtered terminal voltage              | State 2 in Fig. 1
$x_P$           | [p.u.] | Field-current bridge state             | State 3 in Fig. 1
$x_I$           | [p.u.] | Field-current regulator integral state | State 4 in Fig. 1
$x_A$           | [p.u.] | Voltage-regulator lag state            | State 5 in Fig. 1
$x_V$           | [p.u.] | Voltage-regulator integral state       | State 6 in Fig. 1
$x_1$           | [p.u.] | First lead-lag state                   | State 7 in Fig. 1
$x_2$           | [p.u.] | Second lead-lag state                  | State 8 in Fig. 1
$x_F$           | [p.u.] | Rate feedback state                    | State 9 in Fig. 1
$x_\mathrm{FL}$ | [p.u.] | Feedback lead-lag state                | State 10 in Fig. 1

#### Algebraic

Symbol          | Units  | Description                         | Note
----------------|--------|-------------------------------------|------------------------
$F$             | [p.u.] | Limit factor                        |
$V_R$           | [p.u.] | Limited voltage-regulator output    |
$V_P$           | [p.u.] | Limited field-current bridge output |
$I_\mathrm{FE}$ | [p.u.] | Exciter field current               |
$E_\mathrm{fd}$ | [p.u.] | Field voltage                       | Published through `efd`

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

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag), [`min`](../../../../CommonMath.md#minimum), [`qramp`](../../../../CommonMath.md#quadratic-ramp).

The rectifier loading curve $f(I_N)$ is defined in
[Appendix A](#appendix-a-rectifier-loading).

The lower-limit rule $\text{awmin}$ is defined in
[Appendix B](#appendix-b-lower-limit-antiwindup).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_\mathrm{FB} &= s_{\mathrm{fb},0} V_R + s_{\mathrm{fb},1} I_\mathrm{FE} + s_{\mathrm{fb},2} E_\mathrm{fd} \\
  V_W &= \dfrac{K_F}{T_F}(V_\mathrm{FB} - x_F) \\
  V_F &= \text{leadlag}(V_W, x_\mathrm{FL}; T_\mathrm{F1}, T_\mathrm{F2}) \\
  e_V &= \text{clamp}(V_\mathrm{ref} + V_S + s_\mathrm{uel} V_\mathrm{uel} + s_\mathrm{oel} V_\mathrm{oel} - V_C - V_F;\, -V_I^{\max}, V_I^{\max}) \\
  u_V &= K_\mathrm{VP} e_V + x_V \\
  V_\mathrm{L1} &= \text{leadlag}(u_V, x_1; T_\mathrm{C1}, T_\mathrm{B1}) \\
  V_\mathrm{L2} &= \text{leadlag}(V_\mathrm{L1}, x_2; T_\mathrm{C2}, T_\mathrm{B2}) \\
  e_I &= V_R - K_H I_\mathrm{FE} \\
  I_T &= \sqrt{(k_\mathrm{base} I_r)^2 + (k_\mathrm{base} I_i)^2 + 1 - s_\mathrm{c}} \\
  V_X &= s_\mathrm{c}\,\text{min}(X_C I_T, V_C^{\max})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_E + \text{awmin}\left(V_E, \dfrac{1}{T_E}(V_P + V_X - I_\mathrm{FE});\, 0\right) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{x}_P + \text{antiwindup}\left(x_P, \dfrac{1}{T_P}(K_\mathrm{IP} e_I + x_I - x_P);\, F V_F^{\min}, F V_F^{\max}\right) \\
  0 &= -\dot{x}_I + K_\mathrm{II} e_I \\
  0 &= -\dot{x}_A + \text{antiwindup}\left(x_A, \dfrac{1}{T_A}(V_\mathrm{L2} - x_A);\, F V_R^{\min}, F V_R^{\max}\right) \\
  0 &= -\dot{x}_V + K_\mathrm{VI} e_V \\
  0 &= -\dot{x}_1 + \dfrac{1}{T_\mathrm{B1}}(u_V - x_1) \\
  0 &= -\dot{x}_2 + \dfrac{1}{T_\mathrm{B2}}(V_\mathrm{L1} - x_2) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_F}(V_\mathrm{FB} - x_F) \\
  0 &= -\dot{x}_\mathrm{FL} + \dfrac{1}{T_\mathrm{F2}}(V_W - x_\mathrm{FL})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -F + \left[1 + s_\mathrm{lim}(E_C - 1)\right]\left(K_E + K_D + \dfrac{S_B}{V_E}\,\text{qramp}(V_E - S_A)\right) \\
  0 &= -V_R + \text{clamp}(x_A;\, F V_R^{\min}, F V_R^{\max}) \\
  0 &= -V_P + \text{clamp}(x_P;\, F V_F^{\min}, F V_F^{\max}) \\
  0 &= -I_\mathrm{FE} + K_E V_E + S_B\,\text{qramp}(V_E - S_A) + K_D I_\mathrm{fd} \\
  0 &= -E_\mathrm{fd} + V_E f\!\left(\dfrac{K_C I_\mathrm{fd}}{V_E}\right)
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
$V_E$            | [p.u.] | `ve`   | Alternator voltage behind commutation         |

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
  I_\mathrm{FE} &\leftarrow K_E V_E + S_B\,\text{qramp}(V_E - S_A) + K_D I_\mathrm{fd} \\
  F &\leftarrow \left[1 + s_\mathrm{lim}(E_C - 1)\right]\left(K_E + K_D + \dfrac{S_B}{V_E}\,\text{qramp}(V_E - S_A)\right) \\
  V_C &\leftarrow E_C \\
  I_T &\leftarrow \sqrt{(k_\mathrm{base} I_r)^2 + (k_\mathrm{base} I_i)^2 + 1 - s_\mathrm{c}} \\
  V_P &\leftarrow I_\mathrm{FE} - s_\mathrm{c}\,\text{min}(X_C I_T, V_C^{\max}) \\
  x_P &\leftarrow V_P \\
  e_I &\leftarrow \begin{cases} 0 & K_\mathrm{II} \ne 0 \\ \dfrac{x_P}{K_\mathrm{IP}} & K_\mathrm{II} = 0 \end{cases} \\
  x_I &\leftarrow x_P - K_\mathrm{IP} e_I \\
  V_R &\leftarrow e_I + K_H I_\mathrm{FE} \\
  V_\mathrm{FB} &\leftarrow s_{\mathrm{fb},0} V_R + s_{\mathrm{fb},1} I_\mathrm{FE} + s_{\mathrm{fb},2} E_\mathrm{fd} \\
  x_F &\leftarrow V_\mathrm{FB} \\
  V_W &\leftarrow 0 \\
  x_\mathrm{FL} &\leftarrow 0 \\
  x_A &\leftarrow V_R \\
  V_F &\leftarrow 0 \\
  e_V &\leftarrow \text{clamp}(V_\mathrm{ref} + V_S + s_\mathrm{uel} V_\mathrm{uel} + s_\mathrm{oel} V_\mathrm{oel} - V_C - V_F;\, -V_I^{\max}, V_I^{\max}) \\
  x_V &\leftarrow x_A - K_\mathrm{VP} e_V \\
  u_V &\leftarrow K_\mathrm{VP} e_V + x_V \\
  x_1 &\leftarrow u_V \\
  V_\mathrm{L1} &\leftarrow x_1 \\
  x_2 &\leftarrow V_\mathrm{L1}
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|----------------
`efd`   | [p.u.] | Field-voltage output                  | $E_\mathrm{fd}$
`ve`    | [p.u.] | Alternator voltage behind commutation | $V_E$
`vr`    | [p.u.] | Limited voltage-regulator output      | $V_R$
`ife`   | [p.u.] | Exciter field current                 | $I_\mathrm{FE}$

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
