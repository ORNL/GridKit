# REXS

REXS is a general-purpose rotating excitation-system model with a PI voltage
regulator, an inner PI field-current regulator, an alternator with an
uncontrolled rectifier, and terminal-current compounding.

## Notes

- The V/Hz limiter and `Limflg` are not in Fig. 1 and are not modeled; `Kvphz`
  and `Limflg` must be zero.
- The unused `Rcomp` and `Xcomp` are omitted.
- A positive $K_\mathrm{EFD}$ is positive feedback, as drawn in Fig. 1.

## Block Diagram

![REXS exciter block diagram](../../../../../docs/Figures/PhasorDynamics/REXS/diagram.png)

Figure 1: REXS exciter model. Figure courtesy of the
[PowerWorld REXS model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20REXS.htm).

## Model Parameters

Symbol            | Units     | JSON     | Description                               | Typical Value | Note
------------------|-----------|----------|-------------------------------------------|---------------|----------------------------------------------------------------
$S^\mathrm{rate}$ | [MVA]     | `mva`    | Machine power base                        | 100.0         | Machine rating
$T_R$             | [s]       | `Tr`     | Voltage transducer time constant          | 0.0           |
$K_\mathrm{VP}$   | [p.u.]    | `Kvp`    | Voltage-regulator proportional gain       | 2800.0        |
$K_\mathrm{VI}$   | [p.u./s]  | `Kvi`    | Voltage-regulator integral gain           | 0.0           |
$V_I^{\max}$      | [p.u.]    | `ViMax`  | Voltage-regulator input limit             | 0.1           |
$T_A$             | [s]       | `Ta`     | Voltage-regulator time constant           | 0.01          |
$T_\mathrm{B1}$   | [s]       | `Tb1`    | First lag time constant                   | 0.0           |
$T_\mathrm{C1}$   | [s]       | `Tc1`    | First lead time constant                  | 0.0           |
$T_\mathrm{B2}$   | [s]       | `Tb2`    | Second lag time constant                  | 0.0           |
$T_\mathrm{C2}$   | [s]       | `Tc2`    | Second lead time constant                 | 0.0           |
$V_R^{\max}$      | [p.u.]    | `Vrmax`  | Maximum control element output            | 47.0          |
$V_R^{\min}$      | [p.u.]    | `Vrmin`  | Minimum control element output            | -20.0         |
$K_F$             | [p.u.]    | `Kf`     | Rate feedback gain                        | 0.05          |
$T_F$             | [s]       | `Tf`     | Rate feedback time constant               | 1.0           |
$T_\mathrm{F1}$   | [s]       | `Tf1`    | Feedback lead time constant               | 0.0           |
$T_\mathrm{F2}$   | [s]       | `Tf2`    | Feedback lag time constant                | 0.0           |
$I_\mathrm{fb}$   | [integer] | `Fbf`    | Rate feedback signal flag                 | 1             | 0: regulator output, 1: exciter field current, 2: field voltage
$K_\mathrm{IP}$   | [p.u.]    | `Kip`    | Field-current regulator proportional gain | 1.0           |
$K_\mathrm{II}$   | [p.u./s]  | `Kii`    | Field-current regulator integral gain     | 0.0           |
$T_P$             | [s]       | `Tp`     | Field-current bridge time constant        | 0.0           |
$V_F^{\max}$      | [p.u.]    | `VfMax`  | Maximum exciter field current             | 47.0          |
$V_F^{\min}$      | [p.u.]    | `VfMin`  | Minimum exciter field current             | -20.0         |
$K_H$             | [p.u.]    | `Kh`     | Field-voltage controller feedback gain    | 0.0           |
$K_E$             | [p.u.]    | `Ke`     | Exciter field proportional constant       | 1.0           |
$T_E$             | [s]       | `Te`     | Exciter field time constant               | 1.2           |
$K_C$             | [p.u.]    | `Kc`     | Rectifier regulation factor               | 0.05          |
$K_D$             | [p.u.]    | `Kd`     | Exciter regulation factor                 | 2.0           |
$E_1$             | [p.u.]    | `E1`     | Exciter flux at knee of curve             | 3.0           |
$S_E(E_1)$        | [p.u.]    | `SE1`    | Saturation factor at E1                   | 0.0001        |
$E_2$             | [p.u.]    | `E2`     | Maximum exciter flux                      | 4.0           |
$S_E(E_2)$        | [p.u.]    | `SE2`    | Saturation factor at E2                   | 0.001         |
$N_\mathrm{VPHZ}$ | [p.u.]    | `Nvphz`  | Pickup speed of V/Hz limiter              | 0.0           | Not modeled
$K_\mathrm{VPHZ}$ | [p.u.]    | `Kvphz`  | V/Hz limiter gain                         | 0.0           | Not modeled
$s_\mathrm{lim}$  | [boolean] | `Flimf`  | Limit type flag                           | `false`       | true: limits scale with terminal voltage
$X_C$             | [p.u.]    | `Xc`     | Exciter compounding reactance             | 0.0           |
$V_C^{\max}$      | [p.u.]    | `VcMax`  | Maximum compounding voltage               | 0.0           |
$K_\mathrm{EFD}$  | [p.u.]    | `Kefd`   | Field-voltage feedback gain               | 0.0           |
$I_\mathrm{lim}$  | [integer] | `Limflg` | Limit flag                                | 0             | Not modeled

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
  V_I^{\max} &> 0 \\
  V_R^{\min} &< V_R^{\max} \\
  V_F^{\min} &< V_F^{\max} \\
  I_\mathrm{fb} &\in \{0, 1, 2\} \\
  K_\mathrm{VPHZ} &= 0 \\
  I_\mathrm{lim} &= 0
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

Name    | Port   | Init    | Description
--------|--------|---------|----------------------------------------------
`bus`   | Bus    | Known   | Terminal bus voltage
`speed` | Input  | Known   | Machine speed deviation
`ir`    | Input  | Known   | Machine terminal current, real component
`ii`    | Input  | Known   | Machine terminal current, imaginary component
`ifd`   | Input  | Known   | Machine field current
`vref`  | Input  | Unknown | Voltage-control reference
`vs`    | Input  | Known   | Stabilizer input signal
`vuel`  | Input  | Known   | Under-excitation limiter input
`voel`  | Input  | Known   | Over-excitation limiter input
`efd`   | Output | Known   | Field-voltage output; required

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
$e_V$           | [p.u.] | Limited voltage error               |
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
$\omega$         | [p.u.] | Machine speed deviation                       | Signal port `speed`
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
  k_\mathrm{lim} &= 1 + s_\mathrm{lim}(E_C - 1) \\
  u_V &= K_\mathrm{VP} e_V + x_V \\
  V_\mathrm{L1} &= \text{leadlag}(u_V, x_1; T_\mathrm{C1}, T_\mathrm{B1}) \\
  V_\mathrm{L2} &= \text{leadlag}(V_\mathrm{L1}, x_2; T_\mathrm{C2}, T_\mathrm{B2}) \\
  e_I &= V_R + K_\mathrm{EFD} E_\mathrm{fd} - K_H I_\mathrm{FE} \\
  V_\mathrm{FB} &= s_{\mathrm{fb},0} V_R + s_{\mathrm{fb},1} I_\mathrm{FE} + s_{\mathrm{fb},2} E_\mathrm{fd} \\
  V_\mathrm{FL} &= \text{leadlag}(V_\mathrm{FB}, x_\mathrm{FL}; T_\mathrm{F1}, T_\mathrm{F2}) \\
  V_F &= \dfrac{K_F}{T_F}(V_\mathrm{FL} - x_F) \\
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
  0 &= -\dot{x}_P + \text{antiwindup}\left(x_P, \dfrac{1}{T_P}(K_\mathrm{IP} e_I + x_I - x_P);\, k_\mathrm{lim} V_F^{\min}, k_\mathrm{lim} V_F^{\max}\right) \\
  0 &= -\dot{x}_I + K_\mathrm{II} e_I \\
  0 &= -\dot{x}_A + \text{antiwindup}\left(x_A, \dfrac{1}{T_A}(V_\mathrm{L2} - x_A);\, k_\mathrm{lim} V_R^{\min}, k_\mathrm{lim} V_R^{\max}\right) \\
  0 &= -\dot{x}_V + K_\mathrm{VI} e_V \\
  0 &= -\dot{x}_1 + \dfrac{1}{T_\mathrm{B1}}(u_V - x_1) \\
  0 &= -\dot{x}_2 + \dfrac{1}{T_\mathrm{B2}}(V_\mathrm{L1} - x_2) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_F}(V_\mathrm{FL} - x_F) \\
  0 &= -\dot{x}_\mathrm{FL} + \dfrac{1}{T_\mathrm{F2}}(V_\mathrm{FB} - x_\mathrm{FL})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + \text{clamp}(V_\mathrm{ref} + V_S + s_\mathrm{uel} V_\mathrm{uel} + s_\mathrm{oel} V_\mathrm{oel} - V_C - V_F;\, -V_I^{\max}, V_I^{\max}) \\
  0 &= -V_R + \text{clamp}(x_A;\, k_\mathrm{lim} V_R^{\min}, k_\mathrm{lim} V_R^{\max}) \\
  0 &= -V_P + \text{clamp}(x_P;\, k_\mathrm{lim} V_F^{\min}, k_\mathrm{lim} V_F^{\max}) \\
  0 &= -I_\mathrm{FE} + K_E V_E + S_B\,\text{qramp}(V_E - S_A) + K_D I_\mathrm{fd} \\
  0 &= -\dfrac{E_\mathrm{fd}}{1 + \omega} + V_E f\!\left(\dfrac{K_C I_\mathrm{fd}}{V_E}\right)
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
  \omega &\leftarrow \text{machine speed deviation or 0} \\
  I_r &\leftarrow \text{machine terminal current, real component or 0} \\
  I_i &\leftarrow \text{machine terminal current, imaginary component or 0} \\
  I_\mathrm{fd} &\leftarrow \text{machine field current or 0} \\
  V_S &\leftarrow \text{stabilizer input signal or 0} \\
  V_\mathrm{uel} &\leftarrow \text{under-excitation limiter input} \\
  V_\mathrm{oel} &\leftarrow \text{over-excitation limiter input}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  V_\mathrm{rect} &\leftarrow \dfrac{E_\mathrm{fd}}{1 + \omega} \\
  V_E &\leftarrow \text{root of } V_\mathrm{rect} = V_E f\!\left(\dfrac{K_C I_\mathrm{fd}}{V_E}\right) \\
  I_\mathrm{FE} &\leftarrow K_E V_E + S_B\,\text{qramp}(V_E - S_A) + K_D I_\mathrm{fd} \\
  I_T &\leftarrow \sqrt{(k_\mathrm{base} I_r)^2 + (k_\mathrm{base} I_i)^2 + 1 - s_\mathrm{c}} \\
  V_P &\leftarrow I_\mathrm{FE} - s_\mathrm{c}\,\text{min}(X_C I_T, V_C^{\max}) \\
  k_\mathrm{lim} &\leftarrow 1 + s_\mathrm{lim}(E_C - 1) \\
  x_P &\leftarrow \text{clamp}^{-1}(V_P;\, k_\mathrm{lim} V_F^{\min}, k_\mathrm{lim} V_F^{\max}) \\
  e_I &\leftarrow \begin{cases} 0 & K_\mathrm{II} \ne 0 \\ \dfrac{x_P}{K_\mathrm{IP}} & K_\mathrm{II} = 0 \end{cases} \\
  x_I &\leftarrow x_P - K_\mathrm{IP} e_I \\
  V_R &\leftarrow e_I - K_\mathrm{EFD} E_\mathrm{fd} + K_H I_\mathrm{FE} \\
  x_A &\leftarrow \text{clamp}^{-1}(V_R;\, k_\mathrm{lim} V_R^{\min}, k_\mathrm{lim} V_R^{\max}) \\
  x_1, x_2 &\leftarrow x_A \\
  e_V &\leftarrow \begin{cases} 0 & K_\mathrm{VI} \ne 0 \\ \dfrac{x_A}{K_\mathrm{VP}} & K_\mathrm{VI} = 0 \end{cases} \\
  x_V &\leftarrow x_A - K_\mathrm{VP} e_V \\
  x_\mathrm{FL} &\leftarrow s_{\mathrm{fb},0} V_R + s_{\mathrm{fb},1} I_\mathrm{FE} + s_{\mathrm{fb},2} E_\mathrm{fd} \\
  x_F &\leftarrow x_\mathrm{FL} \\
  V_C &\leftarrow E_C
\end{aligned}
```

Initialization rejects nonpositive $V_\mathrm{rect}$, negative $I_\mathrm{fd}$,
zero terminal current with nonzero $X_C$, and $V_P$, $V_R$, or $e_V$ outside
its limits.

### Output Initialization

```math
\begin{aligned}
  V_\mathrm{ref} &\leftarrow \text{clamp}^{-1}(e_V;\, -V_I^{\max}, V_I^{\max}) + V_C - V_S - V_\mathrm{uel} - V_\mathrm{oel}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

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
