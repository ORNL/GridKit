# EXAC3

EXAC3 is the IEEE type AC3 excitation-system model with a self-excited
alternator, an uncontrolled rectifier, a minimum field-voltage limiter, and a
field-current limit.

## Notes

- The upper limit of the alternator voltage is the exciter field-current limit,
  so it acts on $V_\mathrm{FE}$; $\text{awfe}$ is defined in [Appendix
  B](#appendix-b-alternator-voltage-limits). It blocks motion beyond a limit;
  it does not bring $V_E$ back when $I_\mathrm{fd}$ moves the limit past it.
- PSS/E data correspond to `Vfemax` 9999 and `Spdmlt` false, PSLF data to
  `Spdmlt` true.

## Block Diagram

![EXAC3 exciter block diagram](../../../../../docs/Figures/PhasorDynamics/EXAC3/diagram.png)

Figure 1: EXAC3 exciter model. Figure courtesy of the
[PowerWorld EXAC3 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20EXAC3.htm).

## Model Parameters

Symbol                 | Units     | JSON     | Description                              | Typical Value | Note
-----------------------|-----------|----------|------------------------------------------|---------------|-----
$T_R$                  | [s]       | `Tr`     | Voltage transducer time constant         | 0.0           |
$T_B$                  | [s]       | `Tb`     | Lead-lag denominator time constant       | 0.0           |
$T_C$                  | [s]       | `Tc`     | Lead-lag numerator time constant         | 0.0           |
$K_A$                  | [p.u.]    | `Ka`     | Voltage-regulator gain                   | 45.62         |
$T_A$                  | [s]       | `Ta`     | Voltage-regulator time constant          | 0.013         |
$V_A^{\max}$           | [p.u.]    | `VaMax`  | Maximum voltage-regulator output         | 1.0           |
$V_A^{\min}$           | [p.u.]    | `VaMin`  | Minimum voltage-regulator output         | -0.95         |
$T_E$                  | [s]       | `Te`     | Exciter time constant                    | 1.17          |
$K_\mathrm{LV}$        | [p.u.]    | `Klv`    | Minimum field-voltage limiter gain       | 0.194         |
$K_R$                  | [p.u.]    | `Kr`     | Field-voltage feedback gain              | 3.77          |
$K_F$                  | [p.u.]    | `Kf`     | Rate feedback gain below the break level | 0.143         |
$T_F$                  | [s]       | `Tf`     | Rate feedback time constant              | 1.0           |
$K_N$                  | [p.u.]    | `Kn`     | Rate feedback gain above the break level | 0.05          |
$E_\mathrm{fdn}$       | [p.u.]    | `Efdn`   | Rate feedback break level                | 2.36          |
$K_C$                  | [p.u.]    | `Kc`     | Rectifier loading factor                 | 0.104         |
$K_D$                  | [p.u.]    | `Kd`     | Demagnetizing factor                     | 0.499         |
$K_E$                  | [p.u.]    | `Ke`     | Exciter field resistance constant        | 1.0           |
$V_\mathrm{LV}$        | [p.u.]    | `Vlv`    | Minimum field voltage                    | 0.79          |
$E_1$                  | [p.u.]    | `E1`     | First saturation voltage point           | 6.24          |
$S_E(E_1)$             | [p.u.]    | `SE1`    | Saturation coefficient at E1             | 1.143         |
$E_2$                  | [p.u.]    | `E2`     | Second saturation voltage point          | 4.68          |
$S_E(E_2)$             | [p.u.]    | `SE2`    | Saturation coefficient at E2             | 0.1           |
$V_\mathrm{FE}^{\max}$ | [p.u.]    | `Vfemax` | Maximum exciter field-current feedback   | 16.0          |
$s_\mathrm{spd}$       | [boolean] | `Spdmlt` | Speed-multiplier flag                    | `false`       |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_B, T_A, T_E, T_F\} \\
  T_C, K_\mathrm{LV}, K_C &\ge 0 \\
  s_\mathrm{spd} &\in \{0, 1\} \\
  K_A &> 0 \\
  K_R &> 0 \\
  V_A^{\min} &< V_A^{\max} \\
  V_\mathrm{FE}^{\max} &> 0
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
$V_A$           | [p.u.] | Voltage-regulator output              | State 3 in Fig. 1
$x_\mathrm{LL}$ | [p.u.] | Lead-lag state                        | State 4 in Fig. 1
$x_F$           | [p.u.] | Rate feedback state                   | State 5 in Fig. 1

#### Algebraic

Symbol            | Units  | Description                    | Note
------------------|--------|--------------------------------|------------------------
$e_V$             | [p.u.] | Voltage error                  |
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

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`leadlag`](../../../../CommonMath.md#lead-lag), [`max`](../../../../CommonMath.md#maximum), [`qramp`](../../../../CommonMath.md#quadratic-ramp), [`ramp`](../../../../CommonMath.md#ramp).

The rectifier loading curve $f(I_N)$ is defined in
[Appendix A](#appendix-a-rectifier-loading).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_\mathrm{LL} &= \text{leadlag}(e_V, x_\mathrm{LL}; T_C, T_B) \\
  V_\mathrm{HV} &= \text{max}\left(K_A V_\mathrm{LL}, K_A K_\mathrm{LV}(V_\mathrm{LV} - E_\mathrm{fd})\right) \\
  V_N &= K_F E_\mathrm{fd} + (K_N - K_F)\,\text{ramp}(E_\mathrm{fd} - E_\mathrm{fdn}) \\
  V_F &= \dfrac{1}{T_F}(V_N - x_F)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_E + \text{awfe}\left(V_E, V_\mathrm{FE}, \dfrac{1}{T_E}(V_R - V_\mathrm{FE});\, 0, V_\mathrm{FE}^{\max}\right) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{V}_A + \text{antiwindup}\left(V_A, \dfrac{1}{T_A}(V_\mathrm{HV} - V_A);\, V_A^{\min}, V_A^{\max}\right) \\
  0 &= -\dot{x}_\mathrm{LL} + \dfrac{1}{T_B}(e_V - x_\mathrm{LL}) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_F}(V_N - x_F)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + V_\mathrm{ref} + V_S + s_\mathrm{uel} V_\mathrm{uel} + s_\mathrm{oel} V_\mathrm{oel} - V_C - V_F \\
  0 &= -V_R + K_R E_\mathrm{fd} V_A \\
  0 &= -V_\mathrm{FE} + K_E V_E + S_B\,\text{qramp}(V_E - S_A) + K_D I_\mathrm{fd} \\
  0 &= -V_\mathrm{rect} + V_E f\!\left(\dfrac{K_C I_\mathrm{fd}}{V_E}\right) \\
  0 &= -E_\mathrm{fd} + (1 + s_\mathrm{spd}\omega)V_\mathrm{rect}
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
  V_N &\leftarrow K_F E_\mathrm{fd} + (K_N - K_F)\,\text{ramp}(E_\mathrm{fd} - E_\mathrm{fdn}) \\
  x_F &\leftarrow V_N \\
  V_F &\leftarrow 0 \\
  e_V &\leftarrow V_\mathrm{ref} + V_S + s_\mathrm{uel} V_\mathrm{uel} + s_\mathrm{oel} V_\mathrm{oel} - V_C - V_F \\
  x_\mathrm{LL} &\leftarrow e_V \\
  V_\mathrm{LL} &\leftarrow x_\mathrm{LL} \\
  V_\mathrm{HV} &\leftarrow \text{max}\left(K_A V_\mathrm{LL}, K_A K_\mathrm{LV}(V_\mathrm{LV} - E_\mathrm{fd})\right) \\
  V_A &\leftarrow \min\left(\max\left(V_\mathrm{HV}, V_A^{\min}\right), V_A^{\max}\right) \\
  V_R &\leftarrow K_R E_\mathrm{fd} V_A
\end{aligned}
```

A limited state starts within its limits.

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|----------------
`efd`   | [p.u.] | Field-voltage output                  | $E_\mathrm{fd}$
`ve`    | [p.u.] | Alternator voltage behind commutation | $V_E$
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

## Appendix B: Alternator Voltage Limits

```math
\begin{aligned}
  \text{awfe}(V_E, V_\mathrm{FE}, f;\, V_E^{\min}, V_\mathrm{FE}^{\max}) =
    \begin{cases}
      \text{max}(f, 0) & V_E \le V_E^{\min} \\
      \text{min}(f, 0) & V_\mathrm{FE} \ge V_\mathrm{FE}^{\max} \\
      f & \text{otherwise}
    \end{cases}
\end{aligned}
```

The model evaluates the rule as
$\left[ab + (1 - b)\,\sigma(-f) + (1 - a)\,\sigma(f)\right] f$ with
$a = \text{above}(V_E; V_E^{\min})$, $b = \text{below}(V_\mathrm{FE}; V_\mathrm{FE}^{\max})$, and the
smooth [`above`](../../../../CommonMath.md#above),
[`below`](../../../../CommonMath.md#below), and
[$\sigma$](../../../../CommonMath.md#logistic-function).
