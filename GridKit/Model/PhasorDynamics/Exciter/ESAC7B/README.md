# ESAC7B

ESAC7B is the IEEE AC7B excitation-system model with a PID voltage regulator,
an inner PI regulator, an alternator, and an uncontrolled rectifier.

## Notes

- The rule $\text{awfe}$ is defined in [Appendix
  B](#appendix-b-alternator-voltage-limits).

## Block Diagram

![ESAC7B exciter block diagram](../../../../../docs/Figures/PhasorDynamics/ESAC7B/diagram.png)

Figure 1: ESAC7B exciter model. Figure courtesy of the
[PowerWorld ESAC7B model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20AC7B%20and%20ESAC7B.htm).

## Model Parameters

Symbol                  | Units     | JSON     | Description                                | Typical Value | Note
------------------------|-----------|----------|--------------------------------------------|---------------|-----
$T_R$                   | [s]       | `Tr`     | Voltage transducer time constant           | 0.0           |
$K_\mathrm{PR}$         | [p.u.]    | `Kpr`    | Voltage-regulator proportional gain        | 4.24          |
$K_\mathrm{IR}$         | [p.u./s]  | `Kir`    | Voltage-regulator integral gain            | 4.24          |
$K_\mathrm{DR}$         | [s]       | `Kdr`    | Voltage-regulator derivative gain          | 0.0           |
$T_\mathrm{DR}$         | [s]       | `Tdr`    | Voltage-regulator derivative time constant | 0.0           |
$V_\mathrm{PID}^{\max}$ | [p.u.]    | `Vrmax`  | Maximum voltage-regulator output           | 5.79          |
$V_\mathrm{PID}^{\min}$ | [p.u.]    | `Vrmin`  | Minimum voltage-regulator output           | -5.79         |
$K_\mathrm{PA}$         | [p.u.]    | `Kpa`    | Amplifier proportional gain                | 65.36         |
$K_\mathrm{IA}$         | [p.u./s]  | `Kia`    | Amplifier integral gain                    | 59.69         |
$V_A^{\max}$            | [p.u.]    | `VaMax`  | Maximum amplifier output                   | 1.0           |
$V_A^{\min}$            | [p.u.]    | `VaMin`  | Minimum amplifier output                   | -0.95         |
$K_P$                   | [p.u.]    | `Kp`     | Potential source gain                      | 4.96          |
$K_L$                   | [p.u.]    | `Kl`     | Exciter field-voltage lower-limit gain     | 10.0          |
$T_E$                   | [s]       | `Te`     | Exciter time constant                      | 1.1           |
$V_\mathrm{FE}^{\max}$  | [p.u.]    | `Vfemax` | Maximum exciter field-current feedback     | 6.9           |
$V_E^{\min}$            | [p.u.]    | `Vemin`  | Minimum alternator voltage                 | 0.0           |
$K_E$                   | [p.u.]    | `Ke`     | Exciter field resistance constant          | 1.0           |
$K_C$                   | [p.u.]    | `Kc`     | Rectifier loading factor                   | 0.18          |
$K_D$                   | [p.u.]    | `Kd`     | Demagnetizing factor                       | 0.02          |
$K_\mathrm{F1}$         | [p.u.]    | `KF1`    | Field-voltage feedback gain                | 0.212         |
$K_\mathrm{F2}$         | [p.u.]    | `KF2`    | Exciter field-current feedback gain        | 0.0           |
$K_\mathrm{F3}$         | [p.u.]    | `KF3`    | Rate feedback gain                         | 0.0           |
$T_F$                   | [s]       | `Tf`     | Rate feedback time constant                | 1.0           |
$E_1$                   | [p.u.]    | `E1`     | First saturation voltage point             | 6.3           |
$S_E(E_1)$              | [p.u.]    | `SE1`    | Saturation coefficient at E1               | 0.44          |
$E_2$                   | [p.u.]    | `E2`     | Second saturation voltage point            | 3.02          |
$S_E(E_2)$              | [p.u.]    | `SE2`    | Saturation coefficient at E2               | 0.075         |
$s_\mathrm{spd}$        | [boolean] | `Spdmlt` | Speed-multiplier flag                      | `false`       |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_\mathrm{DR}, T_E, T_F\} \\
  K_L, K_C &\ge 0 \\
  s_\mathrm{spd} &\in \{0, 1\} \\
  \lvert K_\mathrm{PR}\rvert + \lvert K_\mathrm{IR}\rvert &> 0 \\
  \lvert K_\mathrm{PA}\rvert + \lvert K_\mathrm{IA}\rvert &> 0 \\
  K_P &> 0 \\
  V_\mathrm{PID}^{\min} &< V_\mathrm{PID}^{\max} \\
  V_A^{\min} &< V_A^{\max}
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

Name    | Port   | Init    | Description
--------|--------|---------|-------------------------------
`bus`   | Bus    | Known   | Terminal bus voltage
`speed` | Input  | Known   | Machine speed deviation
`ifd`   | Input  | Known   | Machine field current
`vref`  | Input  | Unknown | Voltage-control reference
`vs`    | Input  | Known   | Stabilizer input signal
`vuel`  | Input  | Known   | Under-excitation limiter input
`voel`  | Input  | Known   | Over-excitation limiter input
`efd`   | Output | Known   | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description                           | Note
-------|--------|---------------------------------------|------------------
$V_E$  | [p.u.] | Alternator voltage behind commutation | State 1 in Fig. 1
$V_C$  | [p.u.] | Filtered terminal voltage             | State 2 in Fig. 1
$x_R$  | [p.u.] | Voltage-regulator integral state      | State 3 in Fig. 1
$x_D$  | [p.u.] | Voltage-regulator derivative state    | State 4 in Fig. 1
$x_A$  | [p.u.] | Amplifier integral state              | State 5 in Fig. 1
$x_F$  | [p.u.] | Rate feedback state                   | State 6 in Fig. 1

#### Algebraic

Symbol            | Units  | Description                    | Note
------------------|--------|--------------------------------|------------------------
$e_V$             | [p.u.] | Voltage error                  |
$V_\mathrm{PID}$  | [p.u.] | Voltage-regulator output       |
$e_A$             | [p.u.] | Amplifier error                |
$V_A$             | [p.u.] | Amplifier output               |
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

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`max`](../../../../CommonMath.md#maximum), [`qramp`](../../../../CommonMath.md#quadratic-ramp).

The rectifier loading curve $f(I_N)$ is defined in
[Appendix A](#appendix-a-rectifier-loading).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  u_\mathrm{PID} &= K_\mathrm{PR} e_V + x_R + \dfrac{K_\mathrm{DR}}{T_\mathrm{DR}}(e_V - x_D) \\
  u_A &= K_\mathrm{PA} e_A + x_A \\
  V_F &= \dfrac{K_\mathrm{F3}}{T_F}(V_\mathrm{FE} - x_F)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_E + \text{awfe}\left(V_E, V_\mathrm{FE}, \dfrac{1}{T_E}(V_R - V_\mathrm{FE});\, V_E^{\min}, V_\mathrm{FE}^{\max}\right) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{x}_R + \text{antiwindup}(u_\mathrm{PID}, K_\mathrm{IR} e_V;\, V_\mathrm{PID}^{\min}, V_\mathrm{PID}^{\max}) \\
  0 &= -\dot{x}_D + \dfrac{1}{T_\mathrm{DR}}(e_V - x_D) \\
  0 &= -\dot{x}_A + \text{antiwindup}(u_A, K_\mathrm{IA} e_A;\, V_A^{\min}, V_A^{\max}) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_F}(V_\mathrm{FE} - x_F)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + V_\mathrm{ref} + V_S + s_\mathrm{uel} V_\mathrm{uel} + s_\mathrm{oel} V_\mathrm{oel} - V_C - V_F \\
  0 &= -V_\mathrm{PID} + \text{clamp}(u_\mathrm{PID};\, V_\mathrm{PID}^{\min}, V_\mathrm{PID}^{\max}) \\
  0 &= -e_A + V_\mathrm{PID} - K_\mathrm{F1} E_\mathrm{fd} - K_\mathrm{F2} V_\mathrm{FE} \\
  0 &= -V_A + \text{clamp}(u_A;\, V_A^{\min}, V_A^{\max}) \\
  0 &= -V_R + \text{max}(K_P E_C V_A, -K_L V_\mathrm{FE}) \\
  0 &= -V_\mathrm{FE} + K_E V_E + S_B\,\text{qramp}(V_E - S_A) + K_D I_\mathrm{fd} \\
  0 &= -V_\mathrm{rect} + V_E f\!\left(\dfrac{K_C I_\mathrm{fd}}{V_E}\right) \\
  0 &= -E_\mathrm{fd} + (1 + s_\mathrm{spd}\omega) V_\mathrm{rect}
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
  V_\mathrm{rect} &\leftarrow \dfrac{E_\mathrm{fd}}{1 + s_\mathrm{spd}\omega} \\
  V_E &\leftarrow \text{root of } V_\mathrm{rect} = V_E f\!\left(\dfrac{K_C I_\mathrm{fd}}{V_E}\right) \\
  V_\mathrm{FE} &\leftarrow K_E V_E + S_B\,\text{qramp}(V_E - S_A) + K_D I_\mathrm{fd} \\
  V_R &\leftarrow V_\mathrm{FE} \\
  V_A &\leftarrow \dfrac{1}{K_P E_C} \times \text{gate input giving } V_R \\
  u_A &\leftarrow \text{clamp}^{-1}(V_A;\, V_A^{\min}, V_A^{\max}) \\
  e_A &\leftarrow \begin{cases} 0 & K_\mathrm{IA} \ne 0 \\ \dfrac{u_A}{K_\mathrm{PA}} & K_\mathrm{IA} = 0 \end{cases} \\
  x_A &\leftarrow u_A - K_\mathrm{PA} e_A \\
  V_\mathrm{PID} &\leftarrow e_A + K_\mathrm{F1} E_\mathrm{fd} + K_\mathrm{F2} V_\mathrm{FE} \\
  u_\mathrm{PID} &\leftarrow \text{clamp}^{-1}(V_\mathrm{PID};\, V_\mathrm{PID}^{\min}, V_\mathrm{PID}^{\max}) \\
  e_V &\leftarrow \begin{cases} 0 & K_\mathrm{IR} \ne 0 \\ \dfrac{u_\mathrm{PID}}{K_\mathrm{PR}} & K_\mathrm{IR} = 0 \end{cases} \\
  x_R &\leftarrow u_\mathrm{PID} - K_\mathrm{PR} e_V \\
  x_D &\leftarrow e_V \\
  x_F &\leftarrow V_\mathrm{FE} \\
  V_C &\leftarrow E_C
\end{aligned}
```

Initialization rejects nonpositive $V_\mathrm{rect}$, negative $I_\mathrm{fd}$,
and $V_E$, $V_\mathrm{FE}$, $V_R$, $V_A$, or $V_\mathrm{PID}$ outside its
limits.

### Output Initialization

```math
\begin{aligned}
  V_\mathrm{ref} &\leftarrow e_V + V_C - V_S - s_\mathrm{uel} V_\mathrm{uel} - s_\mathrm{oel} V_\mathrm{oel}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|----------------
`efd`   | [p.u.] | Field-voltage output                  | $E_\mathrm{fd}$
`ve`    | [p.u.] | Alternator voltage behind commutation | $V_E$
`va`    | [p.u.] | Amplifier output                      | $V_A$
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

The condition $V_\mathrm{FE} \ge V_\mathrm{FE}^{\max}$ is the upper limit
$V_E \ge \dfrac{V_\mathrm{FE}^{\max} - K_D I_\mathrm{fd}}{K_E + S_E(V_E)}$ of Fig. 1.
The model evaluates the rule as
$\left[ab + (1 - b)\,\sigma(-f) + (1 - a)\,\sigma(f)\right] f$ with
$a = \text{above}(V_E; V_E^{\min})$, $b = \text{below}(V_\mathrm{FE}; V_\mathrm{FE}^{\max})$, and the
smooth [`above`](../../../../CommonMath.md#above),
[`below`](../../../../CommonMath.md#below), and
[$\sigma$](../../../../CommonMath.md#logistic-function).
