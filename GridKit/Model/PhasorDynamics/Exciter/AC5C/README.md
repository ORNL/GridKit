# AC5C

AC5C is the IEEE 421.5-2016 simplified rotating-rectifier excitation-system
model with a brushless exciter, rate feedback from the regulator output, and
selectable limiter input locations.

## Notes

- The rule $\text{awfe}$ is defined in [Appendix
  B](#appendix-b-alternator-voltage-limits). It blocks motion beyond a limit;
  it does not bring $V_E$ back when $I_\mathrm{fd}$ moves the limit past it.
- `vscl` is the summation signal of the stator-current limiter; `vscluel` and
  `vscloel` are its take-over signals.
- The feedback lead $T_\mathrm{F3}$ is inactive when $T_\mathrm{F2}$ is at or
  below $\epsilon_T$.

## Block Diagram

![AC5C exciter block diagram](../../../../../docs/Figures/PhasorDynamics/AC5C/diagram.png)

Figure 1: AC5C exciter model. Figure courtesy of the
[PowerWorld AC5C model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20AC5C.htm).

## Model Parameters

Symbol                 | Units     | JSON     | Description                             | Typical Value | Note
-----------------------|-----------|----------|-----------------------------------------|---------------|---------------------------------------------
$I_\mathrm{oel}$       | [integer] | `OEL`    | Over-excitation limiter input location  | 1             | 0: ignored, 1: error sum, 2: low-value gate
$I_\mathrm{uel}$       | [integer] | `UEL`    | Under-excitation limiter input location | 1             | 0: ignored, 1: error sum, 2: high-value gate
$I_\mathrm{scl}$       | [integer] | `SCL`    | Stator-current limiter input location   | 1             | 0: ignored, 1: error sum, 2: gates
$T_R$                  | [s]       | `Tr`     | Voltage transducer time constant        | 0.0           |
$K_A$                  | [p.u.]    | `Ka`     | Voltage-regulator gain                  | 400.0         |
$T_A$                  | [s]       | `Ta`     | Voltage-regulator time constant         | 0.02          |
$V_A^{\max}$           | [p.u.]    | `VaMax`  | Maximum voltage-regulator output        | 7.3           |
$V_A^{\min}$           | [p.u.]    | `VaMin`  | Minimum voltage-regulator output        | -7.3          |
$K_E$                  | [p.u.]    | `Ke`     | Exciter field resistance constant       | 1.0           |
$T_E$                  | [s]       | `Te`     | Exciter time constant                   | 0.8           |
$K_F$                  | [p.u.]    | `Kf`     | Rate feedback gain                      | 0.03          |
$T_\mathrm{F1}$        | [s]       | `Tf1`    | Rate feedback washout time constant     | 1.0           |
$T_\mathrm{F2}$        | [s]       | `Tf2`    | Rate feedback lag time constant         | 0.0           |
$T_\mathrm{F3}$        | [s]       | `Tf3`    | Rate feedback lead time constant        | 0.0           |
$E_1$                  | [p.u.]    | `E1`     | First saturation voltage point          | 5.6           |
$S_E(E_1)$             | [p.u.]    | `SE1`    | Saturation coefficient at E1            | 0.86          |
$E_2$                  | [p.u.]    | `E2`     | Second saturation voltage point         | 4.2           |
$S_E(E_2)$             | [p.u.]    | `SE2`    | Saturation coefficient at E2            | 0.5           |
$K_C$                  | [p.u.]    | `Kc`     | Rectifier loading factor                | 0.0           |
$K_D$                  | [p.u.]    | `Kd`     | Demagnetizing factor                    | 0.0           |
$V_\mathrm{FE}^{\max}$ | [p.u.]    | `Vfemax` | Maximum exciter field-current feedback  | 8.0           |
$V_E^{\min}$           | [p.u.]    | `Vemin`  | Minimum alternator voltage              | 0.0           |
$s_\mathrm{spd}$       | [boolean] | `Spdmlt` | Speed-multiplier flag                   | `false`       |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_A, T_E, T_\mathrm{F1}, T_\mathrm{F2}\} \\
  T_\mathrm{F3}, K_C &\ge 0 \\
  s_\mathrm{spd} &\in \{0, 1\} \\
  K_A &> 0 \\
  V_A^{\min} &< V_A^{\max} \\
  I_\mathrm{oel} &\in \{0, 1, 2\} \\
  I_\mathrm{uel} &\in \{0, 1, 2\} \\
  I_\mathrm{scl} &\in \{0, 1, 2\}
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
  s_{\mathrm{uel},k} &= \begin{cases} 1 & I_\mathrm{uel} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2\} \\
  s_{\mathrm{oel},k} &= \begin{cases} 1 & I_\mathrm{oel} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2\} \\
  s_{\mathrm{scl},k} &= \begin{cases} 1 & I_\mathrm{scl} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2\} \\
  T_\mathrm{lead} &= \begin{cases} T_\mathrm{F3} & T_\mathrm{F2} > \epsilon_T \\
  0 & \text{otherwise} \end{cases} \\
  s_\mathrm{uel} &= \begin{cases} 1 & \text{signal \texttt{vuel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  s_\mathrm{oel} &= \begin{cases} 1 & \text{signal \texttt{voel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  s_\mathrm{sclu} &= \begin{cases} 1 & \text{signal \texttt{vscluel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  s_\mathrm{sclo} &= \begin{cases} 1 & \text{signal \texttt{vscloel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  C &= \sqrt{\dfrac{E_2 S_E(E_2)}{E_1 S_E(E_1)}} \\
  S_A &= \dfrac{C E_1 - E_2}{C - 1} \\
  S_B &= \dfrac{E_1 S_E(E_1)}{(E_1 - S_A)^2}
\end{aligned}
```

A zero saturation value at one point places $S_A$ at that point.

## Model Ports

Name      | Port   | Init  | Description
----------|--------|-------|---------------------------------------------------
`bus`     | Bus    | Known | Terminal bus voltage
`speed`   | Input  | Known | Machine speed deviation
`ifd`     | Input  | Known | Machine field current
`vref`    | Input  | Known | Voltage-control reference
`vs`      | Input  | Known | Stabilizer input signal
`vuel`    | Input  | Known | Under-excitation limiter input
`voel`    | Input  | Known | Over-excitation limiter input
`vscl`    | Input  | Known | Stator-current limiter summation input
`vscluel` | Input  | Known | Stator-current limiter under-excitation gate input
`vscloel` | Input  | Known | Stator-current limiter over-excitation gate input
`efd`     | Output | Known | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description                           | Note
----------------|--------|---------------------------------------|------------------
$V_E$           | [p.u.] | Alternator voltage behind commutation | State 1 in Fig. 1
$V_C$           | [p.u.] | Filtered terminal voltage             | State 2 in Fig. 1
$V_A$           | [p.u.] | Voltage-regulator output              | State 3 in Fig. 1
$x_\mathrm{F2}$ | [p.u.] | Rate feedback lead-lag state          | State 4 in Fig. 1
$x_\mathrm{F1}$ | [p.u.] | Rate feedback washout state           | State 5 in Fig. 1

#### Algebraic

Symbol            | Units  | Description                    | Note
------------------|--------|--------------------------------|------------------------
$e_V$             | [p.u.] | Voltage error                  |
$V_\mathrm{HV}$   | [p.u.] | High-value gate output         |
$E_\mathrm{FE}$   | [p.u.] | Exciter field voltage          |
$V_\mathrm{FE}$   | [p.u.] | Exciter field-current feedback |
$V_\mathrm{rect}$ | [p.u.] | Rectifier output voltage       |
$E_\mathrm{fd}$   | [p.u.] | Field voltage                  | Published through `efd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol            | Units  | Description                                        | Note
------------------|--------|----------------------------------------------------|----------------------
$V_r$             | [p.u.] | Terminal voltage, real component                   | Bus input
$V_i$             | [p.u.] | Terminal voltage, imaginary component              | Bus input
$\omega$          | [p.u.] | Machine speed deviation                            | Signal port `speed`
$I_\mathrm{fd}$   | [p.u.] | Machine field current                              | Signal port `ifd`
$V_\mathrm{ref}$  | [p.u.] | Voltage-control reference                          | Signal port `vref`
$V_S$             | [p.u.] | Stabilizer input signal                            | Signal port `vs`
$V_\mathrm{uel}$  | [p.u.] | Under-excitation limiter input                     | Signal port `vuel`
$V_\mathrm{oel}$  | [p.u.] | Over-excitation limiter input                      | Signal port `voel`
$V_\mathrm{scl}$  | [p.u.] | Stator-current limiter summation input             | Signal port `vscl`
$V_\mathrm{sclu}$ | [p.u.] | Stator-current limiter under-excitation gate input | Signal port `vscluel`
$V_\mathrm{sclo}$ | [p.u.] | Stator-current limiter over-excitation gate input  | Signal port `vscloel`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`leadlag`](../../../../CommonMath.md#lead-lag), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum), [`qramp`](../../../../CommonMath.md#quadratic-ramp).

The rectifier loading curve $f(I_N)$ is defined in
[Appendix A](#appendix-a-rectifier-loading).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_\mathrm{HG} &= V_A + s_\mathrm{uel} s_{\mathrm{uel},2}\left[\text{max}(V_A, V_\mathrm{uel}) - V_A\right] \\
  V_\mathrm{LG} &= V_\mathrm{HV} + s_\mathrm{oel} s_{\mathrm{oel},2}\left[\text{min}(V_\mathrm{HV}, V_\mathrm{oel}) - V_\mathrm{HV}\right] \\
  V_\mathrm{LV} &= V_\mathrm{LG} + s_\mathrm{sclo} s_{\mathrm{scl},2}\left[\text{min}(V_\mathrm{LG}, V_\mathrm{sclo}) - V_\mathrm{LG}\right] \\
  V_W &= \text{leadlag}(V_A, x_\mathrm{F2}; T_\mathrm{lead}, T_\mathrm{F2}) \\
  V_F &= \dfrac{K_F}{T_\mathrm{F1}}(V_W - x_\mathrm{F1})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_E + \text{awfe}\left(V_E, V_\mathrm{FE}, \dfrac{1}{T_E}(E_\mathrm{FE} - V_\mathrm{FE});\, V_E^{\min}, V_\mathrm{FE}^{\max}\right) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{V}_A + \text{antiwindup}\left(V_A, \dfrac{1}{T_A}(K_A e_V - V_A);\, V_A^{\min}, V_A^{\max}\right) \\
  0 &= -\dot{x}_\mathrm{F2} + \dfrac{1}{T_\mathrm{F2}}(V_A - x_\mathrm{F2}) \\
  0 &= -\dot{x}_\mathrm{F1} + \dfrac{1}{T_\mathrm{F1}}(V_W - x_\mathrm{F1})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + V_\mathrm{ref} + V_S + s_{\mathrm{uel},1} V_\mathrm{uel} + s_{\mathrm{oel},1} V_\mathrm{oel} + s_{\mathrm{scl},1} V_\mathrm{scl} - V_C - V_F \\
  0 &= -V_\mathrm{HV} + V_\mathrm{HG} + s_\mathrm{sclu} s_{\mathrm{scl},2}\left[\text{max}(V_\mathrm{HG}, V_\mathrm{sclu}) - V_\mathrm{HG}\right] \\
  0 &= -E_\mathrm{FE} + V_\mathrm{LV} \\
  0 &= -V_\mathrm{FE} + K_E V_E + S_B\,\text{qramp}(V_E - S_A) + K_D I_\mathrm{fd} \\
  0 &= -V_\mathrm{rect} + V_E f\!\left(\dfrac{K_C I_\mathrm{fd}}{V_E}\right) \\
  0 &= -E_\mathrm{fd} + (1 + s_\mathrm{spd}\omega) V_\mathrm{rect}
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol            | Units  | JSON      | Description                                        | Default
------------------|--------|-----------|----------------------------------------------------|--------
$E_\mathrm{fd}$   | [p.u.] | `efd`     | Field-voltage output                               |
$\omega$          | [p.u.] | `speed`   | Machine speed deviation                            | 0.0
$I_\mathrm{fd}$   | [p.u.] | `ifd`     | Machine field current                              | 0.0
$V_S$             | [p.u.] | `vs`      | Stabilizer input signal                            | 0.0
$V_\mathrm{uel}$  | [p.u.] | `vuel`    | Under-excitation limiter input                     | 0.0
$V_\mathrm{oel}$  | [p.u.] | `voel`    | Over-excitation limiter input                      | 0.0
$V_\mathrm{scl}$  | [p.u.] | `vscl`    | Stator-current limiter summation input             | 0.0
$V_\mathrm{sclu}$ | [p.u.] | `vscluel` | Stator-current limiter under-excitation gate input | 0.0
$V_\mathrm{sclo}$ | [p.u.] | `vscloel` | Stator-current limiter over-excitation gate input  | 0.0
$V_\mathrm{ref}$  | [p.u.] | `vref`    | Voltage-control reference                          | 0.0
$V_E$             | [p.u.] | `ve`      | Alternator voltage behind commutation              |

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
  E_\mathrm{FE} &\leftarrow V_\mathrm{FE} \\
  V_\mathrm{HV} &\leftarrow E_\mathrm{FE} \\
  V_A &\leftarrow V_\mathrm{HV} \\
  x_\mathrm{F2} &\leftarrow V_A \\
  V_W &\leftarrow x_\mathrm{F2} \\
  x_\mathrm{F1} &\leftarrow V_W \\
  V_F &\leftarrow 0 \\
  e_V &\leftarrow V_\mathrm{ref} + V_S + s_{\mathrm{uel},1} V_\mathrm{uel} + s_{\mathrm{oel},1} V_\mathrm{oel} + s_{\mathrm{scl},1} V_\mathrm{scl} - V_C - V_F
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|----------------
`efd`   | [p.u.] | Field-voltage output                  | $E_\mathrm{fd}$
`ve`    | [p.u.] | Alternator voltage behind commutation | $V_E$
`efe`   | [p.u.] | Exciter field voltage                 | $E_\mathrm{FE}$
`vfe`   | [p.u.] | Exciter field-current feedback        | $V_\mathrm{FE}$
`va`    | [p.u.] | Voltage-regulator output              | $V_A$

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
