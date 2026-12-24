# AC3C

AC3C is the IEEE 421.5-2016 excitation-system model with a self-excited
alternator, an uncontrolled rectifier, a PID voltage regulator, a field-current
limit, and selectable limiter input locations.

## Notes

- The rule $\text{awfe}$ is defined in [Appendix
  B](#appendix-b-alternator-voltage-limits). It blocks motion beyond a limit;
  it does not bring $V_E$ back when $I_\mathrm{fd}$ moves the limit past it.
- `vscl` is the summation signal of the stator-current limiter; `vscluel` and
  `vscloel` are its take-over signals.
- $K_\mathrm{PR} = 1$, $K_\mathrm{IR} = K_\mathrm{DR} = 0$ and open PID limits
  give the ESAC3A regulator.

## Block Diagram

![AC3C exciter block diagram](../../../../../docs/Figures/PhasorDynamics/AC3C/diagram.png)

Figure 1: AC3C exciter model. Figure courtesy of the
[PowerWorld AC3C model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20AC3C.htm).

## Model Parameters

Symbol                  | Units     | JSON      | Description                                | Typical Value | Note
------------------------|-----------|-----------|--------------------------------------------|---------------|---------------------------------------------
$I_\mathrm{oel}$        | [integer] | `OEL`     | Over-excitation limiter input location     | 1             | 0: ignored, 1: error sum, 2: low-value gate
$I_\mathrm{uel}$        | [integer] | `UEL`     | Under-excitation limiter input location    | 1             | 0: ignored, 1: error sum, 2: high-value gate
$I_\mathrm{scl}$        | [integer] | `SCL`     | Stator-current limiter input location      | 1             | 0: ignored, 1: error sum, 2: gates
$T_R$                   | [s]       | `Tr`      | Voltage transducer time constant           | 0.0           |
$T_B$                   | [s]       | `Tb`      | Lead-lag denominator time constant         | 1.0           |
$T_C$                   | [s]       | `Tc`      | Lead-lag numerator time constant           | 1.0           |
$K_A$                   | [p.u.]    | `Ka`      | Voltage-regulator gain                     | 45.62         |
$T_A$                   | [s]       | `Ta`      | Voltage-regulator time constant            | 0.013         |
$V_A^{\max}$            | [p.u.]    | `VaMax`   | Maximum voltage-regulator output           | 1.0           |
$V_A^{\min}$            | [p.u.]    | `VaMin`   | Minimum voltage-regulator output           | -0.95         |
$T_E$                   | [s]       | `Te`      | Exciter time constant                      | 1.17          |
$V_E^{\min}$            | [p.u.]    | `Vemin`   | Minimum alternator voltage                 | 0.1           |
$K_R$                   | [p.u.]    | `Kr`      | Field-voltage feedback gain                | 3.77          |
$K_F$                   | [p.u.]    | `Kf`      | Rate feedback gain below the break level   | 0.143         |
$T_F$                   | [s]       | `Tf`      | Rate feedback time constant                | 1.0           |
$K_N$                   | [p.u.]    | `Kn`      | Rate feedback gain above the break level   | 0.05          |
$E_\mathrm{fdn}$        | [p.u.]    | `Efdn`    | Rate feedback break level                  | 2.36          |
$K_C$                   | [p.u.]    | `Kc`      | Rectifier loading factor                   | 0.104         |
$K_D$                   | [p.u.]    | `Kd`      | Demagnetizing factor                       | 0.499         |
$K_E$                   | [p.u.]    | `Ke`      | Exciter field resistance constant          | 1.0           |
$V_\mathrm{FE}^{\max}$  | [p.u.]    | `Vfemax`  | Maximum exciter field-current feedback     | 16.0          |
$E_1$                   | [p.u.]    | `E1`      | First saturation voltage point             | 6.24          |
$S_E(E_1)$              | [p.u.]    | `SE1`     | Saturation coefficient at E1               | 1.143         |
$E_2$                   | [p.u.]    | `E2`      | Second saturation voltage point            | 4.68          |
$S_E(E_2)$              | [p.u.]    | `SE2`     | Saturation coefficient at E2               | 0.1           |
$K_\mathrm{PR}$         | [p.u.]    | `Kpr`     | Voltage-regulator proportional gain        | 1.0           |
$K_\mathrm{IR}$         | [p.u./s]  | `Kir`     | Voltage-regulator integral gain            | 0.0           |
$K_\mathrm{DR}$         | [s]       | `Kdr`     | Voltage-regulator derivative gain          | 0.0           |
$T_\mathrm{DR}$         | [s]       | `Tdr`     | Voltage-regulator derivative time constant | 0.1           |
$V_\mathrm{PID}^{\max}$ | [p.u.]    | `Vpidmax` | Maximum PID regulator output               | 1.0           |
$V_\mathrm{PID}^{\min}$ | [p.u.]    | `Vpidmin` | Minimum PID regulator output               | -1.0          |
$s_\mathrm{spd}$        | [boolean] | `Spdmlt`  | Speed-multiplier flag                      | `false`       |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_B, T_A, T_E, T_F, T_\mathrm{DR}\} \\
  T_C, K_C &\ge 0 \\
  s_\mathrm{spd} &\in \{0, 1\} \\
  K_A &> 0 \\
  K_R &> 0 \\
  \lvert K_\mathrm{PR}\rvert + \lvert K_\mathrm{IR}\rvert &> 0 \\
  V_A^{\min} &< V_A^{\max} \\
  V_\mathrm{PID}^{\min} &< V_\mathrm{PID}^{\max} \\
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

Name      | Port   | Init    | Description
----------|--------|---------|---------------------------------------------------
`bus`     | Bus    | Known   | Terminal bus voltage
`speed`   | Input  | Known   | Machine speed deviation
`ifd`     | Input  | Known   | Machine field current
`vref`    | Input  | Unknown | Voltage-control reference
`vs`      | Input  | Known   | Stabilizer input signal
`vuel`    | Input  | Known   | Under-excitation limiter input
`voel`    | Input  | Known   | Over-excitation limiter input
`vscl`    | Input  | Known   | Stator-current limiter summation input
`vscluel` | Input  | Known   | Stator-current limiter under-excitation gate input
`vscloel` | Input  | Known   | Stator-current limiter over-excitation gate input
`efd`     | Output | Known   | Field-voltage output; required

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
$x_R$           | [p.u.] | PID regulator integral state          | State 6 in Fig. 1
$x_D$           | [p.u.] | PID regulator derivative state        | State 7 in Fig. 1

#### Algebraic

Symbol            | Units  | Description                    | Note
------------------|--------|--------------------------------|------------------------
$V_\mathrm{PID}$  | [p.u.] | PID regulator output           |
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

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum), [`qramp`](../../../../CommonMath.md#quadratic-ramp), [`ramp`](../../../../CommonMath.md#ramp).

The rectifier loading curve $f(I_N)$ is defined in
[Appendix A](#appendix-a-rectifier-loading).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  e_V &= V_\mathrm{ref} + V_S + s_{\mathrm{uel},1} V_\mathrm{uel} + s_{\mathrm{oel},1} V_\mathrm{oel} + s_{\mathrm{scl},1} V_\mathrm{scl} - V_C \\
  u_\mathrm{PID} &= K_\mathrm{PR} e_V + x_R + \dfrac{K_\mathrm{DR}}{T_\mathrm{DR}}(e_V - x_D) \\
  V_\mathrm{LL} &= \text{leadlag}(V_\mathrm{PID}, x_\mathrm{LL}; T_C, T_B) \\
  V_\mathrm{HG} &= V_\mathrm{LL} + s_\mathrm{uel} s_{\mathrm{uel},2}\left[\text{max}(V_\mathrm{LL}, V_\mathrm{uel}) - V_\mathrm{LL}\right] \\
  V_\mathrm{LG} &= V_\mathrm{HV} + s_\mathrm{oel} s_{\mathrm{oel},2}\left[\text{min}(V_\mathrm{HV}, V_\mathrm{oel}) - V_\mathrm{HV}\right] \\
  V_\mathrm{LV} &= V_\mathrm{LG} + s_\mathrm{sclo} s_{\mathrm{scl},2}\left[\text{min}(V_\mathrm{LG}, V_\mathrm{sclo}) - V_\mathrm{LG}\right] \\
  V_N &= K_F E_\mathrm{fd} + (K_N - K_F)\,\text{ramp}(E_\mathrm{fd} - E_\mathrm{fdn}) \\
  V_F &= \dfrac{1}{T_F}(V_N - x_F)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_E + \text{awfe}\left(V_E, V_\mathrm{FE}, \dfrac{1}{T_E}(E_\mathrm{FE} - V_\mathrm{FE});\, V_E^{\min}, V_\mathrm{FE}^{\max}\right) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{V}_A + \text{antiwindup}\left(V_A, \dfrac{1}{T_A}\left[K_A(V_\mathrm{LV} - V_F) - V_A\right];\, V_A^{\min}, V_A^{\max}\right) \\
  0 &= -\dot{x}_\mathrm{LL} + \dfrac{1}{T_B}(V_\mathrm{PID} - x_\mathrm{LL}) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_F}(V_N - x_F) \\
  0 &= -\dot{x}_R + \text{antiwindup}(u_\mathrm{PID}, K_\mathrm{IR} e_V;\, V_\mathrm{PID}^{\min}, V_\mathrm{PID}^{\max}) \\
  0 &= -\dot{x}_D + \dfrac{1}{T_\mathrm{DR}}(e_V - x_D)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_\mathrm{PID} + \text{clamp}(u_\mathrm{PID};\, V_\mathrm{PID}^{\min}, V_\mathrm{PID}^{\max}) \\
  0 &= -V_\mathrm{HV} + V_\mathrm{HG} + s_\mathrm{sclu} s_{\mathrm{scl},2}\left[\text{max}(V_\mathrm{HG}, V_\mathrm{sclu}) - V_\mathrm{HG}\right] \\
  0 &= -E_\mathrm{FE} + K_R E_\mathrm{fd} V_A \\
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
  V_\mathrm{oel} &\leftarrow \text{over-excitation limiter input} \\
  V_\mathrm{scl} &\leftarrow \text{stator-current limiter summation input or 0} \\
  V_\mathrm{sclu} &\leftarrow \text{stator-current limiter under-excitation gate input} \\
  V_\mathrm{sclo} &\leftarrow \text{stator-current limiter over-excitation gate input}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  V_\mathrm{rect} &\leftarrow \dfrac{E_\mathrm{fd}}{1 + s_\mathrm{spd}\omega} \\
  V_E &\leftarrow \text{root of } V_\mathrm{rect} = V_E f\!\left(\dfrac{K_C I_\mathrm{fd}}{V_E}\right) \\
  V_\mathrm{FE} &\leftarrow K_E V_E + S_B\,\text{qramp}(V_E - S_A) + K_D I_\mathrm{fd} \\
  E_\mathrm{FE} &\leftarrow V_\mathrm{FE} \\
  V_A &\leftarrow \dfrac{E_\mathrm{FE}}{K_R E_\mathrm{fd}} \\
  V_\mathrm{HV} &\leftarrow \text{gate input giving } \dfrac{V_A}{K_A} \\
  V_\mathrm{LL} &\leftarrow \text{gate input giving } V_\mathrm{HV} \\
  V_\mathrm{PID} &\leftarrow V_\mathrm{LL} \\
  x_\mathrm{LL} &\leftarrow V_\mathrm{PID} \\
  u_\mathrm{PID} &\leftarrow \text{clamp}^{-1}(V_\mathrm{PID};\, V_\mathrm{PID}^{\min}, V_\mathrm{PID}^{\max}) \\
  e_V &\leftarrow \begin{cases} 0 & K_\mathrm{IR} \ne 0 \\ \dfrac{u_\mathrm{PID}}{K_\mathrm{PR}} & K_\mathrm{IR} = 0 \end{cases} \\
  x_R &\leftarrow u_\mathrm{PID} - K_\mathrm{PR} e_V \\
  x_D &\leftarrow e_V \\
  x_F &\leftarrow K_F E_\mathrm{fd} + (K_N - K_F)\,\text{ramp}(E_\mathrm{fd} - E_\mathrm{fdn}) \\
  V_C &\leftarrow E_C
\end{aligned}
```

Initialization rejects nonpositive $V_\mathrm{rect}$, negative $I_\mathrm{fd}$,
$V_E$, $V_\mathrm{FE}$, $V_A$, or $V_\mathrm{PID}$ outside its limits, and an
active limiter gate.

### Output Initialization

```math
\begin{aligned}
  V_\mathrm{ref} &\leftarrow e_V + V_C - V_S - s_{\mathrm{uel},1} V_\mathrm{uel} - s_{\mathrm{oel},1} V_\mathrm{oel} - s_{\mathrm{scl},1} V_\mathrm{scl}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|-----------------
`efd`   | [p.u.] | Field-voltage output                  | $E_\mathrm{fd}$
`ve`    | [p.u.] | Alternator voltage behind commutation | $V_E$
`efe`   | [p.u.] | Exciter field voltage                 | $E_\mathrm{FE}$
`vfe`   | [p.u.] | Exciter field-current feedback        | $V_\mathrm{FE}$
`vpid`  | [p.u.] | PID regulator output                  | $V_\mathrm{PID}$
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
