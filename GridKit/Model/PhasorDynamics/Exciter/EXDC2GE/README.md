# EXDC2GE

EXDC2GE is the EXDC2_GE model of PowerWorld, the IEEE type DC2
excitation-system model with a second lag of the rate feedback. The voltage
regulator is supplied from the generator terminals.

## Notes

- The speed input is a deviation, so the field-voltage multiplier is
  $1+\omega$.
- Fig. 1 draws the exciter as $1/(1+sT_E)$; the model uses the $1/(sT_E)$ of
  the IEEE type DC2 definition, because $K_E$ is fed back separately.

## Block Diagram

![EXDC2GE exciter block diagram](../../../../../docs/Figures/PhasorDynamics/EXDC2GE/diagram.png)

Figure 1: EXDC2GE exciter model. Figure courtesy of the
[PowerWorld EXDC2GE model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20EXDC2_GE.htm).

## Model Parameters

Symbol          | Units  | JSON    | Description                                | Typical Value | Note
----------------|--------|---------|--------------------------------------------|---------------|---------------------------------------------------
$T_R$           | [s]    | `Tr`    | Voltage transducer time constant           | 0.0           |
$K_A$           | [p.u.] | `Ka`    | Voltage-regulator gain                     | 300.0         |
$T_A$           | [s]    | `Ta`    | Voltage-regulator time constant            | 0.01          |
$T_B$           | [s]    | `Tb`    | Lead-lag denominator time constant         | 0.0           |
$T_C$           | [s]    | `Tc`    | Lead-lag numerator time constant           | 0.0           |
$V_R^{\max}$    | [p.u.] | `Vrmax` | Maximum voltage-regulator output           | 4.95          |
$V_R^{\min}$    | [p.u.] | `Vrmin` | Minimum voltage-regulator output           | -4.9          |
$K_E$           | [p.u.] | `Ke`    | Exciter field resistance line slope margin | 1.0           | 0: set at initialization for $V_R = V_R^{\max}/10$
$T_E$           | [s]    | `Te`    | Exciter time constant                      | 1.33          |
$K_F$           | [p.u.] | `Kf`    | Rate feedback gain                         | 0.1           |
$T_\mathrm{F1}$ | [s]    | `Tf1`   | Rate feedback time constant                | 0.675         |
$T_\mathrm{F2}$ | [s]    | `Tf2`   | Second rate feedback time constant         | 0.0           |
$E_1$           | [p.u.] | `E1`    | First saturation voltage point             | 3.05          |
$S_E(E_1)$      | [p.u.] | `SE1`   | Saturation coefficient at E1               | 0.279         |
$E_2$           | [p.u.] | `E2`    | Second saturation voltage point            | 2.29          |
$S_E(E_2)$      | [p.u.] | `SE2`   | Saturation coefficient at E2               | 0.117         |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_A, T_B, T_E, T_\mathrm{F1}, T_\mathrm{F2}\} \\
  T_C &\ge 0 \\
  K_A &> 0 \\
  V_R^{\min} &< V_R^{\max}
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
`vref`  | Input  | Known | Voltage-control reference
`vs`    | Input  | Known | Stabilizer input signal
`vuel`  | Input  | Known | Under-excitation limiter input
`voel`  | Input  | Known | Over-excitation limiter input
`efd`   | Output | Known | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol           | Units  | Description               | Note
-----------------|--------|---------------------------|------------------
$E_\mathrm{fd}'$ | [p.u.] | Exciter field voltage     | State 1 in Fig. 1
$V_C$            | [p.u.] | Filtered terminal voltage | State 2 in Fig. 1
$x_\mathrm{LL}$  | [p.u.] | Lead-lag state            | State 3 in Fig. 1
$x_A$            | [p.u.] | Voltage-regulator state   | State 4 in Fig. 1
$x_F$            | [p.u.] | Rate feedback state       | State 5 in Fig. 1
$x_\mathrm{F2}$  | [p.u.] | Rate feedback lag state   | State 6 in Fig. 1

#### Algebraic

Symbol          | Units  | Description                      | Note
----------------|--------|----------------------------------|------------------------
$e_V$           | [p.u.] | Voltage error                    |
$V_R$           | [p.u.] | Limited voltage-regulator output |
$V_\mathrm{FE}$ | [p.u.] | Exciter field-current feedback   |
$E_\mathrm{fd}$ | [p.u.] | Field voltage                    | Published through `efd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                           | Note
-----------------|--------|---------------------------------------|--------------------
$V_r$            | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$            | [p.u.] | Terminal voltage, imaginary component | Bus input
$\omega$         | [p.u.] | Machine speed deviation               | Signal port `speed`
$V_\mathrm{ref}$ | [p.u.] | Voltage-control reference             | Signal port `vref`
$V_S$            | [p.u.] | Stabilizer input signal               | Signal port `vs`
$V_\mathrm{uel}$ | [p.u.] | Under-excitation limiter input        | Signal port `vuel`
$V_\mathrm{oel}$ | [p.u.] | Over-excitation limiter input         | Signal port `voel`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag), [`qramp`](../../../../CommonMath.md#quadratic-ramp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_F &= \dfrac{K_F}{T_\mathrm{F1}}(x_\mathrm{F2} - x_F)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{E}_\mathrm{fd}' + \dfrac{1}{T_E}(V_R - V_\mathrm{FE}) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{x}_\mathrm{LL} + \dfrac{1}{T_B}(e_V - x_\mathrm{LL}) \\
  0 &= -\dot{x}_A + \text{antiwindup}\left(x_A, \dfrac{1}{T_A}\left[K_A\,\text{leadlag}(e_V, x_\mathrm{LL}; T_C, T_B) - x_A\right];\, E_C V_R^{\min}, E_C V_R^{\max}\right) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_\mathrm{F1}}(x_\mathrm{F2} - x_F) \\
  0 &= -\dot{x}_\mathrm{F2} + \dfrac{1}{T_\mathrm{F2}}(E_\mathrm{fd}' - x_\mathrm{F2})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + V_\mathrm{ref} + V_S + s_\mathrm{uel} V_\mathrm{uel} + s_\mathrm{oel} V_\mathrm{oel} - V_C - V_F \\
  0 &= -V_R + \text{clamp}(x_A;\, E_C V_R^{\min}, E_C V_R^{\max}) \\
  0 &= -V_\mathrm{FE} + K_E^\mathrm{eff} E_\mathrm{fd}' + S_B\,\text{qramp}(E_\mathrm{fd}' - S_A) \\
  0 &= -E_\mathrm{fd} + (1 + \omega) E_\mathrm{fd}'
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol           | Units  | JSON    | Description                    | Default
-----------------|--------|---------|--------------------------------|--------
$E_\mathrm{fd}$  | [p.u.] | `efd`   | Field-voltage output           |
$\omega$         | [p.u.] | `speed` | Machine speed deviation        | 0.0
$V_S$            | [p.u.] | `vs`    | Stabilizer input signal        | 0.0
$V_\mathrm{uel}$ | [p.u.] | `vuel`  | Under-excitation limiter input | 0.0
$V_\mathrm{oel}$ | [p.u.] | `voel`  | Over-excitation limiter input  | 0.0
$V_\mathrm{ref}$ | [p.u.] | `vref`  | Voltage-control reference      | 0.0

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
  V_C &\leftarrow E_C \\
  E_\mathrm{fd}' &\leftarrow \dfrac{E_\mathrm{fd}}{1 + \omega} \\
  x_\mathrm{F2} &\leftarrow E_\mathrm{fd}' \\
  x_F &\leftarrow x_\mathrm{F2} \\
  V_F &\leftarrow 0 \\
  e_V &\leftarrow V_\mathrm{ref} + V_S + s_\mathrm{uel} V_\mathrm{uel} + s_\mathrm{oel} V_\mathrm{oel} - V_C - V_F \\
  x_\mathrm{LL} &\leftarrow e_V \\
  x_A &\leftarrow \min\left(\max\left(K_A\,x_\mathrm{LL}, E_C V_R^{\min}\right), E_C V_R^{\max}\right) \\
  V_R &\leftarrow \text{clamp}(x_A;\, E_C V_R^{\min}, E_C V_R^{\max}) \\
  s_E &\leftarrow S_B\,\text{qramp}(E_\mathrm{fd}' - S_A) \\
  K_E^\mathrm{eff} &\leftarrow \begin{cases} K_E & K_E \ne 0 \\ \dfrac{1}{E_\mathrm{fd}'}\left(\dfrac{V_R^{\max}}{10} - s_E\right) & K_E = 0 \end{cases} \\
  V_\mathrm{FE} &\leftarrow K_E^\mathrm{eff} E_\mathrm{fd}' + S_B\,\text{qramp}(E_\mathrm{fd}' - S_A)
\end{aligned}
```

A limited state starts within its limits.

## Monitors

Monitor | Units  | Description                      | Note
--------|--------|----------------------------------|----------------
`efd`   | [p.u.] | Field-voltage output             | $E_\mathrm{fd}$
`vr`    | [p.u.] | Limited voltage-regulator output | $V_R$
`vfe`   | [p.u.] | Exciter field-current feedback   | $V_\mathrm{FE}$
