# ESDC2A

ESDC2A is the IEEE DC2A excitation-system model with a voltage transducer,
lead-lag input compensation, a high-value gate for the under-excitation
limiter, a voltage regulator supplied from the generator terminals, rate
feedback, saturation, and an optional speed multiplier.

## Notes

- `UEL` of 2 or 3 adds $V_\mathrm{uel}$ to the voltage error; 0 or 1 sends it
  to the high-value gate.
- The enabled speed multiplier is $1 + \omega$, with $\omega$ the machine speed
  deviation.
- `exclim` limits the exciter voltage $E_\mathrm{fd}'$ from below at zero, as
  in Fig. 1.

## Block Diagram

![ESDC2A exciter block diagram](../../../../../docs/Figures/PhasorDynamics/ESDC2A/diagram.png)

Figure 1: ESDC2A exciter model. Figure courtesy of the
[PowerWorld ESDC2A model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20ESDC2A.htm).

## Model Parameters

Symbol           | Units     | JSON     | Description                                        | Typical Value | Note
-----------------|-----------|----------|----------------------------------------------------|---------------|-----------------------------------------------
$T_R$            | [s]       | `Tr`     | Voltage transducer time constant                   | 0.0           |
$K_A$            | [p.u.]    | `Ka`     | Voltage-regulator gain                             | 40.0          |
$T_A$            | [s]       | `Ta`     | Voltage-regulator time constant                    | 0.1           |
$T_B$            | [s]       | `Tb`     | Lead-lag denominator time constant                 | 0.0           |
$T_C$            | [s]       | `Tc`     | Lead-lag numerator time constant                   | 0.0           |
$V_R^{\max}$     | [p.u.]    | `Vrmax`  | Maximum regulator output at rated terminal voltage | 1.0           |
$V_R^{\min}$     | [p.u.]    | `Vrmin`  | Minimum regulator output at rated terminal voltage | -1.0          |
$K_E$            | [p.u.]    | `Ke`     | Exciter field resistance constant                  | 0.1           |
$T_E$            | [s]       | `Te`     | Exciter time constant                              | 0.5           |
$K_F$            | [p.u.]    | `Kf`     | Rate feedback gain                                 | 0.05          |
$T_{F1}$         | [s]       | `Tf1`    | Rate feedback time constant                        | 0.7           |
$s_\mathrm{spd}$ | [boolean] | `Spdmlt` | Speed-multiplier flag                              | `false`       |
$E_1$            | [p.u.]    | `E1`     | First saturation voltage point                     | 2.8           |
$S_E(E_1)$       | [p.u.]    | `SE1`    | Saturation coefficient at E1                       | 0.08          |
$E_2$            | [p.u.]    | `E2`     | Second saturation voltage point                    | 3.7           |
$S_E(E_2)$       | [p.u.]    | `SE2`    | Saturation coefficient at E2                       | 0.33          |
$I_\mathrm{uel}$ | [integer] | `UEL`    | Under-excitation limiter input location            | 0             | 0 or 1: high-value gate, 2 or 3: voltage error
$s_\mathrm{lim}$ | [boolean] | `exclim` | Exciter-voltage lower-limit flag                   | `true`        |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_A, T_B, T_E, T_{F1}\} \\
  T_C &\ge 0 \\
  s_\mathrm{spd}, s_\mathrm{lim} &\in \{0, 1\} \\
  K_A &> 0 \\
  V_R^{\min} &< V_R^{\max} \\
  I_\mathrm{uel} &\in \{0, 1, 2, 3\}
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
  s_\Sigma &= \begin{cases} 1 & I_\mathrm{uel} \ge 2\\ 0 & \text{otherwise} \end{cases} \\
  s_\mathrm{uel} &= \begin{cases} 1 & \text{signal \texttt{vuel} attached} \\ 0 & \text{otherwise} \end{cases} \\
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
`efd`   | Output | Known | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol           | Units  | Description                                 | Note
-----------------|--------|---------------------------------------------|------------------
$E_\mathrm{fd}'$ | [p.u.] | Exciter voltage before the speed multiplier | State 1 in Fig. 1
$V_C$            | [p.u.] | Filtered terminal voltage                   | State 2 in Fig. 1
$x_A$            | [p.u.] | Regulator state                             | State 3 in Fig. 1
$V_F$            | [p.u.] | Rate feedback signal                        | State 4 in Fig. 1
$x_\mathrm{LL}$  | [p.u.] | Lead-lag state                              | State 5 in Fig. 1

#### Algebraic

Symbol          | Units  | Description              | Note
----------------|--------|--------------------------|-------------------------------------
$V_\mathrm{LL}$ | [p.u.] | Lead-lag output          |
$V_\mathrm{HV}$ | [p.u.] | High-value gate output   |
$V_R$           | [p.u.] | Limited regulator output |
$s_e$           | [p.u.] | Saturation contribution  | $E_\mathrm{fd}' S_E(E_\mathrm{fd}')$
$V_\mathrm{FE}$ | [p.u.] | Exciter feedback signal  |
$E_\mathrm{fd}$ | [p.u.] | Field voltage            | Published through `efd`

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

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag), [`max`](../../../../CommonMath.md#maximum), [`qramp`](../../../../CommonMath.md#quadratic-ramp).

The lower-limit rule $\text{awmin}$ is defined in
[Appendix A](#appendix-a-lower-limit-antiwindup).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  e_V &= V_\mathrm{ref} + V_S + s_\Sigma V_\mathrm{uel} - V_C - V_F \\
  f_E &= \dfrac{1}{T_E}(V_R - V_\mathrm{FE}) \\
  f_E^{\lim} &= f_E + s_\mathrm{lim}\left[\text{awmin}(E_\mathrm{fd}', f_E;\, 0) - f_E\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{E}_\mathrm{fd}' + f_E^{\lim} \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{x}_A + \text{antiwindup}\left(x_A, \dfrac{1}{T_A}(K_A V_\mathrm{HV} - x_A);\, E_C V_R^{\min}, E_C V_R^{\max}\right) \\
  0 &= -\dot{V}_F + \dfrac{1}{T_{F1}}(K_F f_E^{\lim} - V_F) \\
  0 &= -\dot{x}_\mathrm{LL} + \dfrac{1}{T_B}(e_V - x_\mathrm{LL})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_\mathrm{LL} + \text{leadlag}(e_V, x_\mathrm{LL}; T_C, T_B) \\
  0 &= -V_\mathrm{HV} + V_\mathrm{LL} + s_\mathrm{uel}(1 - s_\Sigma)\left[\dfrac{1}{K_A}\text{max}(K_A V_\mathrm{LL}, K_A V_\mathrm{uel}) - V_\mathrm{LL}\right] \\
  0 &= -V_R + \text{clamp}(x_A;\, E_C V_R^{\min}, E_C V_R^{\max}) \\
  0 &= -s_e + S_B\,\text{qramp}(E_\mathrm{fd}' - S_A) \\
  0 &= -V_\mathrm{FE} + K_E E_\mathrm{fd}' + s_e \\
  0 &= -E_\mathrm{fd} + (1 + s_\mathrm{spd}\omega) E_\mathrm{fd}'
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
  E_\mathrm{fd}' &\leftarrow \dfrac{E_\mathrm{fd}}{1 + s_\mathrm{spd}\omega} \\
  s_e &\leftarrow S_B\,\text{qramp}(E_\mathrm{fd}' - S_A) \\
  V_\mathrm{FE} &\leftarrow K_E E_\mathrm{fd}' + s_e \\
  V_F &\leftarrow 0 \\
  e_V &\leftarrow V_\mathrm{ref} + V_S + s_\Sigma V_\mathrm{uel} - V_C - V_F \\
  x_\mathrm{LL} &\leftarrow e_V \\
  V_\mathrm{LL} &\leftarrow x_\mathrm{LL} \\
  V_\mathrm{HV} &\leftarrow V_\mathrm{LL} + s_\mathrm{uel}(1 - s_\Sigma)\left[\dfrac{1}{K_A}\text{max}(K_A V_\mathrm{LL}, K_A V_\mathrm{uel}) - V_\mathrm{LL}\right] \\
  x_A &\leftarrow \min\left(\max\left(K_A V_\mathrm{HV}, E_C V_R^{\min}\right), E_C V_R^{\max}\right) \\
  V_R &\leftarrow \text{clamp}(x_A;\, E_C V_R^{\min}, E_C V_R^{\max})
\end{aligned}
```

A limited state starts within its limits.

## Monitors

Monitor | Units  | Description               | Note
--------|--------|---------------------------|----------------
`efd`   | [p.u.] | Field-voltage output      | $E_\mathrm{fd}$
`vc`    | [p.u.] | Filtered terminal voltage | $V_C$
`vr`    | [p.u.] | Limited regulator output  | $V_R$
`vf`    | [p.u.] | Rate feedback signal      | $V_F$
`se`    | [p.u.] | Saturation contribution   | $s_e$
`vfe`   | [p.u.] | Exciter feedback signal   | $V_\mathrm{FE}$

## Appendix A: Lower-Limit Antiwindup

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
