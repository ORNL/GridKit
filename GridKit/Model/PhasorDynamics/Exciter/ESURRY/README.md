# ESURRY

ESURRY is a modified IEEE type AC1A excitation-system model with a rotating
alternator, an uncontrolled rectifier, two lead-lag stages, and filtered
proportional and rate feedback of the exciter field current.

## Notes

- Only the sum of the scaled $V_\mathrm{ref}$ and $I_\mathrm{ref}$ enters the
  equations. Initialization sets $I_\mathrm{ref}$ to cancel the field-current
  feedback, so $V_\mathrm{ref}$ alone carries $V_R$.

## Block Diagram

![ESURRY exciter block diagram](../../../../../docs/Figures/PhasorDynamics/ESURRY/diagram.png)

Figure 1: ESURRY exciter model. Figure courtesy of the
[PowerWorld ESURRY model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20ESURRY%20and%20EXAC1M.htm).

## Model Parameters

Symbol           | Units     | JSON     | Description                               | Typical Value | Note
-----------------|-----------|----------|-------------------------------------------|---------------|-----
$T_R$            | [s]       | `Tr`     | Voltage transducer time constant          | 0.0           |
$T_A$            | [s]       | `Ta`     | First lead-lag numerator time constant    | 1.0           |
$T_B$            | [s]       | `Tb`     | First lead-lag denominator time constant  | 5.0           |
$T_C$            | [s]       | `Tc`     | Second lead-lag numerator time constant   | 0.0           |
$T_D$            | [s]       | `Td`     | Second lead-lag denominator time constant | 0.02          |
$K_{10}$         | [p.u.]    | `K10`    | Voltage-regulator gain                    | 400.0         |
$T_1$            | [s]       | `T1`     | Field-current feedback time constant      | 0.02          |
$K_{16}$         | [p.u.]    | `K16`    | Field-current feedback gain               | 1.0           |
$K_F$            | [p.u.]    | `Kf`     | Rate feedback gain                        | 1.0           |
$T_F$            | [s]       | `Tf`     | Rate feedback time constant               | 1.0           |
$V_R^{\max}$     | [p.u.]    | `Vrmax`  | Maximum voltage-regulator output          | 15.0          |
$V_R^{\min}$     | [p.u.]    | `Vrmin`  | Minimum voltage-regulator output          | -12.0         |
$T_E$            | [s]       | `Te`     | Exciter time constant                     | 0.8           |
$E_1$            | [p.u.]    | `E1`     | First saturation voltage point            | 4.18          |
$S_E(E_1)$       | [p.u.]    | `SE1`    | Saturation coefficient at E1              | 0.1           |
$E_2$            | [p.u.]    | `E2`     | Second saturation voltage point           | 3.14          |
$S_E(E_2)$       | [p.u.]    | `SE2`    | Saturation coefficient at E2              | 0.03          |
$K_C$            | [p.u.]    | `Kc`     | Rectifier loading factor                  | 0.2           |
$K_D$            | [p.u.]    | `Kd`     | Demagnetizing factor                      | 0.38          |
$K_E$            | [p.u.]    | `Ke`     | Exciter field resistance constant         | 1.0           |
$s_\mathrm{spd}$ | [boolean] | `Spdmlt` | Speed-multiplier flag                     | `false`       |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_B, T_D, T_1, T_F, T_E\} \\
  T_A, T_C, K_C &\ge 0 \\
  s_\mathrm{spd} &\in \{0, 1\} \\
  K_{10} &> 0 \\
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
`iref`  | Input  | Known | Field-current reference
`vuel`  | Input  | Known | Under-excitation limiter input
`efd`   | Output | Known | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol   | Units  | Description                           | Note
---------|--------|---------------------------------------|------------------
$V_E$    | [p.u.] | Alternator voltage behind commutation | State 1 in Fig. 1
$V_C$    | [p.u.] | Filtered terminal voltage             | State 2 in Fig. 1
$V_{T1}$ | [p.u.] | Filtered field-current feedback       | State 3 in Fig. 1
$x_F$    | [p.u.] | Rate feedback state                   | State 4 in Fig. 1
$x_2$    | [p.u.] | Second lead-lag state                 | State 5 in Fig. 1
$x_1$    | [p.u.] | First lead-lag state                  | State 6 in Fig. 1

#### Algebraic

Symbol            | Units  | Description                    | Note
------------------|--------|--------------------------------|------------------------
$e_V$             | [p.u.] | Voltage error                  |
$V_R$             | [p.u.] | Voltage-regulator output       |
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
$I_\mathrm{ref}$ | [p.u.] | Field-current reference               | Signal port `iref`
$V_\mathrm{uel}$ | [p.u.] | Under-excitation limiter input        | Signal port `vuel`

## Model Equations

Functions: [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag), [`qramp`](../../../../CommonMath.md#quadratic-ramp).

The rectifier loading curve $f(I_N)$ is defined in
[Appendix A](#appendix-a-rectifier-loading).

The lower-limit rule $\text{awmin}$ is defined in
[Appendix B](#appendix-b-lower-limit-antiwindup).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_1 &= \text{leadlag}(e_V, x_1; T_A, T_B) \\
  V_2 &= \text{leadlag}(V_1, x_2; T_C, T_D) \\
  V_F &= \dfrac{K_F}{T_F}(V_{T1} - x_F)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_E + \text{awmin}\left(V_E, \dfrac{1}{T_E}(V_R - V_\mathrm{FE});\, 0\right) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{V}_{T1} + \dfrac{1}{T_1}(V_\mathrm{FE} - V_{T1}) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_F}(V_{T1} - x_F) \\
  0 &= -\dot{x}_2 + \dfrac{1}{T_D}(V_1 - x_2) \\
  0 &= -\dot{x}_1 + \dfrac{1}{T_B}(e_V - x_1)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + V_\mathrm{ref} + V_S - V_C \\
  0 &= -V_R + \text{clamp}(K_{10} V_2 + I_\mathrm{ref} + V_\mathrm{uel} - K_{16} V_{T1} - V_F;\, V_R^{\min}, V_R^{\max}) \\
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
$V_\mathrm{ref}$ | [p.u.] | `vref`  | Voltage-control reference             | 0.0
$I_\mathrm{ref}$ | [p.u.] | `iref`  | Field-current reference               | 0.0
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
  e_V &\leftarrow V_\mathrm{ref} + V_S - V_C \\
  x_1 &\leftarrow e_V \\
  V_1 &\leftarrow x_1 \\
  x_2 &\leftarrow V_1 \\
  V_2 &\leftarrow x_2 \\
  V_{T1} &\leftarrow V_\mathrm{FE} \\
  x_F &\leftarrow V_{T1} \\
  V_F &\leftarrow 0 \\
  V_R &\leftarrow \text{clamp}(K_{10} V_2 + I_\mathrm{ref} + V_\mathrm{uel} - K_{16} V_{T1} - V_F;\, V_R^{\min}, V_R^{\max})
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|----------------
`efd`   | [p.u.] | Field-voltage output                  | $E_\mathrm{fd}$
`ve`    | [p.u.] | Alternator voltage behind commutation | $V_E$
`vr`    | [p.u.] | Voltage-regulator output              | $V_R$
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
