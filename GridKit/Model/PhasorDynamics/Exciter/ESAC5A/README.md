# ESAC5A

ESAC5A is the IEEE AC5A simplified rotating-rectifier excitation-system model
with a brushless exciter and rate feedback from the regulator output.

## Notes

- The feedback lead $T_\mathrm{F3}$ is inactive when $T_\mathrm{F2}$ is at or
  below $\epsilon_T$.

## Block Diagram

![ESAC5A exciter block diagram](../../../../../docs/Figures/PhasorDynamics/ESAC5A/diagram.png)

Figure 1: ESAC5A exciter model. Figure courtesy of the
[PowerWorld ESAC5A model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20ESAC5A.htm).

## Model Parameters

Symbol           | Units     | JSON     | Description                            | Typical Value | Note
-----------------|-----------|----------|----------------------------------------|---------------|-----
$T_R$            | [s]       | `Tr`     | Voltage transducer time constant       | 0.0           |
$K_A$            | [p.u.]    | `Ka`     | Voltage-regulator gain                 | 400.0         |
$T_A$            | [s]       | `Ta`     | Voltage-regulator time constant        | 0.02          |
$V_R^{\max}$     | [p.u.]    | `Vrmax`  | Maximum voltage-regulator output       | 7.3           |
$V_R^{\min}$     | [p.u.]    | `Vrmin`  | Minimum voltage-regulator output       | -7.3          |
$K_E$            | [p.u.]    | `Ke`     | Exciter field resistance constant      | 1.0           |
$T_E$            | [s]       | `Te`     | Exciter time constant                  | 0.8           |
$K_F$            | [p.u.]    | `Kf`     | Rate feedback gain                     | 0.03          |
$T_\mathrm{F1}$  | [s]       | `Tf1`    | First rate feedback lag time constant  | 1.0           |
$T_\mathrm{F2}$  | [s]       | `Tf2`    | Second rate feedback lag time constant | 0.0           |
$T_\mathrm{F3}$  | [s]       | `Tf3`    | Rate feedback lead time constant       | 0.0           |
$E_1$            | [p.u.]    | `E1`     | First saturation voltage point         | 5.6           |
$S_E(E_1)$       | [p.u.]    | `SE1`    | Saturation coefficient at E1           | 0.86          |
$E_2$            | [p.u.]    | `E2`     | Second saturation voltage point        | 4.2           |
$S_E(E_2)$       | [p.u.]    | `SE2`    | Saturation coefficient at E2           | 0.5           |
$s_\mathrm{spd}$ | [boolean] | `Spdmlt` | Speed-multiplier flag                  | `false`       |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_A, T_E, T_\mathrm{F1}, T_\mathrm{F2}\} \\
  T_\mathrm{F3} &\ge 0 \\
  s_\mathrm{spd} &\in \{0, 1\} \\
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
  T_\mathrm{lead} &= \begin{cases} T_\mathrm{F3} & T_\mathrm{F2} > \epsilon_T \\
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

Symbol          | Units  | Description                | Note
----------------|--------|----------------------------|------------------
$V_E$           | [p.u.] | Exciter output voltage     | State 1 in Fig. 1
$V_C$           | [p.u.] | Filtered terminal voltage  | State 2 in Fig. 1
$V_R$           | [p.u.] | Voltage-regulator output   | State 3 in Fig. 1
$x_\mathrm{F1}$ | [p.u.] | First rate feedback state  | State 4 in Fig. 1
$x_\mathrm{F2}$ | [p.u.] | Second rate feedback state | State 5 in Fig. 1

#### Algebraic

Symbol          | Units  | Description   | Note
----------------|--------|---------------|------------------------
$e_V$           | [p.u.] | Voltage error |
$E_\mathrm{fd}$ | [p.u.] | Field voltage | Published through `efd`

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

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`leadlag`](../../../../CommonMath.md#lead-lag), [`qramp`](../../../../CommonMath.md#quadratic-ramp).

The lower-limit rule $\text{awmin}$ is defined in
[Appendix A](#appendix-a-lower-limit-antiwindup).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_W &= \dfrac{K_F}{T_\mathrm{F1}}(V_R - x_\mathrm{F1}) \\
  V_F &= \text{leadlag}(V_W, x_\mathrm{F2}; T_\mathrm{lead}, T_\mathrm{F2})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_E + \text{awmin}\left(V_E, \dfrac{1}{T_E}\left[V_R - K_E V_E - S_B\,\text{qramp}(V_E - S_A)\right];\, 0\right) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{V}_R + \text{antiwindup}\left(V_R, \dfrac{1}{T_A}(K_A e_V - V_R);\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -\dot{x}_\mathrm{F1} + \dfrac{1}{T_\mathrm{F1}}(V_R - x_\mathrm{F1}) \\
  0 &= -\dot{x}_\mathrm{F2} + \dfrac{1}{T_\mathrm{F2}}(V_W - x_\mathrm{F2})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + V_\mathrm{ref} + V_S + s_\mathrm{uel} V_\mathrm{uel} + s_\mathrm{oel} V_\mathrm{oel} - V_C - V_F \\
  0 &= -E_\mathrm{fd} + (1 + s_\mathrm{spd}\omega) V_E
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
  V_E &\leftarrow \dfrac{E_\mathrm{fd}}{1 + s_\mathrm{spd}\omega} \\
  V_R &\leftarrow K_E V_E + S_B\,\text{qramp}(V_E - S_A) \\
  x_\mathrm{F1} &\leftarrow V_R \\
  V_W &\leftarrow 0 \\
  x_\mathrm{F2} &\leftarrow 0 \\
  V_F &\leftarrow 0 \\
  e_V &\leftarrow V_\mathrm{ref} + V_S + s_\mathrm{uel} V_\mathrm{uel} + s_\mathrm{oel} V_\mathrm{oel} - V_C - V_F
\end{aligned}
```

## Monitors

Monitor | Units  | Description              | Note
--------|--------|--------------------------|----------------
`efd`   | [p.u.] | Field-voltage output     | $E_\mathrm{fd}$
`ve`    | [p.u.] | Exciter output voltage   | $V_E$
`vr`    | [p.u.] | Voltage-regulator output | $V_R$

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
