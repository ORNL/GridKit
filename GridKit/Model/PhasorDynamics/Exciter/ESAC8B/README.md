# ESAC8B

ESAC8B is the PSS/E form of the IEEE AC8B excitation-system model, a Basler
DECS with a PID voltage regulator and a brushless exciter.

## Notes

None.

## Block Diagram

![ESAC8B exciter block diagram](../../../../../docs/Figures/PhasorDynamics/ESAC8B/diagram.png)

Figure 1: ESAC8B exciter model. Figure courtesy of the
[PowerWorld ESAC8B model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20ESAC8B_PTI.htm).

## Model Parameters

Symbol          | Units    | JSON    | Description                        | Typical Value | Note
----------------|----------|---------|------------------------------------|---------------|-----
$T_R$           | [s]      | `Tr`    | Voltage transducer time constant   | 0.0           |
$K_\mathrm{PR}$ | [p.u.]   | `Kpr`   | Regulator proportional gain        | 80.0          |
$K_\mathrm{IR}$ | [p.u./s] | `Kir`   | Regulator integral gain            | 5.0           |
$K_\mathrm{DR}$ | [s]      | `Kdr`   | Regulator derivative gain          | 10.0          |
$T_D$           | [s]      | `Td`    | Regulator derivative time constant | 0.1           |
$K_A$           | [p.u.]   | `Ka`    | Amplifier gain                     | 1.0           |
$T_A$           | [s]      | `Ta`    | Amplifier time constant            | 0.0           |
$V_R^{\max}$    | [p.u.]   | `Vrmax` | Maximum amplifier output           | 35.0          |
$V_R^{\min}$    | [p.u.]   | `Vrmin` | Minimum amplifier output           | 0.0           |
$T_E$           | [s]      | `Te`    | Exciter time constant              | 1.2           |
$K_E$           | [p.u.]   | `Ke`    | Exciter field resistance constant  | 1.0           |
$E_1$           | [p.u.]   | `E1`    | First saturation voltage point     | 6.5           |
$S_E(E_1)$      | [p.u.]   | `SE1`   | Saturation coefficient at E1       | 0.3           |
$E_2$           | [p.u.]   | `E2`    | Second saturation voltage point    | 9.0           |
$S_E(E_2)$      | [p.u.]   | `SE2`   | Saturation coefficient at E2       | 3.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_D, T_A, T_E\} \\
  K_A &> 0 \\
  \lvert K_\mathrm{PR}\rvert + \lvert K_\mathrm{IR}\rvert &> 0 \\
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

Name   | Port   | Init    | Description
-------|--------|---------|-------------------------------
`bus`  | Bus    | Known   | Terminal bus voltage
`vref` | Input  | Unknown | Voltage-control reference
`vs`   | Input  | Known   | Stabilizer input signal
`vuel` | Input  | Known   | Under-excitation limiter input
`voel` | Input  | Known   | Over-excitation limiter input
`efd`  | Output | Known   | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description                | Note
----------------|--------|----------------------------|-------------------------------------------
$E_\mathrm{fd}$ | [p.u.] | Field voltage              | State 1 in Fig. 1; published through `efd`
$V_C$           | [p.u.] | Filtered terminal voltage  | State 2 in Fig. 1
$x_D$           | [p.u.] | Regulator derivative state | State 3 in Fig. 1
$x_I$           | [p.u.] | Regulator integral state   | State 4 in Fig. 1
$V_R$           | [p.u.] | Amplifier output           | State 5 in Fig. 1

#### Algebraic

Symbol           | Units  | Description          | Note
-----------------|--------|----------------------|-----
$e_V$            | [p.u.] | Voltage error        |
$V_\mathrm{PID}$ | [p.u.] | PID regulator output |

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                           | Note
-----------------|--------|---------------------------------------|-------------------
$V_r$            | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$            | [p.u.] | Terminal voltage, imaginary component | Bus input
$V_\mathrm{ref}$ | [p.u.] | Voltage-control reference             | Signal port `vref`
$V_S$            | [p.u.] | Stabilizer input signal               | Signal port `vs`
$V_\mathrm{uel}$ | [p.u.] | Under-excitation limiter input        | Signal port `vuel`
$V_\mathrm{oel}$ | [p.u.] | Over-excitation limiter input         | Signal port `voel`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`qramp`](../../../../CommonMath.md#quadratic-ramp).

The lower-limit rule $\text{awmin}$ is defined in
[Appendix A](#appendix-a-lower-limit-antiwindup).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{E}_\mathrm{fd} + \text{awmin}\left(E_\mathrm{fd}, \dfrac{1}{T_E}\left[V_R - K_E E_\mathrm{fd} - S_B\,\text{qramp}(E_\mathrm{fd} - S_A)\right];\, 0\right) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{x}_D + \dfrac{1}{T_D}(e_V - x_D) \\
  0 &= -\dot{x}_I + K_\mathrm{IR} e_V \\
  0 &= -\dot{V}_R + \text{antiwindup}\left(V_R, \dfrac{1}{T_A}(K_A V_\mathrm{PID} - V_R);\, V_R^{\min}, V_R^{\max}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + V_\mathrm{ref} + V_S + s_\mathrm{uel} V_\mathrm{uel} + s_\mathrm{oel} V_\mathrm{oel} - V_C \\
  0 &= -V_\mathrm{PID} + K_\mathrm{PR} e_V + x_I + \dfrac{K_\mathrm{DR}}{T_D}(e_V - x_D)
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
  V_S &\leftarrow \text{stabilizer input signal or 0} \\
  V_\mathrm{uel} &\leftarrow \text{under-excitation limiter input} \\
  V_\mathrm{oel} &\leftarrow \text{over-excitation limiter input}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  V_R &\leftarrow K_E E_\mathrm{fd} + S_B\,\text{qramp}(E_\mathrm{fd} - S_A) \\
  V_\mathrm{PID} &\leftarrow \dfrac{V_R}{K_A} \\
  e_V &\leftarrow \begin{cases} 0 & K_\mathrm{IR} \ne 0 \\ \dfrac{V_\mathrm{PID}}{K_\mathrm{PR}} & K_\mathrm{IR} = 0 \end{cases} \\
  x_I &\leftarrow V_\mathrm{PID} - K_\mathrm{PR} e_V \\
  x_D &\leftarrow e_V \\
  V_C &\leftarrow E_C
\end{aligned}
```

Initialization rejects negative $E_\mathrm{fd}$ and $V_R$ outside its limits.

### Output Initialization

```math
\begin{aligned}
  V_\mathrm{ref} &\leftarrow e_V + V_C - V_S - s_\mathrm{uel} V_\mathrm{uel} - s_\mathrm{oel} V_\mathrm{oel}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor | Units  | Description          | Note
--------|--------|----------------------|-----------------
`efd`   | [p.u.] | Field-voltage output | $E_\mathrm{fd}$
`vr`    | [p.u.] | Amplifier output     | $V_R$
`vpid`  | [p.u.] | PID regulator output | $V_\mathrm{PID}$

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
