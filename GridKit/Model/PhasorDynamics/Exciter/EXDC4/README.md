# EXDC4

EXDC4 is the PSLF form of the IEEE type 4 excitation-system model, a DC
commutator exciter whose field is set by a motor-operated rheostat for small
voltage errors and by raise and lower contacts for large ones.

## Notes

- The speed input is a deviation, so the field-voltage multiplier is
  $1+\omega$.
- The terminal voltage is sensed through a lag of $\epsilon_T$ that Fig. 1 does
  not show.

## Block Diagram

![EXDC4 exciter block diagram](../../../../../docs/Figures/PhasorDynamics/EXDC4/diagram.png)

Figure 1: EXDC4 exciter model. Figure courtesy of the
[PowerWorld EXDC4 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20EXDC4.htm).

## Model Parameters

Symbol          | Units  | JSON    | Description                                             | Typical Value | Note
----------------|--------|---------|---------------------------------------------------------|---------------|------------------------------------------------------
$K_R$           | [p.u.] | `Kr`    | Voltage-error deadband of the rheostat motor            | 0.02          | 0: the voltage error drives the rheostat continuously
$T_\mathrm{RH}$ | [s]    | `Trh`   | Rheostat travel time per unit output                    | 20.0          |
$K_V$           | [p.u.] | `Kv`    | Voltage-error threshold of the raise and lower contacts | 0.05          |
$V_R^{\max}$    | [p.u.] | `Vrmax` | Maximum regulator output                                | 5.0           |
$V_R^{\min}$    | [p.u.] | `Vrmin` | Minimum regulator output                                | 0.0           |
$T_E$           | [s]    | `Te`    | Exciter time constant                                   | 0.5           |
$K_E$           | [p.u.] | `Ke`    | Exciter field resistance constant                       | 1.0           |
$E_1$           | [p.u.] | `E1`    | First saturation voltage point                          | 3.375         |
$S_E(E_1)$      | [p.u.] | `SE1`   | Saturation coefficient at E1                            | 0.267         |
$E_2$           | [p.u.] | `E2`    | Second saturation voltage point                         | 3.15          |
$S_E(E_2)$      | [p.u.] | `SE2`   | Saturation coefficient at E2                            | 0.068         |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_E\} \\
  K_R &\ge 0 \\
  T_\mathrm{RH} &> 0 \\
  K_V &> 0 \\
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
  s_\mathrm{KR} &= \begin{cases} 1 & K_R > 0 \\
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

Symbol           | Units  | Description               | Note
-----------------|--------|---------------------------|------------------
$E_\mathrm{fd}'$ | [p.u.] | Exciter field voltage     | State 1 in Fig. 1
$V_C$            | [p.u.] | Filtered terminal voltage |
$V_\mathrm{RH}$  | [p.u.] | Rheostat setting          | State 2 in Fig. 1

#### Algebraic

Symbol          | Units  | Description      | Note
----------------|--------|------------------|------------------------
$e_V$           | [p.u.] | Voltage error    |
$V_R$           | [p.u.] | Regulator output |
$E_\mathrm{fd}$ | [p.u.] | Field voltage    | Published through `efd`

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

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`below`](../../../../CommonMath.md#below), [`qramp`](../../../../CommonMath.md#quadratic-ramp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  s_\mathrm{R} &= \text{above}(e_V;\, K_V) \\
  s_\mathrm{L} &= \text{below}(e_V;\, -K_V)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{E}_\mathrm{fd}' + \dfrac{1}{T_E}\left[V_R - K_E E_\mathrm{fd}' - S_B\,\text{qramp}(E_\mathrm{fd}' - S_A)\right] \\
  0 &= -\dot{V}_C + \dfrac{1}{\epsilon_T}(E_C - V_C) \\
  0 &= -\dot{V}_\mathrm{RH} + \text{antiwindup}\left(V_\mathrm{RH}, \dfrac{1}{T_\mathrm{RH}}\left\{s_\mathrm{KR}\left[\text{above}(e_V;\, K_R) - \text{below}(e_V;\, -K_R)\right] + (1 - s_\mathrm{KR}) e_V\right\};\, V_R^{\min}, V_R^{\max}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + V_\mathrm{ref} + V_S + s_\mathrm{uel} V_\mathrm{uel} + s_\mathrm{oel} V_\mathrm{oel} - V_C \\
  0 &= -V_R + V_\mathrm{RH} + s_\mathrm{R}(V_R^{\max} - V_\mathrm{RH}) + s_\mathrm{L}(V_R^{\min} - V_\mathrm{RH}) \\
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
  e_V &\leftarrow V_\mathrm{ref} + V_S + s_\mathrm{uel} V_\mathrm{uel} + s_\mathrm{oel} V_\mathrm{oel} - V_C \\
  E_\mathrm{fd}' &\leftarrow \dfrac{E_\mathrm{fd}}{1 + \omega} \\
  V_R &\leftarrow K_E E_\mathrm{fd}' + S_B\,\text{qramp}(E_\mathrm{fd}' - S_A) \\
  s_\mathrm{R}, s_\mathrm{L} &\leftarrow \text{above}(0;\, K_V) \\
  V_\mathrm{RH} &\leftarrow \dfrac{V_R - s_\mathrm{R} V_R^{\max} - s_\mathrm{L} V_R^{\min}}{1 - s_\mathrm{R} - s_\mathrm{L}}
\end{aligned}
```

## Monitors

Monitor | Units  | Description          | Note
--------|--------|----------------------|----------------
`efd`   | [p.u.] | Field-voltage output | $E_\mathrm{fd}$
`vr`    | [p.u.] | Regulator output     | $V_R$
`vrh`   | [p.u.] | Rheostat setting     | $V_\mathrm{RH}$
