# IEET5A

IEET5A is a modified IEEE type 4 excitation-system model, a DC commutator
exciter whose rheostat follows the voltage error through a lag and is bypassed
by raise and lower contacts when the terminal voltage leaves its initial value.

## Notes

- The contacts compare the terminal voltage with its initial value
  $V_\mathrm{TO}$, not with $V_\mathrm{ref}$.
- The terminal voltage is sensed through a lag of $\epsilon_T$ that Fig. 1 does
  not show.

## Block Diagram

![IEET5A exciter block diagram](../../../../../docs/Figures/PhasorDynamics/IEET5A/diagram.png)

Figure 1: IEET5A exciter model. Figure courtesy of the
[PowerWorld IEET5A model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20IEET5A.htm).

## Model Parameters

Symbol                 | Units  | JSON     | Description                                             | Typical Value | Note
-----------------------|--------|----------|---------------------------------------------------------|---------------|---------------------------------
$K_A$                  | [p.u.] | `Ka`     | Voltage-regulator gain                                  | 20.0          |
$T_\mathrm{RH}$        | [s]    | `Trh`    | Rheostat time constant                                  | 5.0           | 0: the rheostat block is $K_A/s$
$K_V$                  | [p.u.] | `Kv`     | Voltage-error threshold of the raise and lower contacts | 0.05          |
$V_R^{\max}$           | [p.u.] | `Vrmax`  | Maximum regulator output                                | 5.0           |
$V_R^{\min}$           | [p.u.] | `Vrmin`  | Minimum regulator output                                | 0.0           |
$T_E$                  | [s]    | `Te`     | Exciter time constant                                   | 0.5           |
$K_E$                  | [p.u.] | `Ke`     | Exciter field resistance constant                       | 1.0           |
$E_1$                  | [p.u.] | `E1`     | First saturation voltage point                          | 3.375         |
$S_E(E_1)$             | [p.u.] | `SE1`    | Saturation coefficient at E1                            | 0.267         |
$E_2$                  | [p.u.] | `E2`     | Second saturation voltage point                         | 3.15          |
$S_E(E_2)$             | [p.u.] | `SE2`    | Saturation coefficient at E2                            | 0.068         |
$E_\mathrm{fd}^{\max}$ | [p.u.] | `Efdmax` | Maximum field voltage                                   | 4.0           |
$E_\mathrm{fd}^{\min}$ | [p.u.] | `Efdmin` | Minimum field voltage                                   | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_E\} \\
  T_\mathrm{RH} &\ge 0 \\
  K_V &> 0 \\
  V_R^{\min} &< V_R^{\max} \\
  K_A &> 0 \\
  E_\mathrm{fd}^{\min} &< E_\mathrm{fd}^{\max}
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
  K_\mathrm{RH} &= \begin{cases} \dfrac{K_A}{T_\mathrm{RH}} & T_\mathrm{RH} > 0 \\
  K_A & T_\mathrm{RH} = 0 \end{cases} \\
  a_\mathrm{RH} &= \begin{cases} \dfrac{1}{T_\mathrm{RH}} & T_\mathrm{RH} > 0 \\
  0 & T_\mathrm{RH} = 0 \end{cases} \\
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
`efd`  | Output | Known   | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol           | Units  | Description               | Note
-----------------|--------|---------------------------|------------------
$E_\mathrm{fd}'$ | [p.u.] | Exciter field voltage     | State 1 in Fig. 1
$V_C$            | [p.u.] | Filtered terminal voltage |
$V_\mathrm{RH}$  | [p.u.] | Rheostat setting          | State 2 in Fig. 1

#### Algebraic

Symbol          | Units  | Description                                 | Note
----------------|--------|---------------------------------------------|------------------------
$e_V$           | [p.u.] | Voltage error                               |
$e_T$           | [p.u.] | Deviation from the initial terminal voltage |
$V_R$           | [p.u.] | Regulator output                            |
$E_\mathrm{fd}$ | [p.u.] | Field voltage                               | Published through `efd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                           | Note
-----------------|--------|---------------------------------------|-------------------
$V_r$            | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$            | [p.u.] | Terminal voltage, imaginary component | Bus input
$V_\mathrm{ref}$ | [p.u.] | Voltage-control reference             | Signal port `vref`

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`below`](../../../../CommonMath.md#below), [`clamp`](../../../../CommonMath.md#clamp), [`qramp`](../../../../CommonMath.md#quadratic-ramp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  s_\mathrm{R} &= \text{above}(e_T;\, K_V) \\
  s_\mathrm{L} &= \text{below}(e_T;\, -K_V)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{E}_\mathrm{fd}' + \dfrac{1}{T_E}\left[V_R - K_E E_\mathrm{fd}' - S_B\,\text{qramp}(E_\mathrm{fd}' - S_A)\right] \\
  0 &= -\dot{V}_C + \dfrac{1}{\epsilon_T}(E_C - V_C) \\
  0 &= -\dot{V}_\mathrm{RH} + \text{antiwindup}\left(V_\mathrm{RH}, K_\mathrm{RH} e_V - a_\mathrm{RH} V_\mathrm{RH};\, V_R^{\min}, V_R^{\max}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + V_\mathrm{ref} - V_C \\
  0 &= -e_T + V_\mathrm{TO} - V_C \\
  0 &= -V_R + V_\mathrm{RH} + s_\mathrm{R}(V_R^{\max} - V_\mathrm{RH}) + s_\mathrm{L}(V_R^{\min} - V_\mathrm{RH}) \\
  0 &= -E_\mathrm{fd} + \text{clamp}(E_\mathrm{fd}';\, E_\mathrm{fd}^{\min}, E_\mathrm{fd}^{\max})
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  V_r, V_i &\leftarrow \text{terminal bus voltage} \\
  E_\mathrm{fd} &\leftarrow \text{field voltage}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  E_\mathrm{fd}' &\leftarrow \text{clamp}^{-1}(E_\mathrm{fd};\, E_\mathrm{fd}^{\min}, E_\mathrm{fd}^{\max}) \\
  V_R &\leftarrow K_E E_\mathrm{fd}' + S_B\,\text{qramp}(E_\mathrm{fd}' - S_A) \\
  s_\mathrm{R}, s_\mathrm{L} &\leftarrow \text{above}(0;\, K_V) \\
  V_\mathrm{RH} &\leftarrow \dfrac{V_R - s_\mathrm{R} V_R^{\max} - s_\mathrm{L} V_R^{\min}}{1 - s_\mathrm{R} - s_\mathrm{L}} \\
  V_\mathrm{TO} &\leftarrow E_C \\
  e_T &\leftarrow 0 \\
  e_V &\leftarrow \dfrac{a_\mathrm{RH}}{K_\mathrm{RH}} V_\mathrm{RH} \\
  V_C &\leftarrow E_C
\end{aligned}
```

Initialization rejects $V_\mathrm{RH}$ outside $[V_R^{\min}, V_R^{\max}]$ and
$E_\mathrm{fd}$ outside its limits.

### Output Initialization

```math
\begin{aligned}
  V_\mathrm{ref} &\leftarrow e_V + V_C
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor | Units  | Description          | Note
--------|--------|----------------------|----------------
`efd`   | [p.u.] | Field-voltage output | $E_\mathrm{fd}$
`vr`    | [p.u.] | Regulator output     | $V_R$
`vrh`   | [p.u.] | Rheostat setting     | $V_\mathrm{RH}$
