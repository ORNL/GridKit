# ESDC3A

ESDC3A is the IEEE DC3A excitation-system model, a DC commutator exciter whose
field is set by a motor-operated rheostat for small voltage errors and by raise
and lower contacts for large ones.

## Notes

None.

## Block Diagram

![ESDC3A exciter block diagram](../../../../../docs/Figures/PhasorDynamics/ESDC3A/diagram.png)

Figure 1: ESDC3A exciter model. Figure courtesy of the
[PowerWorld ESDC3A model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20ESDC3A.htm).

## Model Parameters

Symbol           | Units     | JSON     | Description                                             | Typical Value | Note
-----------------|-----------|----------|---------------------------------------------------------|---------------|-----
$T_R$            | [s]       | `Tr`     | Voltage transducer time constant                        | 0.0           |
$T_\mathrm{RH}$  | [s]       | `Trh`    | Rheostat full-range travel time                         | 120.0         |
$K_V$            | [p.u.]    | `Kv`     | Voltage-error threshold of the raise and lower contacts | 0.05          |
$V_R^{\max}$     | [p.u.]    | `Vrmax`  | Maximum regulator output                                | 5.0           |
$V_R^{\min}$     | [p.u.]    | `Vrmin`  | Minimum regulator output                                | 0.0           |
$T_E$            | [s]       | `Te`     | Exciter time constant                                   | 0.5           |
$K_E$            | [p.u.]    | `Ke`     | Exciter field resistance constant                       | 1.0           |
$E_1$            | [p.u.]    | `E1`     | First saturation voltage point                          | 3.375         |
$S_E(E_1)$       | [p.u.]    | `SE1`    | Saturation coefficient at E1                            | 0.267         |
$E_2$            | [p.u.]    | `E2`     | Second saturation voltage point                         | 3.15          |
$S_E(E_2)$       | [p.u.]    | `SE2`    | Saturation coefficient at E2                            | 0.068         |
$s_\mathrm{spd}$ | [boolean] | `Spdmlt` | Speed-multiplier flag                                   | `false`       |
$s_\mathrm{lim}$ | [boolean] | `exclim` | Exciter-voltage lower-limit flag                        | `true`        |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_E\} \\
  s_\mathrm{spd}, s_\mathrm{lim} &\in \{0, 1\} \\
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
`vref`  | Input  | Unknown | Voltage-control reference
`efd`   | Output | Known   | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description               | Note
----------------|--------|---------------------------|------------------
$V_E$           | [p.u.] | Exciter voltage           | State 1 in Fig. 1
$V_C$           | [p.u.] | Filtered terminal voltage | State 2 in Fig. 1
$V_\mathrm{RH}$ | [p.u.] | Rheostat setting          | State 3 in Fig. 1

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

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`below`](../../../../CommonMath.md#below), [`clamp`](../../../../CommonMath.md#clamp), [`qramp`](../../../../CommonMath.md#quadratic-ramp).

The lower-limit rule $\text{awmin}$ is defined in
[Appendix A](#appendix-a-lower-limit-antiwindup).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  s_\mathrm{R} &= \text{above}(e_V;\, K_V) \\
  s_\mathrm{L} &= \text{below}(e_V;\, -K_V) \\
  f_E &= \dfrac{1}{T_E}\left[V_R - K_E V_E - S_B\,\text{qramp}(V_E - S_A)\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_E + f_E + s_\mathrm{lim}\left[\text{awmin}(V_E, f_E;\, 0) - f_E\right] \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{V}_\mathrm{RH} + \text{antiwindup}\left(V_\mathrm{RH}, \dfrac{V_R^{\max} - V_R^{\min}}{K_V T_\mathrm{RH}}\,\text{clamp}(e_V;\, -K_V, K_V);\, V_R^{\min}, V_R^{\max}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + V_\mathrm{ref} - V_C \\
  0 &= -V_R + V_\mathrm{RH} + s_\mathrm{R}(V_R^{\max} - V_\mathrm{RH}) + s_\mathrm{L}(V_R^{\min} - V_\mathrm{RH}) \\
  0 &= -E_\mathrm{fd} + (1 + s_\mathrm{spd}\omega) V_E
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
  \omega &\leftarrow \text{machine speed deviation or 0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  V_E &\leftarrow \dfrac{E_\mathrm{fd}}{1 + s_\mathrm{spd}\omega} \\
  V_R &\leftarrow K_E V_E + S_B\,\text{qramp}(V_E - S_A) \\
  e_V &\leftarrow 0 \\
  s_\mathrm{R} &\leftarrow \text{above}(e_V;\, K_V) \\
  s_\mathrm{L} &\leftarrow \text{below}(e_V;\, -K_V) \\
  V_\mathrm{RH} &\leftarrow \dfrac{V_R - s_\mathrm{R} V_R^{\max} - s_\mathrm{L} V_R^{\min}}{1 - s_\mathrm{R} - s_\mathrm{L}} \\
  V_C &\leftarrow E_C
\end{aligned}
```

Initialization rejects $V_\mathrm{RH}$ outside $[V_R^{\min}, V_R^{\max}]$, and
negative $V_E$ when $s_\mathrm{lim} = 1$.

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
`ve`    | [p.u.] | Exciter voltage      | $V_E$
`vr`    | [p.u.] | Regulator output     | $V_R$
`vrh`   | [p.u.] | Rheostat setting     | $V_\mathrm{RH}$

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
