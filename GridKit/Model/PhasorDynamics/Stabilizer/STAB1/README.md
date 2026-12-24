# STAB1

STAB1 is a speed-sensitive stabilizer with a washout, two lead-lag blocks, and
a symmetric output limit.

## Notes

- The lead time constants of Fig. 1 are given as ratios to the lag time
  constants. A lag time constant raised to its floor keeps its ratio.

## Block Diagram

![STAB1 stabilizer block diagram](../../../../../docs/Figures/PhasorDynamics/STAB1/diagram.png)

Figure 1: STAB1 stabilizer model. Figure courtesy of the
[PowerWorld STAB1 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Stabilizer%20STAB1.htm).

## Model Parameters

Symbol                          | Units  | JSON    | Description                               | Typical Value | Note
--------------------------------|--------|---------|-------------------------------------------|---------------|-----
$\left(\dfrac{K}{T}\right)$     | [1/s]  | `K_T`   | Washout gain over its time constant       | 2.0           |
$T$                             | [s]    | `T`     | Washout time constant                     | 10.0          |
$\left(\dfrac{T_1}{T_3}\right)$ | [-]    | `T1_T3` | First lead-lag time constant ratio        | 6.0           |
$T_3$                           | [s]    | `T3`    | First lead-lag denominator time constant  | 0.025         |
$\left(\dfrac{T_2}{T_4}\right)$ | [-]    | `T2_T4` | Second lead-lag time constant ratio       | 6.0           |
$T_4$                           | [s]    | `T4`    | Second lead-lag denominator time constant | 0.025         |
$H^\mathrm{lim}$                | [p.u.] | `Hlim`  | Stabilizer output limit                   | 0.1           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T, T_3, T_4\} \\
  \left(\dfrac{T_1}{T_3}\right), \left(\dfrac{T_2}{T_4}\right), H^\mathrm{lim} &\ge 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

None.

## Model Ports

Name     | Port   | Init  | Description
---------|--------|-------|----------------------------------
`speed`  | Input  | Known | Machine speed deviation; required
`output` | Output | Known | Limited stabilizer signal

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description           | Note
-------|--------|-----------------------|------------------
$x_1$  | [p.u.] | Washout state         | State 1 in Fig. 1
$x_2$  | [p.u.] | First lead-lag state  | State 2 in Fig. 1
$x_3$  | [p.u.] | Second lead-lag state | State 3 in Fig. 1

#### Algebraic

Symbol          | Units  | Description               | Note
----------------|--------|---------------------------|---------------------------
$V_\mathrm{ss}$ | [p.u.] | Limited stabilizer signal | Published through `output`

### External Variables

#### Differential

None.

#### Algebraic

Symbol   | Units  | Description             | Note
---------|--------|-------------------------|--------------------
$\omega$ | [p.u.] | Machine speed deviation | Signal port `speed`

## Model Equations

Functions: [`clamp`](../../../../CommonMath.md#clamp).

```math
\begin{aligned}
  v_1 &= \left(\dfrac{K}{T}\right)(\omega - x_1) \\
  v_2 &= x_2 + \left(\dfrac{T_1}{T_3}\right)(v_1 - x_2) \\
  v_3 &= x_3 + \left(\dfrac{T_2}{T_4}\right)(v_2 - x_3)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_1 + \dfrac{1}{T}(\omega - x_1) \\
  0 &= -\dot{x}_2 + \dfrac{1}{T_3}(v_1 - x_2) \\
  0 &= -\dot{x}_3 + \dfrac{1}{T_4}(v_2 - x_3)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_\mathrm{ss} + \text{clamp}(v_3;\, -H^\mathrm{lim}, H^\mathrm{lim})
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol          | Units  | JSON     | Description               | Default
----------------|--------|----------|---------------------------|--------
$V_\mathrm{ss}$ | [p.u.] | `output` | Limited stabilizer signal |
$\omega$        | [p.u.] | `speed`  | Machine speed deviation   | 0.0

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  x_1 &\leftarrow \omega \\
  v_1 &\leftarrow 0 \\
  x_2 &\leftarrow 0 \\
  v_2 &\leftarrow 0 \\
  x_3 &\leftarrow 0
\end{aligned}
```

## Monitors

Monitor | Units  | Description               | Note
--------|--------|---------------------------|----------------
`vss`   | [p.u.] | Limited stabilizer signal | $V_\mathrm{ss}$
