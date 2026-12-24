# STAB2A

STAB2A is a power-sensitive stabilizer with three washout stages, a parallel
lag and gain, a double output lag, and a symmetric output limit.

## Notes

None.

## Block Diagram

![STAB2A stabilizer block diagram](../../../../../docs/Figures/PhasorDynamics/STAB2A/diagram.png)

Figure 1: STAB2A stabilizer model. Figure courtesy of the
[PowerWorld STAB2A model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Stabilizer%20STAB2A.htm).

## Model Parameters

Symbol            | Units  | JSON   | Description              | Typical Value | Note
------------------|--------|--------|--------------------------|---------------|-----
$S^\mathrm{mach}$ | [MVA]  | `mva`  | Machine power base       | 100.0         |
$K_2$             | [p.u.] | `K2`   | Washout gain             | 1.0           |
$T_2$             | [s]    | `T2`   | Washout time constant    | 4.0           |
$K_3$             | [p.u.] | `K3`   | Lag path gain            | 1.0           |
$T_3$             | [s]    | `T3`   | Lag path time constant   | 2.0           |
$K_4$             | [p.u.] | `K4`   | Direct path gain         | 0.5           |
$K_5$             | [p.u.] | `K5`   | Output lag gain          | 1.0           |
$T_5$             | [s]    | `T5`   | Output lag time constant | 0.05          |
$H^\mathrm{lim}$  | [p.u.] | `Hlim` | Stabilizer output limit  | 0.05          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_3, T_5\} \\
  S^\mathrm{mach} &> 0 \\
  H^\mathrm{lim} &\ge 0 \\
  T_2 &> 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{mach}}
\end{aligned}
```

## Model Ports

Name     | Port   | Init  | Description
---------|--------|-------|-----------------------------------
`pelec`  | Input  | Known | Machine electrical power; required
`output` | Output | Known | Limited stabilizer signal

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description             | Note
-------|--------|-------------------------|----------------------------------
$x_1$  | [p.u.] | First washout state     | State 1 in Fig. 1; component base
$x_2$  | [p.u.] | Second washout state    | State 2 in Fig. 1; component base
$x_3$  | [p.u.] | Third washout state     | State 3 in Fig. 1; component base
$x_4$  | [p.u.] | Lag path state          | State 4 in Fig. 1
$x_5$  | [p.u.] | First output lag state  | State 5 in Fig. 1
$x_6$  | [p.u.] | Second output lag state | State 6 in Fig. 1

#### Algebraic

Symbol          | Units  | Description               | Note
----------------|--------|---------------------------|---------------------------
$V_\mathrm{ss}$ | [p.u.] | Limited stabilizer signal | Published through `output`

### External Variables

#### Differential

None.

#### Algebraic

Symbol         | Units  | Description              | Note
---------------|--------|--------------------------|---------------------------------
$P_\mathrm{e}$ | [p.u.] | Machine electrical power | Signal port `pelec`; system base

## Model Equations

Functions: [`clamp`](../../../../CommonMath.md#clamp).

```math
\begin{aligned}
  v_1 &= K_2(k_\mathrm{base} P_\mathrm{e} - x_1) \\
  v_2 &= K_2(v_1 - x_2) \\
  v_3 &= -K_2(v_2 - x_3)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_1 + \dfrac{1}{T_2}(k_\mathrm{base} P_\mathrm{e} - x_1) \\
  0 &= -\dot{x}_2 + \dfrac{1}{T_2}(v_1 - x_2) \\
  0 &= -\dot{x}_3 + \dfrac{1}{T_2}(v_2 - x_3) \\
  0 &= -\dot{x}_4 + \dfrac{1}{T_3}(K_3 v_3 - x_4) \\
  0 &= -\dot{x}_5 + \dfrac{1}{T_5}\left[K_5(x_4 + K_4 v_3) - x_5\right] \\
  0 &= -\dot{x}_6 + \dfrac{1}{T_5}(K_5 x_5 - x_6)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_\mathrm{ss} + \text{clamp}(x_6;\, -H^\mathrm{lim}, H^\mathrm{lim})
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol          | Units  | JSON     | Description               | Default
----------------|--------|----------|---------------------------|--------
$V_\mathrm{ss}$ | [p.u.] | `output` | Limited stabilizer signal |
$P_\mathrm{e}$  | [p.u.] | `pelec`  | Machine electrical power  | 0.0

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  x_1 &\leftarrow k_\mathrm{base} P_\mathrm{e} \\
  v_1 &\leftarrow 0 \\
  x_2 &\leftarrow 0 \\
  v_2 &\leftarrow 0 \\
  x_3 &\leftarrow 0 \\
  v_3 &\leftarrow 0 \\
  x_4 &\leftarrow 0 \\
  x_5 &\leftarrow 0 \\
  x_6 &\leftarrow 0
\end{aligned}
```

## Monitors

Monitor | Units  | Description               | Note
--------|--------|---------------------------|----------------
`vss`   | [p.u.] | Limited stabilizer signal | $V_\mathrm{ss}$
