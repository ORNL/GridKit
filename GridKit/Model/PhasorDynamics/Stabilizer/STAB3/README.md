# STAB3

STAB3 is a power-sensitive stabilizer with a watt transducer, a lag, a reset
block, and a symmetric output limit.

## Notes

None.

## Block Diagram

![STAB3 stabilizer block diagram](../../../../../docs/Figures/PhasorDynamics/STAB3/diagram.png)

Figure 1: STAB3 stabilizer model. Figure courtesy of the
[PowerWorld STAB3 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Stabilizer%20STAB3.htm).

## Model Parameters

Symbol            | Units  | JSON   | Description                   | Typical Value | Note
------------------|--------|--------|-------------------------------|---------------|-----
$S^\mathrm{mach}$ | [MVA]  | `mva`  | Machine power base            | 100.0         |
$T_T$             | [s]    | `Tt`   | Watt transducer time constant | 0.02          |
$T_{X1}$          | [s]    | `Tx1`  | Lag time constant             | 0.15          |
$T_{X2}$          | [s]    | `Tx2`  | Reset block time constant     | 2.0           |
$K_X$             | [s]    | `Kx`   | Reset block gain              | 1.0           |
$V^\mathrm{lim}$  | [p.u.] | `Vlim` | Stabilizer output limit       | 0.05          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_T, T_{X1}, T_{X2}\} \\
  S^\mathrm{mach} &> 0 \\
  V^\mathrm{lim} &\ge 0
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

Symbol | Units  | Description               | Note
-------|--------|---------------------------|----------------------------------
$x_1$  | [p.u.] | Measured electrical power | State 1 in Fig. 1; component base
$x_2$  | [p.u.] | Lag state                 | State 2 in Fig. 1; component base
$x_3$  | [p.u.] | Reset block state         | State 3 in Fig. 1; component base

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

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_1 + \dfrac{1}{T_T}(k_\mathrm{base} P_\mathrm{e} - x_1) \\
  0 &= -\dot{x}_2 + \dfrac{1}{T_{X1}}(x_1 - P^\mathrm{ref} - x_2) \\
  0 &= -\dot{x}_3 + \dfrac{1}{T_{X2}}(x_2 - x_3)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_\mathrm{ss} + \text{clamp}\left(\dfrac{K_X}{T_{X2}}(x_3 - x_2);\, -V^\mathrm{lim}, V^\mathrm{lim}\right)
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
  P^\mathrm{ref} &\leftarrow k_\mathrm{base} P_\mathrm{e} \\
  x_2 &\leftarrow x_1 - P^\mathrm{ref} \\
  x_3 &\leftarrow x_2
\end{aligned}
```

## Monitors

Monitor | Units  | Description               | Note
--------|--------|---------------------------|----------------
`vss`   | [p.u.] | Limited stabilizer signal | $V_\mathrm{ss}$
