# STAB4

STAB4 is a power-sensitive stabilizer with a watt transducer, a reset block,
two lead-lag blocks, two lags, and an output limit.

## Notes

None.

## Block Diagram

![STAB4 stabilizer block diagram](../../../../../docs/Figures/PhasorDynamics/STAB4/diagram.png)

Figure 1: STAB4 stabilizer model. Figure courtesy of the
[PowerWorld STAB4 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Stabilizer%20STAB4.htm).

## Model Parameters

Symbol            | Units  | JSON  | Description                               | Typical Value | Note
------------------|--------|-------|-------------------------------------------|---------------|-----
$S^\mathrm{mach}$ | [MVA]  | `mva` | Machine power base                        | 100.0         |
$K_X$             | [s]    | `Kx`  | Reset block gain                          | 1.0           |
$T_T$             | [s]    | `Tt`  | Watt transducer time constant             | 0.02          |
$T_{X1}$          | [s]    | `Tx1` | First lead-lag denominator time constant  | 0.05          |
$T_{X2}$          | [s]    | `Tx2` | Reset block time constant                 | 2.0           |
$T_A$             | [s]    | `Ta`  | First lead-lag numerator time constant    | 0.1           |
$T_B$             | [s]    | `Tb`  | Second lead-lag numerator time constant   | 0.1           |
$T_C$             | [s]    | `Tc`  | Second lead-lag denominator time constant | 0.05          |
$T_D$             | [s]    | `Td`  | First output lag time constant            | 0.02          |
$T_E$             | [s]    | `Te`  | Second output lag time constant           | 0.02          |
$L_1$             | [p.u.] | `L1`  | Minimum stabilizer output                 | -0.05         |
$L_2$             | [p.u.] | `L2`  | Maximum stabilizer output                 | 0.05          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_T, T_{X1}, T_{X2}, T_C, T_D, T_E\} \\
  S^\mathrm{mach} &> 0 \\
  T_A, T_B &\ge 0 \\
  L_1 &\le 0 \le L_2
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

Symbol | Units  | Description                 | Note
-------|--------|-----------------------------|----------------------------------
$x_1$  | [p.u.] | Measured electrical power   | State 1 in Fig. 1; component base
$x_2$  | [p.u.] | Reset block state           | State 2 in Fig. 1; component base
$x_3$  | [p.u.] | First lead-lag state        | State 3 in Fig. 1
$x_4$  | [p.u.] | Second lead-lag state       | State 4 in Fig. 1
$x_5$  | [p.u.] | First output lag state      | State 5 in Fig. 1
$x_6$  | [p.u.] | Unlimited stabilizer signal | State 6 in Fig. 1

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

Functions: [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  v_1 &= \dfrac{K_X}{T_{X2}}(x_1 - P^\mathrm{ref} - x_2) \\
  v_2 &= \text{leadlag}(v_1, x_3; T_A, T_{X1}) \\
  v_3 &= \text{leadlag}(v_2, x_4; T_B, T_C)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_1 + \dfrac{1}{T_T}(k_\mathrm{base} P_\mathrm{e} - x_1) \\
  0 &= -\dot{x}_2 + \dfrac{1}{T_{X2}}(x_1 - P^\mathrm{ref} - x_2) \\
  0 &= -\dot{x}_3 + \dfrac{1}{T_{X1}}(v_1 - x_3) \\
  0 &= -\dot{x}_4 + \dfrac{1}{T_C}(v_2 - x_4) \\
  0 &= -\dot{x}_5 + \dfrac{1}{T_D}(v_3 - x_5) \\
  0 &= -\dot{x}_6 + \dfrac{1}{T_E}(x_5 - x_6)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_\mathrm{ss} + \text{clamp}(x_6;\, L_1, L_2)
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
  v_1 &\leftarrow \dfrac{K_X}{T_{X2}}(x_1 - P^\mathrm{ref} - x_2) \\
  x_3 &\leftarrow v_1 \\
  v_2 &\leftarrow x_3 \\
  x_4 &\leftarrow v_2 \\
  v_3 &\leftarrow x_4 \\
  x_5 &\leftarrow v_3 \\
  x_6 &\leftarrow x_5
\end{aligned}
```

## Monitors

Monitor | Units  | Description               | Note
--------|--------|---------------------------|----------------
`vss`   | [p.u.] | Limited stabilizer signal | $V_\mathrm{ss}$
