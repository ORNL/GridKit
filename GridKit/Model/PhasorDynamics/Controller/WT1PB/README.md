# WT1PB

WT1PB is the WECC pitch-control model WT1P_B of type 1 and type 2 wind turbines
with active stall. A voltage dip lowers the mechanical power toward a minimum
for a time that depends on the depth of the dip.

## Notes

- $s$ is `Flag1` in Fig. 1. It is 1 for the time $T_F$ from the start of a dip
  below `Vt4` if $P_0$ is at least `Pset`, also when the voltage recovers
  earlier. A new dip counts after the voltage has recovered.
- $T_F$ follows the lowest voltage of the dip: `T1` below `Vt1`, `T2` below
  `Vt2`, `T3` below `Vt3`, and `T4` below `Vt4`.
- $P_0$ is the initial mechanical power and stays constant.
- An initial voltage below `Vt4` starts the reduction.
- The rating `mva` is not inherited from the generator.

## Block Diagram

![WT1PB pitch-control block diagram](../../../../../docs/Figures/PhasorDynamics/WT1PB/diagram.png)

Figure 1: WT1PB pitch-control model. Figure courtesy of the
[PowerWorld WT1PB model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Stabilizer%20WT1P_B.htm).

## Model Parameters

Symbol            | Units    | JSON   | Description                              | Typical Value | Note
------------------|----------|--------|------------------------------------------|---------------|----------------
$S^\mathrm{base}$ | [MVA]    | `mva`  | Component power base                     | 100.0         |
$T_R$             | [s]      | `Tr`   | Voltage transducer time constant         | 0.02          |
$r^{\max}$        | [p.u./s] | `Rmax` | Rate limit for increasing power          | 0.1           |
$r^{\min}$        | [p.u./s] | `Rmin` | Rate limit for decreasing power          | -0.3          | Negative
$T_\mathrm{lag}$  | [s]      | `T`    | Lag time constant                        | 0.1           | $T_1$ in Fig. 1
$P^{\min}$        | [p.u.]   | `Pmin` | Minimum power setting                    | 0.3           | Component base
$P_\mathrm{set}$  | [p.u.]   | `Pset` | Initial power that enables the reduction | 0.9           | Component base
$V_1$             | [p.u.]   | `Vt1`  | Voltage point 1                          | 0.2           |
$T_1$             | [s]      | `T1`   | Duration at voltage point 1              | 1.5           |
$V_2$             | [p.u.]   | `Vt2`  | Voltage point 2                          | 0.4           |
$T_2$             | [s]      | `T2`   | Duration at voltage point 2              | 1.2           |
$V_3$             | [p.u.]   | `Vt3`  | Voltage point 3                          | 0.6           |
$T_3$             | [s]      | `T3`   | Duration at voltage point 3              | 1.0           |
$V_4$             | [p.u.]   | `Vt4`  | Voltage point 4                          | 0.85          |
$T_4$             | [s]      | `T4`   | Duration at voltage point 4              | 0.8           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_\mathrm{lag}, T_1, T_2, T_3, T_4\} \\
  S^\mathrm{base} &> 0 \\
  r^{\min} &< 0 < r^{\max} \\
  0 &< V_1 < V_2 < V_3 < V_4 < 1
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  \tau &= 5 \times 10^{-3} \\
  T_s &= 5 \times 10^{-3}
\end{aligned}
```

## Model Ports

Name    | Port   | Init  | Description
--------|--------|-------|----------------------------------
`bus`   | Bus    | Known | Terminal bus voltage
`pmech` | Output | Known | Mechanical power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol             | Units  | Description                        | Note
-------------------|--------|------------------------------------|---------------------------------------
$V_\mathrm{tfilt}$ | [p.u.] | Filtered terminal voltage          |
$V_\mathrm{dip}$   | [p.u.] | Lowest filtered voltage of the dip |
$x_T$              | [s]    | Time since the start of the dip    |
$s$                | [-]    | Power reduction flag               | `Flag1` in Fig. 1
$x_P$              | [p.u.] | Power integrator                   | Component base
$P_\mathrm{m}$     | [p.u.] | Mechanical power                   | System base; published through `pmech`

#### Algebraic

None.

### External Variables

#### Differential

None.

#### Algebraic

Symbol | Units  | Description                           | Note
-------|--------|---------------------------------------|----------
$V_r$  | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$  | [p.u.] | Terminal voltage, imaginary component | Bus input

## Model Equations

Functions: [`below`](../../../../CommonMath.md#below), [`clamp`](../../../../CommonMath.md#clamp), [`latch`](../../../../CommonMath.md#latch), [`min`](../../../../CommonMath.md#minimum), [`sigmoid`](../../../../CommonMath.md#logistic-function).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  s_P &= \begin{cases} 1 & P_0 \ge P_\mathrm{set} \\
  0 & \text{otherwise} \end{cases} \\
  p &= s_P\,\sigma\left(\dfrac{1}{1 - V_4}(V_4 - V_\mathrm{tfilt})\right) \\
  T_F &= T_4 + (T_3 - T_4)\,\text{below}(V_\mathrm{dip};\, V_3) + (T_2 - T_3)\,\text{below}(V_\mathrm{dip};\, V_2) + (T_1 - T_2)\,\text{below}(V_\mathrm{dip};\, V_1) \\
  s_\mathrm{dip} &= 1 - \text{below}\left(p;\, \tfrac{1}{4}\right)\,\text{below}\left(s;\, \tfrac{1}{4}\right)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_\mathrm{tfilt} + \dfrac{1}{T_R}(E_C - V_\mathrm{tfilt}) \\
  0 &= -\dot{V}_\mathrm{dip} + \dfrac{1}{\tau}\left[(1 - s_\mathrm{dip})V_\mathrm{tfilt} + s_\mathrm{dip}\,\text{min}(V_\mathrm{tfilt}, V_\mathrm{dip}) - V_\mathrm{dip}\right] \\
  0 &= -\dot{x}_T + s_\mathrm{dip} - \dfrac{1}{\tau}(1 - s_\mathrm{dip})x_T \\
  0 &= -\dot{s} + \dfrac{1}{T_s}\text{latch}\left(s, p, \sigma\left(\dfrac{x_T}{T_F} - 1\right)\right) \\
  0 &= -\dot{x}_P + \text{clamp}\left(P_0 + s(P^{\min} - P_0) - k_\mathrm{base}P_\mathrm{m};\, r^{\min}, r^{\max}\right) \\
  0 &= -\dot{P}_\mathrm{m} + \dfrac{1}{T_\mathrm{lag}}\left(\dfrac{x_P}{k_\mathrm{base}} - P_\mathrm{m}\right)
\end{aligned}
```

#### Algebraic

None.

### External Equations

None.

## Initialization

### Initial Values

Symbol         | Units  | JSON    | Description             | Default
---------------|--------|---------|-------------------------|--------
$P_\mathrm{m}$ | [p.u.] | `pmech` | Mechanical power output |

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
  V_\mathrm{tfilt} &\leftarrow E_C \\
  V_\mathrm{dip} &\leftarrow V_\mathrm{tfilt} \\
  x_T &\leftarrow 0 \\
  s &\leftarrow 0 \\
  P_0 &\leftarrow k_\mathrm{base}P_\mathrm{m} \\
  x_P &\leftarrow P_0
\end{aligned}
```

## Monitors

Monitor  | Units  | Description               | Note
---------|--------|---------------------------|-----------------------------
`pmech`  | [p.u.] | Mechanical power output   | $P_\mathrm{m}$ (system base)
`flag`   | [-]    | Power reduction flag      | $s$
`vtfilt` | [p.u.] | Filtered terminal voltage | $V_\mathrm{tfilt}$
