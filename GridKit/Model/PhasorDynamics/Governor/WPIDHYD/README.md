# WPIDHYD

WPIDHYD is the WPIDHY Woodward PID hydro turbine-governor model with a speed
deadband. It has electrical power droop, a rate-limited gate, a nonlinear gate
curve, and a linear penstock.

## Notes

- With `dbH` and `dbL` at zero the model equals WPIDHY.
- The smooth deadband is evaluated on the system frequency base
  $f^\mathrm{sys}$. It also acts on the turbine damping `D`, as in Fig. 1.
- `Reg` multiplies electrical power less the reference, so a negative value
  gives stable droop.
- $P^\mathrm{aux}$ enters with the sign of $P_\mathrm{e}$, opposite to
  $P^\mathrm{ref}$, as in Fig. 1.

## Block Diagram

![WPIDHYD governor block diagram](../../../../../docs/Figures/PhasorDynamics/WPIDHYD/diagram.png)

Figure 1: WPIDHYD governor model. Figure courtesy of the
[PowerWorld WPIDHYD model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20WPIDHY%20and%20WPIDHYD.htm).

## Model Parameters

Symbol            | Units    | JSON     | Description                         | Typical Value | Note
------------------|----------|----------|-------------------------------------|---------------|--------------------------
$T^\mathrm{rate}$ | [MW]     | `Trate`  | Turbine-rating power base           | 100.0         | Required
$T_\mathrm{reg}$  | [s]      | `Treg`   | Droop input time constant           | 0.1           |
$R_\mathrm{reg}$  | [p.u.]   | `Reg`    | Droop gain on electrical power      | -0.05         | Negative for stable droop
$K_P$             | [p.u.]   | `Kp`     | Proportional gain                   | 2.0           |
$K_I$             | [p.u./s] | `Ki`     | Integral gain                       | 0.2           |
$K_D$             | [s]      | `Kd`     | Derivative gain                     | 0.5           |
$T_A$             | [s]      | `Ta`     | High-frequency cutoff time constant | 0.05          |
$T_B$             | [s]      | `Tb`     | Gate servo time constant            | 0.1           |
$V^{\max}$        | [p.u./s] | `Velmax` | Maximum gate opening velocity       | 0.1           |
$V^{\min}$        | [p.u./s] | `Velmin` | Maximum gate closing velocity       | -0.1          | Negative
$G^{\max}$        | [p.u.]   | `Gmax`   | Maximum gate opening                | 1.0           |
$G^{\min}$        | [p.u.]   | `Gmin`   | Minimum gate opening                | 0.0           |
$T_W$             | [s]      | `Tw`     | Water inertia time constant         | 1.0           |
$P^{\max}$        | [p.u.]   | `Pmax`   | Maximum turbine power               | 1.0           |
$P^{\min}$        | [p.u.]   | `Pmin`   | Minimum turbine power               | 0.0           |
$D$               | [p.u.]   | `D`      | Turbine damping coefficient         | 0.0           |
$G_0$             | [p.u.]   | `G0`     | Gate opening at speed no load       | 0.1           |
$G_1$             | [p.u.]   | `G1`     | First intermediate gate opening     | 0.4           |
$P_1$             | [p.u.]   | `P1`     | Power at gate opening G1            | 0.4           |
$G_2$             | [p.u.]   | `G2`     | Second intermediate gate opening    | 0.8           |
$P_2$             | [p.u.]   | `P2`     | Power at gate opening G2            | 0.9           |
$P_3$             | [p.u.]   | `P3`     | Power at full gate opening          | 1.05          |
$D_H$             | [p.u.]   | `dbH`    | Upper speed deadband                | 0.0           |
$D_L$             | [p.u.]   | `dbL`    | Lower speed deadband                | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{reg}, T_A, T_B, T_W\} \\
  T^\mathrm{rate} &> 0 \\
  R_\mathrm{reg} &\ne 0 \\
  V^{\min} &< 0 < V^{\max} \\
  G^{\min} &< G^{\max} \le 1 \\
  P^{\min} &< P^{\max} \\
  G_0 &< G_1 < G_2 < 1 \\
  0 &\le P_1 \le P_2 \le P_3 \\
  D_L &\le 0 \le D_H
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{T^\mathrm{rate}}
\end{aligned}
```

## Model Ports

Name    | Port   | Init  | Description
--------|--------|-------|-----------------------------------
`speed` | Input  | Known | Machine speed deviation
`pelec` | Input  | Known | Machine electrical power; required
`pref`  | Input  | Known | Active-power reference
`paux`  | Input  | Known | Auxiliary power input
`pmech` | Output | Known | Mechanical power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol           | Units    | Description                     | Note
-----------------|----------|---------------------------------|----------------------------------
$x_T$            | [p.u.]   | Penstock state                  | State 1 in Fig. 1; component base
$x_\mathrm{reg}$ | [p.u.]   | Filtered power droop            | State 2 in Fig. 1
$x_1$            | [p.u.]   | First-lag error                 | State 3 in Fig. 1
$x_I$            | [p.u./s] | Integral of the first-lag error | State 4 in Fig. 1
$x_2$            | [p.u./s] | Second-lag controller output    | State 5 in Fig. 1
$v$              | [p.u./s] | Gate velocity demand            | State 6 in Fig. 1
$g$              | [p.u.]   | Gate position                   | State 7 in Fig. 1; component base

#### Algebraic

Symbol          | Units  | Description      | Note
----------------|--------|------------------|---------------------------------------
$P_\mathrm{GV}$ | [p.u.] | Gate-curve power | Component base
$P_\mathrm{m}$  | [p.u.] | Mechanical power | System base; published through `pmech`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description              | Note
-----------------|--------|--------------------------|---------------------------------
$\omega$         | [p.u.] | Machine speed deviation  | Signal port `speed`
$P_\mathrm{e}$   | [p.u.] | Machine electrical power | Signal port `pelec`; system base
$P^\mathrm{ref}$ | [p.u.] | Active-power reference   | Signal port `pref`; system base
$P^\mathrm{aux}$ | [p.u.] | Auxiliary power input    | Signal port `paux`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  \omega_\mathrm{db} &= \dfrac{1}{f^\mathrm{sys}}\text{deadband2}(f^\mathrm{sys}\omega;\, f^\mathrm{sys}D_L, f^\mathrm{sys}D_H) \\
  e &= x_\mathrm{reg} - \omega_\mathrm{db}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_T + \dfrac{2}{T_W}(P_\mathrm{GV} - x_T) \\
  0 &= -\dot{x}_\mathrm{reg} + \dfrac{1}{T_\mathrm{reg}}\left[R_\mathrm{reg}k_\mathrm{base}(P_\mathrm{e} - P^\mathrm{ref} + P^\mathrm{aux}) - x_\mathrm{reg}\right] \\
  0 &= -\dot{x}_1 + \dfrac{1}{T_A}(e - x_1) \\
  0 &= -\dot{x}_I + K_I x_1 \\
  0 &= -\dot{x}_2 + \dfrac{1}{T_A}\left[K_P x_1 + \dfrac{K_D}{T_A}(e - x_1) + x_I - x_2\right] \\
  0 &= -\dot{v} + \dfrac{1}{T_B}(x_2 - v) \\
  0 &= -\dot{g} + \text{antiwindup}\left(g, \text{clamp}(v;\, V^{\min}, V^{\max});\, G^{\min}, G^{\max}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -P_\mathrm{GV} + N_\mathrm{GV}(g) \\
  0 &= -k_\mathrm{base} P_\mathrm{m} + \text{clamp}\left(\text{leadlag}\left(P_\mathrm{GV}, x_T; -T_W, \tfrac{1}{2}T_W\right);\, P^{\min}, P^{\max}\right) - D\omega_\mathrm{db}
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol           | Units  | JSON    | Description              | Default
-----------------|--------|---------|--------------------------|--------
$P_\mathrm{m}$   | [p.u.] | `pmech` | Mechanical power output  |
$\omega$         | [p.u.] | `speed` | Machine speed deviation  | 0.0
$P_\mathrm{e}$   | [p.u.] | `pelec` | Machine electrical power | 0.0
$P^\mathrm{aux}$ | [p.u.] | `paux`  | Auxiliary power input    | 0.0
$P^\mathrm{ref}$ | [p.u.] | `pref`  | Active-power reference   | 0.0
$g$              | [p.u.] | `gate`  | Gate position            |

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  \omega_\mathrm{db} &\leftarrow \dfrac{1}{f^\mathrm{sys}}\text{deadband2}(f^\mathrm{sys}\omega;\, f^\mathrm{sys}D_L, f^\mathrm{sys}D_H) \\
  P_\mathrm{GV} &\leftarrow N_\mathrm{GV}(g) \\
  x_T &\leftarrow P_\mathrm{GV} \\
  v &\leftarrow 0 \\
  x_2 &\leftarrow 0 \\
  x_I &\leftarrow 0 \\
  x_\mathrm{reg} &\leftarrow R_\mathrm{reg}k_\mathrm{base}(P_\mathrm{e} - P^\mathrm{ref} + P^\mathrm{aux}) \\
  e &\leftarrow x_\mathrm{reg} - \omega_\mathrm{db} \\
  x_1 &\leftarrow e
\end{aligned}
```

## Monitors

Monitor    | Units    | Description             | Note
-----------|----------|-------------------------|-----------------------------
`pmech`    | [p.u.]   | Mechanical power output | $P_\mathrm{m}$ (system base)
`gate`     | [p.u.]   | Gate position           | $g$ (component base)
`velocity` | [p.u./s] | Gate velocity demand    | $v$

## Appendix A: Gate Curve

The gate curve $N_\mathrm{GV}$ passes through $(G_0, 0)$, $(G_1, P_1)$,
$(G_2, P_2)$, and $(1, P_3)$. It uses the smooth
[`linseg`](../../../../CommonMath.md#linear-segment).

```math
\begin{aligned}
  N_\mathrm{GV}(g) &=
    \text{linseg}(g;\, G_0, G_1, P_1)
    + \text{linseg}(g;\, G_1, G_2, P_2 - P_1)
    + \text{linseg}(g;\, G_2, 1, P_3 - P_2)
\end{aligned}
```
