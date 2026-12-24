# TGOV3

TGOV3 is a modified IEEE type 1 speed-governor model with a rate- and
position-limited valve, a steam bowl, a reheater with a pressure limit, an
intercept valve for fast valving, and a crossover stage.

## Notes

- The intercept valve position is the input `ivalve`, 1 when unattached. The
  timed closing and reopening of PowerWorld (`Ta`, `Tb`, `Tc`) is not modeled.
- The `dbL`/`dbH` speed deadband is part of TGOV3D only and is inactive when
  both are zero.
- The curve gives the intercept valve flow at unit reheater pressure. All
  points zero select the published characteristic through (0, 0), (0.3, 0.8)
  and (1, 1).
- The valve limits act on the valve integrator without windup.

## Block Diagram

![TGOV3 governor block diagram](../../../../../docs/Figures/PhasorDynamics/TGOV3/diagram.png)

Figure 1: TGOV3 governor model. Figure courtesy of the
[PowerWorld TGOV3 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20TGOV3%20and%20TGOV3D.htm).

## Model Parameters

Symbol                | Units    | JSON    | Description                                | Typical Value | Note
----------------------|----------|---------|--------------------------------------------|---------------|---------------------------------
$T^\mathrm{rate}$     | [MW]     | `Trate` | Turbine-rating power base                  | 100.0         | Required
$K$                   | [p.u.]   | `K`     | Governor gain, reciprocal of droop         | 20.0          |
$T_1$                 | [s]      | `T1`    | Governor lag time constant                 | 0.2           |
$T_2$                 | [s]      | `T2`    | Governor lead time constant                | 0.0           |
$T_3$                 | [s]      | `T3`    | Valve positioner time constant             | 0.1           |
$U_\mathrm{o}$        | [p.u./s] | `Uo`    | Maximum valve opening velocity             | 0.1           |
$U_\mathrm{c}$        | [p.u./s] | `Uc`    | Maximum valve closing velocity             | -0.2          |
$P^{\max}$            | [p.u.]   | `Pmax`  | Maximum valve opening                      | 1.0           |
$P^{\min}$            | [p.u.]   | `Pmin`  | Minimum valve opening                      | 0.0           |
$T_4$                 | [s]      | `T4`    | Steam bowl time constant                   | 0.3           |
$K_1$                 | [p.u.]   | `K1`    | Power fraction of the steam bowl           | 0.3           |
$T_5$                 | [s]      | `T5`    | Reheater time constant                     | 8.0           |
$K_2$                 | [p.u.]   | `K2`    | Power fraction of the intercept valve flow | 0.4           |
$T_6$                 | [s]      | `T6`    | Crossover time constant                    | 0.4           |
$K_3$                 | [p.u.]   | `K3`    | Power fraction of the crossover            | 0.3           |
$P_\mathrm{R}^{\max}$ | [p.u.]   | `Prmax` | Maximum reheater pressure                  | 1.1           |
$G_V^{(1)}$           | [p.u.]   | `Gv1`   | Intercept valve curve position point 1     | 0.0           | All points zero: published curve
$P_\mathrm{GV}^{(1)}$ | [p.u.]   | `Pgv1`  | Intercept valve curve flow point 1         | 0.0           |
$G_V^{(2)}$           | [p.u.]   | `Gv2`   | Intercept valve curve position point 2     | 0.0           |
$P_\mathrm{GV}^{(2)}$ | [p.u.]   | `Pgv2`  | Intercept valve curve flow point 2         | 0.0           |
$G_V^{(3)}$           | [p.u.]   | `Gv3`   | Intercept valve curve position point 3     | 0.0           |
$P_\mathrm{GV}^{(3)}$ | [p.u.]   | `Pgv3`  | Intercept valve curve flow point 3         | 0.0           |
$G_V^{(4)}$           | [p.u.]   | `Gv4`   | Intercept valve curve position point 4     | 0.0           |
$P_\mathrm{GV}^{(4)}$ | [p.u.]   | `Pgv4`  | Intercept valve curve flow point 4         | 0.0           |
$G_V^{(5)}$           | [p.u.]   | `Gv5`   | Intercept valve curve position point 5     | 0.0           |
$P_\mathrm{GV}^{(5)}$ | [p.u.]   | `Pgv5`  | Intercept valve curve flow point 5         | 0.0           |
$G_V^{(6)}$           | [p.u.]   | `Gv6`   | Intercept valve curve position point 6     | 0.0           |
$P_\mathrm{GV}^{(6)}$ | [p.u.]   | `Pgv6`  | Intercept valve curve flow point 6         | 0.0           |
$D_\mathrm{H}$        | [p.u.]   | `dbH`   | Speed deadband upper limit                 | 0.0           | TGOV3D
$D_\mathrm{L}$        | [p.u.]   | `dbL`   | Speed deadband lower limit                 | 0.0           | TGOV3D

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_1, T_3, T_4, T_5, T_6\} \\
  T^\mathrm{rate} &> 0 \\
  K, T_2 &\ge 0 \\
  U_\mathrm{c} &< 0 < U_\mathrm{o} \\
  P^{\min} &\le P^{\max} \\
  K_\Sigma &> 0 \\
  P_\mathrm{R}^{\max} &> 0 \\
  D_\mathrm{L} &\le 0 \le D_\mathrm{H} \\
  G_V^{(k)} &< G_V^{(k+1)} \quad k \in \{1, \ldots, 5\},\ \text{curve supplied} \\
  0 &\le P_\mathrm{GV}^{(k)} \le P_\mathrm{GV}^{(k+1)} \quad k \in \{1, \ldots, 5\} \\
  P_\mathrm{GV}^{(6)} &> 0 \quad \text{curve supplied}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{T^\mathrm{rate}} \\
  K_\Sigma &= K_1 + K_2 + K_3 \\
  N_\mathrm{V}(x) &= P_\mathrm{GV}^{(1)} + \displaystyle\sum_{k=1}^{5} \text{linseg}\left(x;\, G_V^{(k)}, G_V^{(k+1)}, P_\mathrm{GV}^{(k+1)} - P_\mathrm{GV}^{(k)}\right)
\end{aligned}
```

## Model Ports

Name     | Port   | Init    | Description
---------|--------|---------|----------------------------------
`speed`  | Input  | Known   | Machine speed deviation
`ivalve` | Input  | Known   | Intercept valve position
`pref`   | Input  | Unknown | Active-power reference
`paux`   | Input  | Known   | Auxiliary power input
`pmech`  | Output | Known   | Mechanical power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description             | Note
----------------|--------|-------------------------|----------------------------------
$x_\mathrm{LL}$ | [p.u.] | Governor lead-lag state | State 1 in Fig. 1; component base
$P_\mathrm{v}$  | [p.u.] | Valve opening           | State 2 in Fig. 1; component base
$P_4$           | [p.u.] | Steam bowl power        | State 3 in Fig. 1; component base
$P_\mathrm{R}$  | [p.u.] | Reheater pressure       | State 4 in Fig. 1; component base
$P_6$           | [p.u.] | Crossover power         | State 5 in Fig. 1; component base

#### Algebraic

Symbol          | Units  | Description          | Note
----------------|--------|----------------------|---------------------------------------
$F_\mathrm{IV}$ | [p.u.] | Intercept valve flow | Component base
$P_\mathrm{m}$  | [p.u.] | Mechanical power     | System base; published through `pmech`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description              | Note
-----------------|--------|--------------------------|-------------------------------------------
$\omega$         | [p.u.] | Machine speed deviation  | Signal port `speed`
$v$              | [p.u.] | Intercept valve position | Signal port `ivalve`; 1 = open, 0 = closed
$P^\mathrm{ref}$ | [p.u.] | Active-power reference   | Signal port `pref`; system base
$P^\mathrm{aux}$ | [p.u.] | Auxiliary power input    | Signal port `paux`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  \omega_\mathrm{db} &= \text{deadband2}(K\omega;\, K D_\mathrm{L}, K D_\mathrm{H}) \\
  C_\mathrm{v} &= \text{leadlag}(\omega_\mathrm{db}, x_\mathrm{LL}; T_2, T_1)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_\mathrm{LL} + \dfrac{1}{T_1}(\omega_\mathrm{db} - x_\mathrm{LL}) \\
  0 &= -\dot{P}_\mathrm{v} + \text{antiwindup}\left(P_\mathrm{v}, \text{clamp}\left(\dfrac{1}{T_3}\left[k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - C_\mathrm{v} - P_\mathrm{v}\right];\, U_\mathrm{c}, U_\mathrm{o}\right);\, P^{\min}, P^{\max}\right) \\
  0 &= -\dot{P}_4 + \dfrac{1}{T_4}(P_\mathrm{v} - P_4) \\
  0 &= -\dot{P}_\mathrm{R} + \dfrac{1}{T_5}\text{antiwindup}(P_\mathrm{R}, P_4 - F_\mathrm{IV};\, 0, P_\mathrm{R}^{\max}) \\
  0 &= -\dot{P}_6 + \dfrac{1}{T_6}(F_\mathrm{IV} - P_6)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -F_\mathrm{IV} + P_\mathrm{R} N_\mathrm{V}(v) \\
  0 &= -k_\mathrm{base} P_\mathrm{m} + K_1 P_4 + K_2 F_\mathrm{IV} + K_3 P_6
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  P_\mathrm{m} &\leftarrow \text{mechanical power} \\
  \omega &\leftarrow \text{machine speed deviation or 0} \\
  v &\leftarrow \text{intercept valve position or 1.0} \\
  P^\mathrm{aux} &\leftarrow \text{auxiliary power input or 0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  P_\mathrm{v} &\leftarrow \dfrac{k_\mathrm{base}}{K_\Sigma}P_\mathrm{m} \\
  P_4 &\leftarrow P_\mathrm{v} \\
  P_6 &\leftarrow P_\mathrm{v} \\
  F_\mathrm{IV} &\leftarrow P_\mathrm{v} \\
  n_\mathrm{V} &\leftarrow N_\mathrm{V}(v) \\
  P_\mathrm{R} &\leftarrow \dfrac{F_\mathrm{IV}}{n_\mathrm{V}} \\
  x_\mathrm{LL} &\leftarrow \text{deadband2}(K\omega;\, K D_\mathrm{L}, K D_\mathrm{H})
\end{aligned}
```

Initialization rejects $P_\mathrm{v}$ outside $[P^{\min}, P^{\max}]$, a closed
intercept valve, and $P_\mathrm{R}$ outside $[0, P_\mathrm{R}^{\max}]$.

### Output Initialization

```math
\begin{aligned}
  P^\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}\left[P_\mathrm{v} + x_\mathrm{LL} + T_3\,\text{clamp}^{-1}(0;\, U_\mathrm{c}, U_\mathrm{o})\right] - P^\mathrm{aux}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor  | Units  | Description             | Note
---------|--------|-------------------------|--------------------------------
`pmech`  | [p.u.] | Mechanical power output | $P_\mathrm{m}$ (system base)
`valve`  | [p.u.] | Valve opening           | $P_\mathrm{v}$ (component base)
`reheat` | [p.u.] | Reheater pressure       | $P_\mathrm{R}$ (component base)
