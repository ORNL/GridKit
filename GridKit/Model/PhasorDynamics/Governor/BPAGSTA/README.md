# BPAGSTA

BPAGSTA is the BPA type S steam governor with a rate- and position-limited
valve and a nonreheat type A turbine.

## Notes

- `pref` is $P_0$ in Fig. 1. `mva` is the base of the per-unit limits.
- PowerWorld lists no parameter names for this model. The names follow the
  labels of Fig. 1.

## Block Diagram

![BPAGSTA governor block diagram](../../../../../docs/Figures/PhasorDynamics/BPAGSTA/diagram.png)

Figure 1: BPAGSTA governor model. Figure courtesy of the
[PowerWorld BPAGSTA model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20BPA%20GSTA.htm).

## Model Parameters

Symbol                  | Units    | JSON    | Description                 | Typical Value | Note
------------------------|----------|---------|-----------------------------|---------------|--------------------
$S^\mathrm{base}$       | [MVA]    | `mva`   | Component power base        | 100.0         |
$K_1$                   | [p.u.]   | `K1`    | Governor gain               | 20.0          | Reciprocal of droop
$T_1$                   | [s]      | `T1`    | Governor lag time constant  | 0.2           |
$T_2$                   | [s]      | `T2`    | Governor lead time constant | 0.0           |
$T_3$                   | [s]      | `T3`    | Servo time constant         | 0.1           |
$\dot{P}^\mathrm{up}$   | [p.u./s] | `Pup`   | Maximum valve opening rate  | 0.1           |
$\dot{P}^\mathrm{down}$ | [p.u./s] | `Pdown` | Maximum valve closing rate  | -0.2          | Negative
$P^{\max}$              | [p.u.]   | `Pmax`  | Maximum valve power         | 1.0           |
$P^{\min}$              | [p.u.]   | `Pmin`  | Minimum valve power         | 0.0           |
$T_\mathrm{CH}$         | [s]      | `Tch`   | Steam chest time constant   | 0.3           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_1, T_3, T_\mathrm{CH}\} \\
  S^\mathrm{base} &> 0 \\
  K_1, T_2 &\ge 0 \\
  \dot{P}^\mathrm{down} &< 0 < \dot{P}^\mathrm{up} \\
  P^{\min} &\le P^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}}
\end{aligned}
```

## Model Ports

Name    | Port   | Init  | Description
--------|--------|-------|----------------------------------
`speed` | Input  | Known | Machine speed deviation
`pref`  | Input  | Known | Active-power reference
`paux`  | Input  | Known | Auxiliary power input
`pmech` | Output | Known | Mechanical power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description             | Note
----------------|--------|-------------------------|----------------------------------
$P_\mathrm{GV}$ | [p.u.] | Valve power             | State 2 in Fig. 1; component base
$x_\mathrm{LL}$ | [p.u.] | Governor lead-lag state | State 3 in Fig. 1; component base
$y_1$           | [p.u.] | Steam chest power       | State 1 in Fig. 1; component base

#### Algebraic

Symbol         | Units  | Description      | Note
---------------|--------|------------------|---------------------------------------
$P_\mathrm{m}$ | [p.u.] | Mechanical power | System base; published through `pmech`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description             | Note
-----------------|--------|-------------------------|--------------------------------
$\omega$         | [p.u.] | Machine speed deviation | Signal port `speed`
$P^\mathrm{ref}$ | [p.u.] | Active-power reference  | Signal port `pref`; system base
$P^\mathrm{aux}$ | [p.u.] | Auxiliary power input   | Signal port `paux`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag).

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{P}_\mathrm{GV} + \text{antiwindup}\left(P_\mathrm{GV}, \text{clamp}\left(\dfrac{1}{T_3}\left[k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - \text{leadlag}(K_1\omega, x_\mathrm{LL}; T_2, T_1) - P_\mathrm{GV}\right];\, \dot{P}^\mathrm{down}, \dot{P}^\mathrm{up}\right);\, P^{\min}, P^{\max}\right) \\
  0 &= -\dot{x}_\mathrm{LL} + \dfrac{1}{T_1}(K_1\omega - x_\mathrm{LL}) \\
  0 &= -\dot{y}_1 + \dfrac{1}{T_\mathrm{CH}}(P_\mathrm{GV} - y_1)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{base} P_\mathrm{m} + y_1
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol           | Units  | JSON    | Description             | Default
-----------------|--------|---------|-------------------------|--------
$P_\mathrm{m}$   | [p.u.] | `pmech` | Mechanical power output |
$\omega$         | [p.u.] | `speed` | Machine speed deviation | 0.0
$P^\mathrm{aux}$ | [p.u.] | `paux`  | Auxiliary power input   | 0.0
$P^\mathrm{ref}$ | [p.u.] | `pref`  | Active-power reference  | 0.0

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  x_\mathrm{LL} &\leftarrow K_1\omega \\
  P_\mathrm{GV} &\leftarrow \min\left(\max\left(k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - x_\mathrm{LL}, P^{\min}\right), P^{\max}\right) \\
  y_1 &\leftarrow P_\mathrm{GV}
\end{aligned}
```

A limited state starts within its limits.

## Monitors

Monitor | Units  | Description             | Note
--------|--------|-------------------------|---------------------------------
`pmech` | [p.u.] | Mechanical power output | $P_\mathrm{m}$ (system base)
`valve` | [p.u.] | Valve power             | $P_\mathrm{GV}$ (component base)
