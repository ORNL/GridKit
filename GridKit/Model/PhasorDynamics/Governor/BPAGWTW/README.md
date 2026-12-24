# BPAGWTW

BPAGWTW is the BPA type W hydro governor and turbine model with a second-order
speed droop, a power limit, and a linear penstock.

## Notes

- `pref` is $P_0$ in Fig. 1. `mva` is the base of `Pmax` and `Pmin`, which are
  $P_\mathrm{MAX}/100$ and $P_\mathrm{MIN}/100$ in Fig. 1.
- PowerWorld lists no parameter names for this model. The names follow the
  labels of Fig. 1.

## Block Diagram

![BPAGWTW governor block diagram](../../../../../docs/Figures/PhasorDynamics/BPAGWTW/diagram.png)

Figure 1: BPAGWTW governor model. Figure courtesy of the
[PowerWorld BPAGWTW model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20BPA%20GWTW.htm).

## Model Parameters

Symbol            | Units  | JSON   | Description                       | Typical Value | Note
------------------|--------|--------|-----------------------------------|---------------|--------------------
$S^\mathrm{base}$ | [MVA]  | `mva`  | Component power base              | 100.0         |
$K$               | [p.u.] | `K`    | Governor gain                     | 20.0          | Reciprocal of droop
$T_1$             | [s]    | `T1`   | First governor lag time constant  | 30.0          |
$T_2$             | [s]    | `T2`   | Governor lead time constant       | 5.0           |
$T_3$             | [s]    | `T3`   | Second governor lag time constant | 0.5           |
$P^{\max}$        | [p.u.] | `Pmax` | Maximum gate power                | 1.0           |
$P^{\min}$        | [p.u.] | `Pmin` | Minimum gate power                | 0.0           |
$T_W$             | [s]    | `Tw`   | Water starting time               | 1.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_1, T_3, T_W\} \\
  S^\mathrm{base} &> 0 \\
  T_2 &\ge 0 \\
  P^{\min} &< P^{\max}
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

Name    | Port   | Init    | Description
--------|--------|---------|----------------------------------
`speed` | Input  | Known   | Machine speed deviation
`pref`  | Input  | Unknown | Active-power reference
`paux`  | Input  | Known   | Auxiliary power input
`pmech` | Output | Known   | Mechanical power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description            | Note
-------|--------|------------------------|----------------------------------
$x_T$  | [p.u.] | Penstock state         | State 1 in Fig. 1; component base
$x_1$  | [p.u.] | First droop lag state  | State 2 in Fig. 1; component base
$x_2$  | [p.u.] | Second droop lag state | State 3 in Fig. 1; component base

#### Algebraic

Symbol          | Units  | Description        | Note
----------------|--------|--------------------|---------------------------------------
$P_\mathrm{GV}$ | [p.u.] | Limited gate power | Component base
$P_\mathrm{m}$  | [p.u.] | Mechanical power   | System base; published through `pmech`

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

Functions: [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag).

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_T + \dfrac{2}{T_W}(P_\mathrm{GV} - x_T) \\
  0 &= -\dot{x}_1 + \dfrac{1}{T_1}(K\omega - x_1) \\
  0 &= -\dot{x}_2 + \dfrac{1}{T_3}\left[\text{leadlag}(K\omega, x_1; T_2, T_1) - x_2\right]
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -P_\mathrm{GV} + \text{clamp}\left(k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - x_2;\, P^{\min}, P^{\max}\right) \\
  0 &= -k_\mathrm{base} P_\mathrm{m} + \text{leadlag}\left(P_\mathrm{GV}, x_T; -T_W, \tfrac{1}{2}T_W\right)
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
  P^\mathrm{aux} &\leftarrow \text{auxiliary power input or 0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  P_\mathrm{GV} &\leftarrow k_\mathrm{base}P_\mathrm{m} \\
  x_T &\leftarrow P_\mathrm{GV} \\
  x_1 &\leftarrow K\omega \\
  x_2 &\leftarrow x_1
\end{aligned}
```

Initialization rejects $P_\mathrm{GV}$ outside $(P^{\min}, P^{\max})$.

### Output Initialization

```math
\begin{aligned}
  P^\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}\left[\text{clamp}^{-1}(P_\mathrm{GV};\, P^{\min}, P^{\max}) + x_2\right] - P^\mathrm{aux}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor     | Units  | Description             | Note
------------|--------|-------------------------|---------------------------------
`pmech`     | [p.u.] | Mechanical power output | $P_\mathrm{m}$ (system base)
`gatepower` | [p.u.] | Limited gate power      | $P_\mathrm{GV}$ (component base)
