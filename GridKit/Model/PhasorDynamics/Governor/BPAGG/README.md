# BPAGG

BPAGG is the BPA type G general governor and turbine model with a speed
lead-lag, a power limit, two lags and a lead-lag turbine.

## Notes

- `pref` is $P_\mathrm{MO}$ and `K1` is $K_1'$ in Fig. 1. `mva` is the base of
  `Pmax`.
- PowerWorld lists no parameter names for this model. The names follow the
  labels of Fig. 1.

## Block Diagram

![BPAGG governor block diagram](../../../../../docs/Figures/PhasorDynamics/BPAGG/diagram.png)

Figure 1: BPAGG governor model. Figure courtesy of the
[PowerWorld BPAGG model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20BPA%20GG.htm).

## Model Parameters

Symbol            | Units  | JSON   | Description                 | Typical Value | Note
------------------|--------|--------|-----------------------------|---------------|-------------------------------------------
$S^\mathrm{base}$ | [MVA]  | `mva`  | Component power base        | 100.0         |
$K_1$             | [p.u.] | `K1`   | Governor gain               | 20.0          | Reciprocal of droop
$T_1$             | [s]    | `T1`   | Governor lag time constant  | 0.2           |
$T_2$             | [s]    | `T2`   | Governor lead time constant | 0.0           |
$P^{\max}$        | [p.u.] | `Pmax` | Maximum power demand        | 1.0           |
$T_3$             | [s]    | `T3`   | Servo time constant         | 0.1           |
$T_4$             | [s]    | `T4`   | Steam chest time constant   | 0.3           |
$T_5$             | [s]    | `T5`   | Turbine lag time constant   | 8.0           |
$F$               | [p.u.] | `F`    | Turbine lead-lag ratio      | 0.3           | Shaft power fraction ahead of the reheater

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_1, T_3, T_4, T_5\} \\
  S^\mathrm{base} &> 0 \\
  K_1, T_2, F &\ge 0 \\
  P^{\max} &> 0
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

Symbol          | Units  | Description             | Note
----------------|--------|-------------------------|----------------------------------
$x_\mathrm{T}$  | [p.u.] | Turbine lead-lag state  | State 1 in Fig. 1; component base
$x_\mathrm{LL}$ | [p.u.] | Governor lead-lag state | State 2 in Fig. 1; component base
$P_3$           | [p.u.] | Servo output            | State 3 in Fig. 1; component base
$P_4$           | [p.u.] | Steam chest power       | State 4 in Fig. 1; component base

#### Algebraic

Symbol         | Units  | Description          | Note
---------------|--------|----------------------|---------------------------------------
$P_\mathrm{v}$ | [p.u.] | Limited power demand | Component base
$P_\mathrm{m}$ | [p.u.] | Mechanical power     | System base; published through `pmech`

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
  0 &= -\dot{x}_\mathrm{T} + \dfrac{1}{T_5}(P_4 - x_\mathrm{T}) \\
  0 &= -\dot{x}_\mathrm{LL} + \dfrac{1}{T_1}(K_1\omega - x_\mathrm{LL}) \\
  0 &= -\dot{P}_3 + \dfrac{1}{T_3}(P_\mathrm{v} - P_3) \\
  0 &= -\dot{P}_4 + \dfrac{1}{T_4}(P_3 - P_4)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -P_\mathrm{v} + \text{clamp}\left(k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - \text{leadlag}(K_1\omega, x_\mathrm{LL}; T_2, T_1);\, 0, P^{\max}\right) \\
  0 &= -k_\mathrm{base} P_\mathrm{m} + \text{leadlag}(P_4, x_\mathrm{T}; F T_5, T_5)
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
  x_\mathrm{T} &\leftarrow k_\mathrm{base}P_\mathrm{m} \\
  P_4 &\leftarrow x_\mathrm{T} \\
  P_3 &\leftarrow x_\mathrm{T} \\
  P_\mathrm{v} &\leftarrow x_\mathrm{T} \\
  x_\mathrm{LL} &\leftarrow K_1\omega
\end{aligned}
```

Initialization rejects $x_\mathrm{T}$ outside $(0, P^{\max})$.

### Output Initialization

```math
\begin{aligned}
  P^\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}\left[\text{clamp}^{-1}(P_\mathrm{v};\, 0, P^{\max}) + x_\mathrm{LL}\right] - P^\mathrm{aux}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor | Units  | Description             | Note
--------|--------|-------------------------|--------------------------------
`pmech` | [p.u.] | Mechanical power output | $P_\mathrm{m}$ (system base)
`valve` | [p.u.] | Limited power demand    | $P_\mathrm{v}$ (component base)
