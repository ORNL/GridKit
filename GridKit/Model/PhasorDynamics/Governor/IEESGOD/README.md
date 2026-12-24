# IEESGOD

IEESGOD is the IEESGO steam turbine-governor model with a speed deadband. It
has a filtered speed droop, a power limit, and three turbine stages.

## Notes

- With `dbH` and `dbL` at zero the model equals IEESGO.
- The smooth deadband is evaluated on the system frequency base
  $f^\mathrm{sys}$.

## Block Diagram

![IEESGOD governor block diagram](../../../../../docs/Figures/PhasorDynamics/IEESGOD/diagram.png)

Figure 1: IEESGOD governor model. Figure courtesy of the
[PowerWorld IEESGOD model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20IEESGO%20and%20IEESGOD.htm).

## Model Parameters

Symbol            | Units  | JSON    | Description                        | Typical Value | Note
------------------|--------|---------|------------------------------------|---------------|---------
$T^\mathrm{rate}$ | [MW]   | `Trate` | Turbine-rating power base          | 100.0         | Required
$T_1$             | [s]    | `T1`    | Controller lag time constant       | 0.01          |
$T_2$             | [s]    | `T2`    | Controller lead time constant      | 0.0           |
$T_3$             | [s]    | `T3`    | Governor lag time constant         | 0.15          |
$T_4$             | [s]    | `T4`    | Steam inlet delay time constant    | 0.3           |
$T_5$             | [s]    | `T5`    | Reheater delay time constant       | 8.0           |
$T_6$             | [s]    | `T6`    | Pressure stage delay time constant | 0.4           |
$K_1$             | [p.u.] | `K1`    | Inverse of the speed regulation    | 20.0          |
$K_2$             | [p.u.] | `K2`    | Reheated power fraction            | 0.7           |
$K_3$             | [p.u.] | `K3`    | Second reheated power fraction     | 0.43          |
$P^{\max}$        | [p.u.] | `Pmax`  | Maximum turbine power              | 1.0           |
$P^{\min}$        | [p.u.] | `Pmin`  | Minimum turbine power              | 0.0           |
$D_H$             | [p.u.] | `dbH`   | Upper speed deadband               | 0.0           |
$D_L$             | [p.u.] | `dbL`   | Lower speed deadband               | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_1, T_3, T_4, T_5, T_6\} \\
  T^\mathrm{rate} &> 0 \\
  T_2 &\ge 0 \\
  P^{\min} &< P^{\max} \\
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
$x_1$  | [p.u.] | First droop lag state  | State 1 in Fig. 1; component base
$x_2$  | [p.u.] | Second droop lag state | State 2 in Fig. 1; component base
$P_4$  | [p.u.] | Steam inlet power      | State 3 in Fig. 1; component base
$P_5$  | [p.u.] | Reheater power         | State 4 in Fig. 1; component base
$P_6$  | [p.u.] | Pressure stage power   | State 5 in Fig. 1; component base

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

Functions: [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  \omega_\mathrm{db} &= \dfrac{1}{f^\mathrm{sys}}\text{deadband2}(f^\mathrm{sys}\omega;\, f^\mathrm{sys}D_L, f^\mathrm{sys}D_H)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_1 + \dfrac{1}{T_1}(K_1\omega_\mathrm{db} - x_1) \\
  0 &= -\dot{x}_2 + \dfrac{1}{T_3}\left[\text{leadlag}(K_1\omega_\mathrm{db}, x_1; T_2, T_1) - x_2\right] \\
  0 &= -\dot{P}_4 + \dfrac{1}{T_4}(P_\mathrm{v} - P_4) \\
  0 &= -\dot{P}_5 + \dfrac{1}{T_5}(K_2 P_4 - P_5) \\
  0 &= -\dot{P}_6 + \dfrac{1}{T_6}(K_3 P_5 - P_6)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -P_\mathrm{v} + \text{clamp}(k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - x_2;\, P^{\min}, P^{\max}) \\
  0 &= -k_\mathrm{base} P_\mathrm{m} + (1 - K_2)P_4 + (1 - K_3)P_5 + P_6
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
  \omega_\mathrm{db} &\leftarrow \dfrac{1}{f^\mathrm{sys}}\text{deadband2}(f^\mathrm{sys}\omega;\, f^\mathrm{sys}D_L, f^\mathrm{sys}D_H) \\
  P_4 &\leftarrow k_\mathrm{base} P_\mathrm{m} \\
  P_5 &\leftarrow K_2 P_4 \\
  P_6 &\leftarrow K_3 P_5 \\
  P_\mathrm{v} &\leftarrow P_4 \\
  x_1 &\leftarrow K_1\omega_\mathrm{db} \\
  x_2 &\leftarrow x_1
\end{aligned}
```

Initialization rejects $P_4$ outside $(P^{\min}, P^{\max})$.

### Output Initialization

```math
\begin{aligned}
  P^\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}\left[\text{clamp}^{-1}(P_\mathrm{v};\, P^{\min}, P^{\max}) + x_2\right] - P^\mathrm{aux}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor | Units  | Description             | Note
--------|--------|-------------------------|--------------------------------
`pmech` | [p.u.] | Mechanical power output | $P_\mathrm{m}$ (system base)
`valve` | [p.u.] | Limited power demand    | $P_\mathrm{v}$ (component base)
