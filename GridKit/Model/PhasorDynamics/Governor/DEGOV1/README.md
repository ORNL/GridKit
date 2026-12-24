# DEGOV1

DEGOV1 is a Woodward diesel governor model with an electric control box, an
integrating actuator, and a droop on the throttle or on the electrical power.
It also covers DEGOV1D.

## Notes

- The transport delay `Td` of the engine is not modeled and must be zero.
- `dbH` and `dbL` are the DEGOV1D parameters. The smooth deadband is evaluated
  on the system frequency base $f^\mathrm{sys}$.

## Block Diagram

![DEGOV1 governor block diagram](../../../../../docs/Figures/PhasorDynamics/DEGOV1/diagram.png)

Figure 1: DEGOV1 governor model. Figure courtesy of the
[PowerWorld DEGOV1 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20DEGOV1%20and%20DEGOV1D.htm).

## Model Parameters

Symbol            | Units     | JSON           | Description                      | Typical Value | Note
------------------|-----------|----------------|----------------------------------|---------------|----------------------------------
$T^\mathrm{rate}$ | [MW]      | `Trate`        | Turbine-rating power base        | 100.0         | Required; Listed for DEGOV1D only
$s_D$             | [integer] | `DroopControl` | Droop feedback selector          | 0             | 0 throttle; 1 electrical power
$T_1$             | [s]       | `T1`           | First control-box time constant  | 0.01          |
$T_2$             | [s]       | `T2`           | Second control-box time constant | 0.02          |
$T_3$             | [s]       | `T3`           | Control-box lead time constant   | 0.2           |
$K$               | [p.u./s]  | `K`            | Actuator gain                    | 40.0          |
$T_4$             | [s]       | `T4`           | Actuator lead time constant      | 0.25          | Not used when $T_5 = 0$
$T_5$             | [s]       | `T5`           | Actuator lag time constant       | 0.009         |
$T_6$             | [s]       | `T6`           | Actuator servo time constant     | 0.0384        |
$T_D$             | [s]       | `Td`           | Engine transport delay           | 0.0           | Nonzero values are rejected
$T^{\max}$        | [p.u.]    | `Tmax`         | Maximum engine torque            | 1.1           |
$T^{\min}$        | [p.u.]    | `Tmin`         | Minimum engine torque            | 0.0           |
$R$               | [p.u.]    | `Droop`        | Steady-state droop               | 0.05          |
$T_E$             | [s]       | `Te`           | Power transducer time constant   | 0.1           |
$D_H$             | [p.u.]    | `dbH`          | Upper speed deadband             | 0.0           | DEGOV1D only
$D_L$             | [p.u.]    | `dbL`          | Lower speed deadband             | 0.0           | DEGOV1D only

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_1, T_2, T_5, T_6, T_E\} \\
  T^\mathrm{rate} &> 0 \\
  T_3, T_4, R &\ge 0 \\
  K &> 0 \\
  T_D &= 0 \\
  T^{\min} &< T^{\max} \\
  s_D &\in \{0, 1\} \\
  D_L &\le 0 \le D_H
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{T^\mathrm{rate}} \\
  T_4^\ast &= \begin{cases} T_4 & T_5 > \epsilon_T \\
  0 & T_5 \le \epsilon_T \end{cases}
\end{aligned}
```

## Model Ports

Name    | Port   | Init  | Description
--------|--------|-------|----------------------------------
`speed` | Input  | Known | Machine speed deviation
`pelec` | Input  | Known | Machine electrical power
`pref`  | Input  | Known | Active-power reference
`paux`  | Input  | Known | Auxiliary power input
`pmech` | Output | Known | Mechanical power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol         | Units  | Description               | Note
---------------|--------|---------------------------|----------------------------------
$x_1$          | [p.u.] | Control-box output state  | State 1 in Fig. 1
$x_2$          | [p.u.] | Control-box rate state    | State 2 in Fig. 1
$x_3$          | [p.u.] | Actuator lead-lag state   | State 3 in Fig. 1
$x_4$          | [p.u.] | Actuator servo state      | State 4 in Fig. 1
$T_\mathrm{q}$ | [p.u.] | Engine torque             | State 5 in Fig. 1; component base
$x_\mathrm{e}$ | [p.u.] | Filtered electrical power | State 6 in Fig. 1; component base

#### Algebraic

Symbol         | Units  | Description      | Note
---------------|--------|------------------|---------------------------------------
$P_\mathrm{m}$ | [p.u.] | Mechanical power | System base; published through `pmech`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description              | Note
-----------------|--------|--------------------------|--------------------------------------------------------------------
$\omega$         | [p.u.] | Machine speed deviation  | Signal port `speed`
$P_\mathrm{e}$   | [p.u.] | Machine electrical power | Signal port `pelec`; system base; Required when `DroopControl` is 1
$P^\mathrm{ref}$ | [p.u.] | Active-power reference   | Signal port `pref`; system base
$P^\mathrm{aux}$ | [p.u.] | Auxiliary power input    | Signal port `paux`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  \omega_\mathrm{db} &= \dfrac{1}{f^\mathrm{sys}}\text{deadband2}(f^\mathrm{sys}\omega;\, f^\mathrm{sys}D_L, f^\mathrm{sys}D_H) \\
  e &= k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - \omega_\mathrm{db} - R\begin{cases} T_\mathrm{q} & s_D = 0 \\ x_\mathrm{e} & s_D = 1 \end{cases} \\
  y &= x_1 + \dfrac{T_3}{T_1}x_2
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_1 + \dfrac{1}{T_1}x_2 \\
  0 &= -\dot{x}_2 + \dfrac{1}{T_2}(e - x_1 - x_2) \\
  0 &= -\dot{x}_3 + \dfrac{1}{T_5}(y - x_3) \\
  0 &= -\dot{x}_4 + \dfrac{1}{T_6}\left[\text{leadlag}(y, x_3; T_4^\ast, T_5) - x_4\right] \\
  0 &= -\dot{T}_\mathrm{q} + \text{antiwindup}(T_\mathrm{q}, K x_4;\, T^{\min}, T^{\max}) \\
  0 &= -\dot{x}_\mathrm{e} + \dfrac{1}{T_E}(k_\mathrm{base}P_\mathrm{e} - x_\mathrm{e})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{base} P_\mathrm{m} + (1 + \omega)T_\mathrm{q}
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

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  x_\mathrm{e} &\leftarrow k_\mathrm{base}P_\mathrm{e} \\
  T_\mathrm{q} &\leftarrow \dfrac{k_\mathrm{base}P_\mathrm{m}}{1 + \omega} \\
  x_1 &\leftarrow 0 \\
  \omega_\mathrm{db} &\leftarrow \dfrac{1}{f^\mathrm{sys}}\text{deadband2}(f^\mathrm{sys}\omega;\, f^\mathrm{sys}D_L, f^\mathrm{sys}D_H) \\
  e &\leftarrow k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - \omega_\mathrm{db} - R\begin{cases} T_\mathrm{q} & s_D = 0 \\ x_\mathrm{e} & s_D = 1 \end{cases} \\
  x_2 &\leftarrow e - x_1 \\
  y &\leftarrow x_1 + \dfrac{T_3}{T_1}x_2 \\
  x_3 &\leftarrow y \\
  x_4 &\leftarrow x_3
\end{aligned}
```

## Monitors

Monitor  | Units  | Description             | Note
---------|--------|-------------------------|--------------------------------
`pmech`  | [p.u.] | Mechanical power output | $P_\mathrm{m}$ (system base)
`torque` | [p.u.] | Engine torque           | $T_\mathrm{q}$ (component base)
