# DEGOV

DEGOV is a Woodward diesel governor model with an electric control box and an
integrating actuator. It has no droop and no load reference.

## Notes

- The transport delay `Td` of the engine is not modeled and must be zero.
- The actuator integrates the speed deviation, so the model is isochronous and
  must start at synchronous speed.
- PowerWorld takes the machine base; `Trate` replaces it.

## Block Diagram

![DEGOV governor block diagram](../../../../../docs/Figures/PhasorDynamics/DEGOV/diagram.png)

Figure 1: DEGOV governor model. Figure courtesy of the
[PowerWorld DEGOV model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20DEGOV.htm).

## Model Parameters

Symbol            | Units    | JSON    | Description                      | Typical Value | Note
------------------|----------|---------|----------------------------------|---------------|----------------------------
$T^\mathrm{rate}$ | [MW]     | `Trate` | Turbine-rating power base        | 100.0         | Required; GridKit addition
$T_1$             | [s]      | `T1`    | First control-box time constant  | 0.01          |
$T_2$             | [s]      | `T2`    | Second control-box time constant | 0.02          |
$T_3$             | [s]      | `T3`    | Control-box lead time constant   | 0.2           |
$K$               | [p.u./s] | `K`     | Actuator gain                    | 40.0          |
$T_4$             | [s]      | `T4`    | Actuator lead time constant      | 0.25          | Not used when $T_5 = 0$
$T_5$             | [s]      | `T5`    | Actuator lag time constant       | 0.009         |
$T_6$             | [s]      | `T6`    | Actuator servo time constant     | 0.0384        |
$T_D$             | [s]      | `Td`    | Engine transport delay           | 0.0           | Nonzero values are rejected
$T^{\max}$        | [p.u.]   | `Tmax`  | Maximum engine torque            | 1.1           |
$T^{\min}$        | [p.u.]   | `Tmin`  | Minimum engine torque            | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_1, T_2, T_5, T_6\} \\
  T^\mathrm{rate} &> 0 \\
  T_3, T_4 &\ge 0 \\
  K &> 0 \\
  T_D &= 0 \\
  T^{\min} &< T^{\max}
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
`pmech` | Output | Known | Mechanical power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol         | Units  | Description              | Note
---------------|--------|--------------------------|----------------------------------
$x_1$          | [p.u.] | Control-box output state | State 1 in Fig. 1
$x_2$          | [p.u.] | Control-box rate state   | State 2 in Fig. 1
$x_3$          | [p.u.] | Actuator lead-lag state  | State 3 in Fig. 1
$x_4$          | [p.u.] | Actuator servo state     | State 4 in Fig. 1
$T_\mathrm{q}$ | [p.u.] | Engine torque            | State 5 in Fig. 1; component base

#### Algebraic

Symbol         | Units  | Description      | Note
---------------|--------|------------------|---------------------------------------
$P_\mathrm{m}$ | [p.u.] | Mechanical power | System base; published through `pmech`

### External Variables

#### Differential

None.

#### Algebraic

Symbol   | Units  | Description             | Note
---------|--------|-------------------------|--------------------
$\omega$ | [p.u.] | Machine speed deviation | Signal port `speed`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  e &= -\omega \\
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
  0 &= -\dot{T}_\mathrm{q} + \text{antiwindup}(T_\mathrm{q}, K x_4;\, T^{\min}, T^{\max})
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

Symbol         | Units  | JSON    | Description             | Default
---------------|--------|---------|-------------------------|--------
$P_\mathrm{m}$ | [p.u.] | `pmech` | Mechanical power output |
$\omega$       | [p.u.] | `speed` | Machine speed deviation | 0.0

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  T_\mathrm{q} &\leftarrow \dfrac{k_\mathrm{base}P_\mathrm{m}}{1 + \omega} \\
  x_1 &\leftarrow 0 \\
  e &\leftarrow -\omega \\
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
