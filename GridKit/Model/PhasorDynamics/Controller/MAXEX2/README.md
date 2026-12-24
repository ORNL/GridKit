# MAXEX2

MAXEX2 is an over-excitation limiter that acts on field voltage or field
current. An inverse-time characteristic sets the allowed time, after which an
integrator lowers the field to its desired value.

## Notes

- $V_\mathrm{oel}$ is 0 when inactive and negative when limiting. It suits a
  summing junction, not a low-value gate.
- The timer advances at $1/T$ while $u_F > F_1$. Below $F_1$ it decays with
  time constant $T_1$ once $V_\mathrm{oel}$ is back at 0.

## Block Diagram

![MAXEX2 limiter block diagram](../../../../../docs/Figures/PhasorDynamics/MAXEX2/diagram.png)

Figure 1: MAXEX2 limiter model. Figure courtesy of the
[PowerWorld MAXEX2 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Over%20Excitation%20Limiter%20MAXEX2.htm).

## Model Parameters

Symbol            | Units     | JSON         | Description                       | Typical Value | Note
------------------|-----------|--------------|-----------------------------------|---------------|------------------------------------------
$s_I$             | [boolean] | `EorIField`  | Limited quantity                  | `false`       | false: field voltage, true: field current
$F^\mathrm{rate}$ | [p.u.]    | `FieldRated` | Rated field voltage or current    | 3.0           |
$F_1$             | [p.u.]    | `Field1`     | Field point 1                     | 1.1           | Per unit of `FieldRated`
$T_1$             | [s]       | `Time1`      | Allowed time at point 1           | 60.0          |
$F_2$             | [p.u.]    | `Field2`     | Field point 2                     | 1.2           | Per unit of `FieldRated`
$T_2$             | [s]       | `Time2`      | Allowed time at point 2           | 30.0          |
$F_3$             | [p.u.]    | `Field3`     | Field point 3                     | 1.5           | Per unit of `FieldRated`
$T_3$             | [s]       | `Time3`      | Allowed time at point 3 and above | 15.0          |
$F^\mathrm{des}$  | [p.u.]    | `FieldDes`   | Desired field voltage or current  | 1.05          | Per unit of `FieldRated`
$K_\mathrm{mx}$   | [p.u./s]  | `Kmx`        | Integrator gain                   | 0.01          |
$V^\mathrm{low}$  | [p.u.]    | `Vlow`       | Minimum limiter output            | -0.05         |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_1, T_2, T_3\} \\
  s_I &\in \{0, 1\} \\
  F^\mathrm{rate} &> 0 \\
  F_1 &< F_2 < F_3 \\
  K_\mathrm{mx} &> 0 \\
  V^\mathrm{low} &< 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

None.

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|-----------------------------------------
`efd`  | Input  | Known | Machine field voltage
`ifd`  | Input  | Known | Machine field current
`voel` | Output | Known | Over-excitation limiter output; required

## Model Variables

### Internal Variables

#### Differential

Symbol           | Units  | Description    | Note
-----------------|--------|----------------|-----------------------------------------------
$V_\mathrm{oel}$ | [p.u.] | Limiter output | Integrator in Fig. 1; published through `voel`
$x_T$            | [p.u.] | Timer          | Fraction of the allowed time

#### Algebraic

None.

### External Variables

#### Differential

None.

#### Algebraic

Symbol          | Units  | Description           | Note
----------------|--------|-----------------------|------------------
$E_\mathrm{fd}$ | [p.u.] | Machine field voltage | Signal port `efd`
$I_\mathrm{fd}$ | [p.u.] | Machine field current | Signal port `ifd`

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`below`](../../../../CommonMath.md#below), [`linseg`](../../../../CommonMath.md#linear-segment).

```math
\begin{aligned}
  u_F &= \dfrac{1}{F^\mathrm{rate}}\left[(1 - s_I)E_\mathrm{fd} + s_I I_\mathrm{fd}\right] \\
  e_F &= F^\mathrm{des} - u_F \\
  T &= T_1 + \text{linseg}(u_F;\, F_1, F_2, T_2 - T_1) + \text{linseg}(u_F;\, F_2, F_3, T_3 - T_2) \\
  s_F &= \text{above}(u_F;\, F_1) \\
  s_T &= \text{above}(x_T;\, 1) \\
  z &= \dfrac{V_\mathrm{oel}}{\lvert V^\mathrm{low}\rvert} \\
  s_L &= \text{below}(z;\, 0) - \text{above}(z;\, 0)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_\mathrm{oel} + K_\mathrm{mx}\,\text{antiwindup}\left(z, e_F\left[\text{below}(e_F;\, 0) s_T + \text{above}(e_F;\, 0) s_L\right];\, -1, 0\right) \\
  0 &= -\dot{x}_T + \dfrac{1}{T_1}\,\text{antiwindup}\left(x_T, \dfrac{T_1}{T} s_F - (1 - s_F)(1 - s_L)x_T;\, 0, 1\right)
\end{aligned}
```

#### Algebraic

None.

### External Equations

None.

## Initialization

### Initial Values

Symbol           | Units  | JSON   | Description                    | Default
-----------------|--------|--------|--------------------------------|--------
$V_\mathrm{oel}$ | [p.u.] | `voel` | Over-excitation limiter output |
$E_\mathrm{fd}$  | [p.u.] | `efd`  | Machine field voltage          | 0.0
$I_\mathrm{fd}$  | [p.u.] | `ifd`  | Machine field current          | 0.0

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  u_F &\leftarrow \dfrac{1}{F^\mathrm{rate}}\left[(1 - s_I)E_\mathrm{fd} + s_I I_\mathrm{fd}\right] \\
  s_F &\leftarrow \text{above}(u_F;\, F_1) \\
  T &\leftarrow T_1 + \text{linseg}(u_F;\, F_1, F_2, T_2 - T_1) + \text{linseg}(u_F;\, F_2, F_3, T_3 - T_2) \\
  x_T &\leftarrow \dfrac{T_1 s_F}{T(1 - s_F)}
\end{aligned}
```

## Monitors

Monitor | Units  | Description    | Note
--------|--------|----------------|-----------------
`voel`  | [p.u.] | Limiter output | $V_\mathrm{oel}$
`timer` | [p.u.] | Timer          | $x_T$
