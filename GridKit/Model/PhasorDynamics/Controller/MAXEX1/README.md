# MAXEX1

MAXEX1 is an over-excitation limiter that acts on field voltage. An
inverse-time characteristic sets the allowed time, after which a proportional
output lowers the field toward its desired value.

## Notes

- $V_\mathrm{oel}$ is 0 when inactive and negative when limiting. It suits a
  summing junction, not a low-value gate.
- The timer advances at $1/T$ while $u_F > E_1$. Below $E_1$ an unarmed timer
  decays with time constant $T_1$.
- The timer is armed at $x_T = x_T^\mathrm{arm}$. It then completes and stays
  complete while $u_F > E^\mathrm{des}$, so the limiter does not release when
  it lowers $u_F$ below $E_1$. It releases only when the demand falls below
  $E^\mathrm{des}$.
- The output is proportional, so the field settles above
  $E^\mathrm{des}E^\mathrm{rate}$ by an amount that depends on the gain of the
  exciter.
- $V_\mathrm{oel}$ follows its algebraic value through a lag of $\epsilon_T$.

## Block Diagram

![MAXEX1 limiter block diagram](../../../../../docs/Figures/PhasorDynamics/MAXEX1/diagram.png)

Figure 1: MAXEX1 limiter model. Figure courtesy of the
[PowerWorld MAXEX1 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Over%20Excitation%20Limiter%20MAXEX1.htm).

## Model Parameters

Symbol            | Units  | JSON       | Description                       | Typical Value | Note
------------------|--------|------------|-----------------------------------|---------------|-----------------------
$E^\mathrm{rate}$ | [p.u.] | `EfdRated` | Rated field voltage               | 3.0           |
$E_1$             | [p.u.] | `Efd1`     | Field voltage point 1             | 1.1           | Per unit of `EfdRated`
$T_1$             | [s]    | `Time1`    | Allowed time at point 1           | 60.0          |
$E_2$             | [p.u.] | `Efd2`     | Field voltage point 2             | 1.2           | Per unit of `EfdRated`
$T_2$             | [s]    | `Time2`    | Allowed time at point 2           | 30.0          |
$E_3$             | [p.u.] | `Efd3`     | Field voltage point 3             | 1.5           | Per unit of `EfdRated`
$T_3$             | [s]    | `Time3`    | Allowed time at point 3 and above | 15.0          |
$E^\mathrm{des}$  | [p.u.] | `EfdDes`   | Desired field voltage             | 1.05          | Per unit of `EfdRated`
$K_\mathrm{mx}$   | [p.u.] | `Kmx`      | Limiter gain                      | 0.05          |
$V^\mathrm{low}$  | [p.u.] | `Vlow`     | Minimum limiter output            | -0.05         |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_1, T_2, T_3\} \\
  E^\mathrm{rate} &> 0 \\
  E_1 &< E_2 < E_3 \\
  K_\mathrm{mx} &> 0 \\
  V^\mathrm{low} &< 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  x_T^\mathrm{arm} &= 0.95 \\
  x_T^{\max} &= 1.05
\end{aligned}
```

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|-----------------------------------------
`efd`  | Input  | Known | Machine field voltage; required
`voel` | Output | Known | Over-excitation limiter output; required

## Model Variables

### Internal Variables

#### Differential

Symbol           | Units  | Description    | Note
-----------------|--------|----------------|-----------------------------
$V_\mathrm{oel}$ | [p.u.] | Limiter output | Published through `voel`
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

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`linseg`](../../../../CommonMath.md#linear-segment).

```math
\begin{aligned}
  u_F &= \dfrac{1}{E^\mathrm{rate}}E_\mathrm{fd} \\
  T &= T_1 + \text{linseg}(u_F;\, E_1, E_2, T_2 - T_1) + \text{linseg}(u_F;\, E_2, E_3, T_3 - T_2) \\
  s_F &= \text{above}(u_F;\, E_1) \\
  s_L &= \text{above}(x_T;\, x_T^\mathrm{arm})\,\text{above}(u_F;\, E^\mathrm{des}) \\
  z &= \dfrac{K_\mathrm{mx}}{\lvert V^\mathrm{low}\rvert}(E^\mathrm{des}E^\mathrm{rate} - E_\mathrm{fd})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_\mathrm{oel} + \dfrac{1}{\epsilon_T}\left[\lvert V^\mathrm{low}\rvert\,\text{above}(x_T;\, 1)\,\text{clamp}(z;\, -1, 0) - V_\mathrm{oel}\right] \\
  0 &= -\dot{x}_T + \dfrac{1}{T_1}\,\text{antiwindup}\left(x_T, \dfrac{T_1}{T} s_F + (1 - s_F)\left[s_L(1 + x_T) - x_T\right];\, 0, x_T^{\max}\right)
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

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  u_F &\leftarrow \dfrac{1}{E^\mathrm{rate}}E_\mathrm{fd} \\
  s_F &\leftarrow \text{above}(u_F;\, E_1) \\
  T &\leftarrow T_1 + \text{linseg}(u_F;\, E_1, E_2, T_2 - T_1) + \text{linseg}(u_F;\, E_2, E_3, T_3 - T_2) \\
  x_T &\leftarrow \dfrac{T_1 s_F}{T(1 - s_F)}
\end{aligned}
```

## Monitors

Monitor | Units  | Description    | Note
--------|--------|----------------|-----------------
`voel`  | [p.u.] | Limiter output | $V_\mathrm{oel}$
`timer` | [p.u.] | Timer          | $x_T$
