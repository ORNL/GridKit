# HYGOVR

HYGOVR is a hydro turbine-governor model with a fourth-order lead-lag speed
controller, droop on governor output or electrical power, a rate-limited gate
servo, and a nonlinear single-penstock turbine.

## Notes

- The droop uses electrical power when `Tt` is positive and governor output
  when `Tt` is zero.
- `db1` is in Hz and applies to speed on the system frequency base
  $f^\mathrm{sys}$.
- The deadband hysteresis `Eps` and the gate backlash `db2` are not modeled and
  must be zero.
- The smooth antiwindup lets $v$ creep past its limits, so the gate integrator
  takes it through a clamp.
- All-zero `Gv` and `Pgv` points select the identity gate curve.

## Block Diagram

![HYGOVR governor block diagram](../../../../../docs/Figures/PhasorDynamics/HYGOVR/diagram.png)

Figure 1: HYGOVR governor model. Figure courtesy of the
[PowerWorld HYGOVR model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20HYGOVR.htm).

## Model Parameters

Symbol                | Units    | JSON       | Description                             | Typical Value | Note
----------------------|----------|------------|-----------------------------------------|---------------|-----------------------------------
$T^\mathrm{rate}$     | [MW]     | `Trate`    | Turbine-rating power base               | 100.0         | Required
$P^{\max}$            | [p.u.]   | `Pmax`     | Maximum gate opening                    | 1.0           |
$P^{\min}$            | [p.u.]   | `Pmin`     | Minimum gate opening                    | 0.0           |
$R$                   | [p.u.]   | `R`        | Permanent droop                         | 0.05          |
$T_D$                 | [s]      | `Td`       | Input filter time constant              | 0.05          |
$T_1$                 | [s]      | `T1`       | First lead time constant                | 1.5           |
$T_2$                 | [s]      | `T2`       | First lag time constant                 | 0.1           |
$T_3$                 | [s]      | `T3`       | Second lead time constant               | 1.5           |
$T_4$                 | [s]      | `T4`       | Second lag time constant                | 0.1           |
$T_5$                 | [s]      | `T5`       | Third lead time constant                | 0.0           |
$T_6$                 | [s]      | `T6`       | Third lag time constant                 | 0.05          |
$T_7$                 | [s]      | `T7`       | Fourth lead time constant               | 0.0           |
$T_8$                 | [s]      | `T8`       | Fourth lag time constant                | 0.05          |
$T_P$                 | [s]      | `Tp`       | Gate servo time constant                | 0.05          |
$V_\mathrm{open}$     | [p.u./s] | `Velopen`  | Maximum gate opening velocity           | 0.2           |
$V_\mathrm{close}$    | [p.u./s] | `Velclose` | Maximum gate closing velocity, negative | -0.2          |
$K_I$                 | [p.u./s] | `Ki`       | Integral gain                           | 0.5           |
$K_G$                 | [p.u./s] | `Kg`       | Gate servo gain                         | 2.0           |
$G^{\max}$            | [p.u.]   | `Gmax`     | Maximum governor output                 | 1.05          |
$G^{\min}$            | [p.u.]   | `Gmin`     | Minimum governor output                 | -0.05         |
$T_T$                 | [s]      | `Tt`       | Power feedback time constant            | 0.0           | Zero selects governor output droop
$D_1$                 | [Hz]     | `db1`      | Intentional deadband threshold          | 0.0           |
$\varepsilon$         | [Hz]     | `Eps`      | Intentional deadband hysteresis         | 0.0           | Nonzero values are rejected
$D_2$                 | [MW]     | `db2`      | Unintentional gate deadband             | 0.0           | Nonzero values are rejected
$T_W$                 | [s]      | `Tw`       | Water inertia time constant             | 1.0           |
$A_\mathrm{t}$        | [p.u.]   | `At`       | Turbine gain                            | 1.2           |
$D_\mathrm{turb}$     | [p.u.]   | `Dturb`    | Turbine damping coefficient             | 0.2           |
$q_\mathrm{NL}$       | [p.u.]   | `Qnl`      | No-load flow at nominal head            | 0.08          |
$H_0$                 | [p.u.]   | `H0`       | Turbine nominal head                    | 1.0           |
$G_V^{(1)}$           | [p.u.]   | `Gv1`      | Gate point 1 of the gate curve          | 0.0           |
$P_\mathrm{GV}^{(1)}$ | [p.u.]   | `Pgv1`     | Power point 1 of the gate curve         | 0.0           |
$G_V^{(2)}$           | [p.u.]   | `Gv2`      | Gate point 2 of the gate curve          | 0.0           |
$P_\mathrm{GV}^{(2)}$ | [p.u.]   | `Pgv2`     | Power point 2 of the gate curve         | 0.0           |
$G_V^{(3)}$           | [p.u.]   | `Gv3`      | Gate point 3 of the gate curve          | 0.0           |
$P_\mathrm{GV}^{(3)}$ | [p.u.]   | `Pgv3`     | Power point 3 of the gate curve         | 0.0           |
$G_V^{(4)}$           | [p.u.]   | `Gv4`      | Gate point 4 of the gate curve          | 0.0           |
$P_\mathrm{GV}^{(4)}$ | [p.u.]   | `Pgv4`     | Power point 4 of the gate curve         | 0.0           |
$G_V^{(5)}$           | [p.u.]   | `Gv5`      | Gate point 5 of the gate curve          | 0.0           |
$P_\mathrm{GV}^{(5)}$ | [p.u.]   | `Pgv5`     | Power point 5 of the gate curve         | 0.0           |
$G_V^{(6)}$           | [p.u.]   | `Gv6`      | Gate point 6 of the gate curve          | 0.0           |
$P_\mathrm{GV}^{(6)}$ | [p.u.]   | `Pgv6`     | Power point 6 of the gate curve         | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_D, T_2, T_4, T_6, T_8, T_P, T_W\} \\
  T^\mathrm{rate} &> 0 \\
  T_1, T_3, T_5, T_7, T_T, D_1 &\ge 0 \\
  P^{\min} &< P^{\max} \\
  G^{\min} &< G^{\max} \\
  V_\mathrm{close} &< 0 < V_\mathrm{open} \\
  K_G &> 0 \\
  \varepsilon &= 0 \\
  D_2 &= 0 \\
  A_\mathrm{t}, H_0 &> 0 \\
  G_V^{(k)} &< G_V^{(k+1)} \\
  P_\mathrm{GV}^{(k)} &\le P_\mathrm{GV}^{(k+1)} \\
  G_V^{(1)} &\le P^{\min}, \quad P^{\max} \le G_V^{(6)} \text{ when } s_\mathrm{GV} = 1
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{T^\mathrm{rate}} \\
  s_\mathrm{e} &= \begin{cases} 1 & T_T > 0 \\
  0 & \text{otherwise} \end{cases} \\
  T_T &\leftarrow \max(T_T, \epsilon_T) \\
  s_\mathrm{GV} &= \begin{cases} 0 & \text{every curve point is zero} \\
  1 & \text{otherwise} \end{cases} \\
  G_V^{(k)}, P_\mathrm{GV}^{(k)} &\leftarrow \dfrac{1}{5}(k - 1) \quad \text{when } s_\mathrm{GV} = 0
\end{aligned}
```

## Model Ports

Name    | Port   | Init    | Description
--------|--------|---------|----------------------------------
`speed` | Input  | Known   | Machine speed deviation
`pelec` | Input  | Known   | Machine electrical power
`pref`  | Input  | Unknown | Active-power reference
`paux`  | Input  | Known   | Auxiliary power input
`pmech` | Output | Known   | Mechanical power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol         | Units    | Description               | Note
---------------|----------|---------------------------|-----------------------------------
$x_1$          | [p.u.]   | Input filter state        | State 1 in Fig. 1
$x_2$          | [p.u.]   | First lead-lag state      | State 2 in Fig. 1
$x_3$          | [p.u.]   | Second lead-lag state     | State 3 in Fig. 1
$x_4$          | [p.u.]   | Third lead-lag state      | State 4 in Fig. 1
$x_5$          | [p.u.]   | Fourth lead-lag state     | State 5 in Fig. 1
$c$            | [p.u.]   | Governor output           | State 6 in Fig. 1; component base
$v$            | [p.u./s] | Gate velocity             | State 7 in Fig. 1
$g$            | [p.u.]   | Gate position             | State 8 in Fig. 1; component base
$q$            | [p.u.]   | Turbine flow              | State 9 in Fig. 1; component base
$x_\mathrm{e}$ | [p.u.]   | Filtered electrical power | State 10 in Fig. 1; component base

#### Algebraic

Symbol          | Units  | Description      | Note
----------------|--------|------------------|---------------------------------------
$P_\mathrm{GV}$ | [p.u.] | Gate-curve power | Component base
$H$             | [p.u.] | Turbine head     | Component base
$P_\mathrm{m}$  | [p.u.] | Mechanical power | System base; published through `pmech`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description              | Note
-----------------|--------|--------------------------|-----------------------------------------------------------------
$\omega$         | [p.u.] | Machine speed deviation  | Signal port `speed`
$P_\mathrm{e}$   | [p.u.] | Machine electrical power | Signal port `pelec`; system base; Required when `Tt` is positive
$P^\mathrm{ref}$ | [p.u.] | Active-power reference   | Signal port `pref`; system base
$P^\mathrm{aux}$ | [p.u.] | Auxiliary power input    | Signal port `paux`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`deadband1`](../../../../CommonMath.md#type-i-deadband), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  \omega_\mathrm{db} &= \dfrac{1}{f^\mathrm{sys}}\text{deadband1}(f^\mathrm{sys}\omega;\, -D_1, D_1) \\
  u_1 &= \text{leadlag}(x_1, x_2; T_1, T_2) \\
  u_2 &= \text{leadlag}(u_1, x_3; T_3, T_4) \\
  u_3 &= \text{leadlag}(u_2, x_4; T_5, T_6) \\
  u_4 &= \text{leadlag}(u_3, x_5; T_7, T_8) \\
  P_\mathrm{fb} &= c + s_\mathrm{e}(x_\mathrm{e} - c)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_1 + \dfrac{1}{T_D}(\omega_\mathrm{db} - x_1) \\
  0 &= -\dot{x}_2 + \dfrac{1}{T_2}(x_1 - x_2) \\
  0 &= -\dot{x}_3 + \dfrac{1}{T_4}(u_1 - x_3) \\
  0 &= -\dot{x}_4 + \dfrac{1}{T_6}(u_2 - x_4) \\
  0 &= -\dot{x}_5 + \dfrac{1}{T_8}(u_3 - x_5) \\
  0 &= -\dot{c} + \text{antiwindup}\left(c, K_I\left[k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - u_4 - R P_\mathrm{fb}\right];\, G^{\min}, G^{\max}\right) \\
  0 &= -\dot{v} + \text{antiwindup}\left(v, \dfrac{1}{T_P}\left[K_G(c - g) - v\right];\, V_\mathrm{close}, V_\mathrm{open}\right) \\
  0 &= -\dot{g} + \text{antiwindup}\left(g, \text{clamp}(v;\, V_\mathrm{close}, V_\mathrm{open});\, P^{\min}, P^{\max}\right) \\
  0 &= -\dot{q} + \dfrac{1}{T_W}(H_0 - H) \\
  0 &= -\dot{x}_\mathrm{e} + \dfrac{1}{T_T}(k_\mathrm{base}P_\mathrm{e} - x_\mathrm{e})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -P_\mathrm{GV} + N_\mathrm{GV}(g) \\
  0 &= -q^2 + H P_\mathrm{GV}^2 \\
  0 &= -k_\mathrm{base} P_\mathrm{m} + A_\mathrm{t}H(q - q_\mathrm{NL}) - D_\mathrm{turb}\omega g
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
  P_\mathrm{e} &\leftarrow \text{machine electrical power or 0} \\
  P^\mathrm{aux} &\leftarrow \text{auxiliary power input or 0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  H &\leftarrow H_0 \\
  g &\leftarrow \text{root of } k_\mathrm{base}P_\mathrm{m} = A_\mathrm{t}H_0\left(\sqrt{H_0}\,N_\mathrm{GV}(g) - q_\mathrm{NL}\right) - D_\mathrm{turb}\omega g \text{ in } [P^{\min}, P^{\max}] \\
  P_\mathrm{GV} &\leftarrow N_\mathrm{GV}(g) \\
  q &\leftarrow \sqrt{H_0}\,P_\mathrm{GV} \\
  v &\leftarrow \text{clamp}^{-1}(0;\, V_\mathrm{close}, V_\mathrm{open}) \\
  c &\leftarrow g + \dfrac{v}{K_G} \\
  x_\mathrm{e} &\leftarrow k_\mathrm{base}P_\mathrm{e} \\
  P_\mathrm{fb} &\leftarrow c + s_\mathrm{e}(x_\mathrm{e} - c) \\
  x_1 &\leftarrow \dfrac{1}{f^\mathrm{sys}}\text{deadband1}(f^\mathrm{sys}\omega;\, -D_1, D_1) \\
  x_2 &\leftarrow x_1 \\
  x_3 &\leftarrow x_1 \\
  x_4 &\leftarrow x_1 \\
  x_5 &\leftarrow x_1
\end{aligned}
```

Initialization rejects a power that no gate in $[P^{\min}, P^{\max}]$ gives and
$c$ outside $[G^{\min}, G^{\max}]$.

### Output Initialization

```math
\begin{aligned}
  P^\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}(x_1 + R P_\mathrm{fb}) - P^\mathrm{aux}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor          | Units  | Description             | Note
-----------------|--------|-------------------------|-----------------------------
`pmech`          | [p.u.] | Mechanical power output | $P_\mathrm{m}$ (system base)
`governoroutput` | [p.u.] | Governor output         | $c$ (component base)
`gate`           | [p.u.] | Gate position           | $g$ (component base)
`flow`           | [p.u.] | Turbine flow            | $q$ (component base)
`head`           | [p.u.] | Turbine head            | $H$ (component base)

## Appendix A: Gate Curve

The gate curve $N_\mathrm{GV}$ passes through the points
$(G_V^{(k)}, P_\mathrm{GV}^{(k)})$. It uses the smooth
[`linseg`](../../../../CommonMath.md#linear-segment) and
[`ramp`](../../../../CommonMath.md#ramp). The identity curve continues past its
last point.

```math
\begin{aligned}
  N_\mathrm{GV}(g) &=
    P_\mathrm{GV}^{(1)}
    + \sum_{k=1}^{5} \text{linseg}\left(g;\, G_V^{(k)}, G_V^{(k+1)}, P_\mathrm{GV}^{(k+1)} - P_\mathrm{GV}^{(k)}\right)
    + (1 - s_\mathrm{GV})\,\text{ramp}\left(g - G_V^{(6)}\right)
\end{aligned}
```
