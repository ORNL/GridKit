# WSIEG1

WSIEG1 is the WECC modified IEEE type 1 speed-governor model with a
rate-limited valve, a nonlinear gain curve, four turbine stages, and high- and
low-pressure shaft outputs.

## Notes

- At rest `pmechlp` relates to `pmech` as $K_2 + K_4 + K_6 + K_8$ to $K_1 + K_3
  + K_5 + K_7$, so the two machines must be dispatched in this ratio.
- The deadband hysteresis `Err` and the backlash `db2pu` are not modeled and
  must be zero.

## Block Diagram

![WSIEG1 governor block diagram](../../../../../docs/Figures/PhasorDynamics/WSIEG1/diagram.png)

Figure 1: WSIEG1 governor model. Figure courtesy of the
[PowerWorld WSIEG1 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20WSIEG1.htm).

## Model Parameters

Symbol                | Units     | JSON     | Description                             | Typical Value | Note
----------------------|-----------|----------|-----------------------------------------|---------------|----------------------------------------------------------------------------
$T^\mathrm{rate}$     | [MW]      | `Trate`  | Turbine-rating power base               | 100.0         | Required
$K$                   | [p.u.]    | `K`      | Governor gain, reciprocal of droop      | 20.0          |
$T_1$                 | [s]       | `T1`     | Governor lag time constant              | 0.0           |
$T_2$                 | [s]       | `T2`     | Governor lead time constant             | 0.0           |
$T_3$                 | [s]       | `T3`     | Valve positioner time constant          | 0.1           |
$U_\mathrm{o}$        | [p.u./s]  | `Uo`     | Maximum valve opening velocity          | 0.1           |
$U_\mathrm{c}$        | [p.u./s]  | `Uc`     | Maximum valve closing velocity          | -0.2          |
$P^{\max}$            | [p.u.]    | `Pmax`   | Maximum valve opening                   | 1.0           |
$P^{\min}$            | [p.u.]    | `Pmin`   | Minimum valve opening                   | 0.0           |
$T_4$                 | [s]       | `T4`     | Steam bowl time constant                | 0.3           |
$K_1$                 | [p.u.]    | `K1`     | High-pressure power fraction of stage 1 | 0.3           |
$K_2$                 | [p.u.]    | `K2`     | Low-pressure power fraction of stage 1  | 0.0           |
$T_5$                 | [s]       | `T5`     | Reheater time constant                  | 5.0           |
$K_3$                 | [p.u.]    | `K3`     | High-pressure power fraction of stage 2 | 0.4           |
$K_4$                 | [p.u.]    | `K4`     | Low-pressure power fraction of stage 2  | 0.0           |
$T_6$                 | [s]       | `T6`     | Crossover time constant                 | 0.5           |
$K_5$                 | [p.u.]    | `K5`     | High-pressure power fraction of stage 3 | 0.3           |
$K_6$                 | [p.u.]    | `K6`     | Low-pressure power fraction of stage 3  | 0.0           |
$T_7$                 | [s]       | `T7`     | Double-reheat time constant             | 0.0           |
$K_7$                 | [p.u.]    | `K7`     | High-pressure power fraction of stage 4 | 0.0           |
$K_8$                 | [p.u.]    | `K8`     | Low-pressure power fraction of stage 4  | 0.0           |
$D_1$                 | [p.u.]    | `db1pu`  | Speed deadband half-width               | 0.0           |
$\epsilon$            | [p.u.]    | `Err`    | Deadband hysteresis                     | 0.0           |
$D_2$                 | [p.u.]    | `db2pu`  | Valve backlash width                    | 0.0           |
$G_V^{(1)}$           | [p.u.]    | `Gv1`    | Valve opening of gain curve point 1     | 0.0           | All points zero: identity curve
$P_\mathrm{GV}^{(1)}$ | [p.u.]    | `Pgv1`   | Power of gain curve point 1             | 0.0           |
$G_V^{(2)}$           | [p.u.]    | `Gv2`    | Valve opening of gain curve point 2     | 0.0           |
$P_\mathrm{GV}^{(2)}$ | [p.u.]    | `Pgv2`   | Power of gain curve point 2             | 0.0           |
$G_V^{(3)}$           | [p.u.]    | `Gv3`    | Valve opening of gain curve point 3     | 0.0           |
$P_\mathrm{GV}^{(3)}$ | [p.u.]    | `Pgv3`   | Power of gain curve point 3             | 0.0           |
$G_V^{(4)}$           | [p.u.]    | `Gv4`    | Valve opening of gain curve point 4     | 0.0           |
$P_\mathrm{GV}^{(4)}$ | [p.u.]    | `Pgv4`   | Power of gain curve point 4             | 0.0           |
$G_V^{(5)}$           | [p.u.]    | `Gv5`    | Valve opening of gain curve point 5     | 0.0           |
$P_\mathrm{GV}^{(5)}$ | [p.u.]    | `Pgv5`   | Power of gain curve point 5             | 0.0           |
$I_\mathrm{block}$    | [integer] | `Iblock` | Valve limit initialization option       | 0             | Replaces a zero limit by the initial opening. 1: `Pmin`, 2: `Pmax`, 3: both

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_1, T_3, T_4, T_5, T_6, T_7\} \\
  T^\mathrm{rate} &> 0 \\
  K, T_2, D_1 &\ge 0 \\
  U_\mathrm{c} &< 0 < U_\mathrm{o} \\
  P^{\min} &\le P^{\max} \\
  K_\mathrm{HP} &> 0 \\
  G_V^{(k)} &< G_V^{(k+1)} \quad k \in \{1, \ldots, 4\},\ \text{curve supplied} \\
  P_\mathrm{GV}^{(k)} &\le P_\mathrm{GV}^{(k+1)} \quad k \in \{1, \ldots, 4\} \\
  P_\mathrm{GV}^{(1)} &< P_\mathrm{GV}^{(5)} \quad \text{curve supplied} \\
  G_V^{(1)} &\le P^{\min}, \quad P^{\max} \le G_V^{(5)} \quad \text{curve supplied} \\
  \epsilon &= 0 \\
  D_2 &= 0 \\
  I_\mathrm{block} &\in \{0, 1, 2, 3\}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{T^\mathrm{rate}} \\
  K_\mathrm{HP} &= K_1 + K_3 + K_5 + K_7 \\
  N_\mathrm{GV}(x) &= \begin{cases} x & \text{all curve points zero} \\
  P_\mathrm{GV}^{(1)} + \displaystyle\sum_{k=1}^{4} \text{linseg}\left(x;\, G_V^{(k)}, G_V^{(k+1)}, P_\mathrm{GV}^{(k+1)} - P_\mathrm{GV}^{(k)}\right) & \text{otherwise} \end{cases} \\
  P_\mathrm{v}^{\min}, P_\mathrm{v}^{\max} &= \text{valve limits after } I_\mathrm{block}\text{, set by initialization}
\end{aligned}
```

## Model Ports

Name      | Port   | Init  | Description
----------|--------|-------|------------------------------------------------
`speed`   | Input  | Known | Machine speed deviation
`pref`    | Input  | Known | Active-power reference
`paux`    | Input  | Known | Auxiliary power input
`pmech`   | Output | Known | High-pressure mechanical power output; required
`pmechlp` | Output | Known | Low-pressure mechanical power output

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description             | Note
----------------|--------|-------------------------|----------------------------------
$x_\mathrm{LL}$ | [p.u.] | Governor lead-lag state | State 1 in Fig. 1; component base
$P_\mathrm{v}$  | [p.u.] | Valve opening           | State 2 in Fig. 1; component base
$P_4$           | [p.u.] | Steam bowl power        | State 3 in Fig. 1; component base
$P_5$           | [p.u.] | Reheater power          | State 4 in Fig. 1; component base
$P_6$           | [p.u.] | Crossover power         | State 5 in Fig. 1; component base
$P_7$           | [p.u.] | Double-reheat power     | State 6 in Fig. 1; component base

#### Algebraic

Symbol                     | Units  | Description                    | Note
---------------------------|--------|--------------------------------|-----------------------------------------
$P_\mathrm{m}^\mathrm{HP}$ | [p.u.] | High-pressure mechanical power | System base; published through `pmech`
$P_\mathrm{m}^\mathrm{LP}$ | [p.u.] | Low-pressure mechanical power  | System base; published through `pmechlp`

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

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`deadband1`](../../../../CommonMath.md#type-i-deadband), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  \omega_\mathrm{db} &= \text{deadband1}(K\omega;\, -K D_1, K D_1) \\
  C_\mathrm{v} &= \text{leadlag}(\omega_\mathrm{db}, x_\mathrm{LL}; T_2, T_1)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_\mathrm{LL} + \dfrac{1}{T_1}(\omega_\mathrm{db} - x_\mathrm{LL}) \\
  0 &= -\dot{P}_\mathrm{v} + \text{antiwindup}\left(P_\mathrm{v}, \text{clamp}\left(\dfrac{1}{T_3}\left[k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - C_\mathrm{v} - P_\mathrm{v}\right];\, U_\mathrm{c}, U_\mathrm{o}\right);\, P_\mathrm{v}^{\min}, P_\mathrm{v}^{\max}\right) \\
  0 &= -\dot{P}_4 + \dfrac{1}{T_4}\left[N_\mathrm{GV}(P_\mathrm{v}) - P_4\right] \\
  0 &= -\dot{P}_5 + \dfrac{1}{T_5}(P_4 - P_5) \\
  0 &= -\dot{P}_6 + \dfrac{1}{T_6}(P_5 - P_6) \\
  0 &= -\dot{P}_7 + \dfrac{1}{T_7}(P_6 - P_7)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{base} P_\mathrm{m}^\mathrm{HP} + K_1 P_4 + K_3 P_5 + K_5 P_6 + K_7 P_7 \\
  0 &= -k_\mathrm{base} P_\mathrm{m}^\mathrm{LP} + K_2 P_4 + K_4 P_5 + K_6 P_6 + K_8 P_7
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol                     | Units  | JSON      | Description                           | Default
---------------------------|--------|-----------|---------------------------------------|--------
$P_\mathrm{m}^\mathrm{HP}$ | [p.u.] | `pmech`   | High-pressure mechanical power output |
$P_\mathrm{m}^\mathrm{LP}$ | [p.u.] | `pmechlp` | Low-pressure mechanical power output  |
$\omega$                   | [p.u.] | `speed`   | Machine speed deviation               | 0.0
$P^\mathrm{aux}$           | [p.u.] | `paux`    | Auxiliary power input                 | 0.0
$P^\mathrm{ref}$           | [p.u.] | `pref`    | Active-power reference                | 0.0

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  \omega_\mathrm{db} &\leftarrow \text{deadband1}(K\omega;\, -K D_1, K D_1) \\
  x_\mathrm{LL} &\leftarrow \omega_\mathrm{db} \\
  C_\mathrm{v} &\leftarrow x_\mathrm{LL} \\
  P_c &\leftarrow k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - x_\mathrm{LL} \\
  P_\mathrm{v}^{\max} &\leftarrow \begin{cases} \max(P_c, P^{\min}) & P^{\max} = 0,\ I_\mathrm{block} \in \{2, 3\} \\ P^{\max} & \text{otherwise} \end{cases} \\
  P_\mathrm{v}^{\min} &\leftarrow \begin{cases} \min(P_c, P_\mathrm{v}^{\max}) & P^{\min} = 0,\ I_\mathrm{block} \in \{1, 3\} \\ P^{\min} & \text{otherwise} \end{cases} \\
  P_\mathrm{v} &\leftarrow \min\left(\max\left(P_c, P_\mathrm{v}^{\min}\right), P_\mathrm{v}^{\max}\right) \\
  P_4 &\leftarrow N_\mathrm{GV}(P_\mathrm{v}) \\
  P_5 &\leftarrow P_4 \\
  P_6 &\leftarrow P_5 \\
  P_7 &\leftarrow P_6
\end{aligned}
```

A valve outside its limits starts at the nearest limit.

## Monitors

Monitor   | Units  | Description                           | Note
----------|--------|---------------------------------------|-----------------------------------------
`pmech`   | [p.u.] | High-pressure mechanical power output | $P_\mathrm{m}^\mathrm{HP}$ (system base)
`pmechlp` | [p.u.] | Low-pressure mechanical power output  | $P_\mathrm{m}^\mathrm{LP}$ (system base)
`valve`   | [p.u.] | Valve opening                         | $P_\mathrm{v}$ (component base)
