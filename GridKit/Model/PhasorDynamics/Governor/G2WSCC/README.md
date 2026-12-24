# G2WSCC

G2WSCC is the WECC G2 double-derivative hydro turbine-governor model with droop
on governor output or electrical power, a rate-limited gate servo, a nonlinear
gain curve, and a linear penstock.

## Notes

- The droop uses electrical power when `Tt` is positive and governor output
  when `Tt` is zero.
- `db1` is in Hz and applies to speed on the system frequency base
  $f^\mathrm{sys}$.
- The deadband hysteresis `Eps` and the gate backlash `db2` are not modeled and
  must be zero.
- The smooth antiwindup lets $c$ and $v$ creep past their limits, so the gate
  servo takes them through a clamp.

## Block Diagram

![G2WSCC governor block diagram](../../../../../docs/Figures/PhasorDynamics/G2WSCC/diagram.png)

Figure 1: G2WSCC governor model. Figure courtesy of the
[PowerWorld G2WSCC model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20G2WSCC.htm).

## Model Parameters

Symbol                | Units    | JSON       | Description                             | Typical Value | Note
----------------------|----------|------------|-----------------------------------------|---------------|-----------------------------------
$P^\mathrm{cap}$      | [MW]     | `MWCap`    | Turbine-rating power base               | 100.0         | Required
$P^{\max}$            | [p.u.]   | `Pmax`     | Maximum gate opening                    | 1.0           |
$P^{\min}$            | [p.u.]   | `Pmin`     | Minimum gate opening                    | 0.0           |
$R$                   | [p.u.]   | `R`        | Permanent droop                         | 0.05          |
$T_D$                 | [s]      | `Td`       | Input filter time constant              | 0.05          |
$T_F$                 | [s]      | `Tf`       | Derivative filter time constant         | 0.05          |
$T_P$                 | [s]      | `Tp`       | Gate servo time constant                | 0.05          |
$V_\mathrm{open}$     | [p.u./s] | `Velopen`  | Maximum gate opening velocity           | 0.2           |
$V_\mathrm{close}$    | [p.u./s] | `Velclose` | Maximum gate closing velocity, negative | -0.2          |
$K_1$                 | [s]      | `K1`       | First derivative gain                   | 6.0           |
$K_2$                 | [s^2]    | `K2`       | Double derivative gain                  | 2.0           |
$K_I$                 | [p.u./s] | `Ki`       | Integral gain                           | 0.3           |
$K_G$                 | [p.u./s] | `Kg`       | Gate servo gain                         | 2.0           |
$T_\mathrm{turb}$     | [s]      | `Tturb`    | Turbine time constant                   | 1.0           |
$A_\mathrm{turb}$     | [-]      | `Aturb`    | Turbine lead factor                     | -1.0          |
$B_\mathrm{turb}$     | [-]      | `Bturb`    | Turbine lag factor                      | 0.5           |
$T_T$                 | [s]      | `Tt`       | Power feedback time constant            | 0.0           | Zero selects governor output droop
$D_1$                 | [Hz]     | `db1`      | Speed deadband half-width               | 0.0           |
$\epsilon$            | [Hz]     | `Eps`      | Deadband hysteresis                     | 0.0           | Nonzero values are rejected
$D_2$                 | [MW]     | `db2`      | Gate backlash width                     | 0.0           | Nonzero values are rejected
$G_V^{(1)}$           | [p.u.]   | `Gv1`      | Gate position of gain curve point 1     | 0.0           | All points zero: identity curve
$P_\mathrm{GV}^{(1)}$ | [p.u.]   | `Pgv1`     | Power of gain curve point 1             | 0.0           |
$G_V^{(2)}$           | [p.u.]   | `Gv2`      | Gate position of gain curve point 2     | 0.0           |
$P_\mathrm{GV}^{(2)}$ | [p.u.]   | `Pgv2`     | Power of gain curve point 2             | 0.0           |
$G_V^{(3)}$           | [p.u.]   | `Gv3`      | Gate position of gain curve point 3     | 0.0           |
$P_\mathrm{GV}^{(3)}$ | [p.u.]   | `Pgv3`     | Power of gain curve point 3             | 0.0           |
$G_V^{(4)}$           | [p.u.]   | `Gv4`      | Gate position of gain curve point 4     | 0.0           |
$P_\mathrm{GV}^{(4)}$ | [p.u.]   | `Pgv4`     | Power of gain curve point 4             | 0.0           |
$G_V^{(5)}$           | [p.u.]   | `Gv5`      | Gate position of gain curve point 5     | 0.0           |
$P_\mathrm{GV}^{(5)}$ | [p.u.]   | `Pgv5`     | Power of gain curve point 5             | 0.0           |
$G_V^{(6)}$           | [p.u.]   | `Gv6`      | Gate position of gain curve point 6     | 0.0           |
$P_\mathrm{GV}^{(6)}$ | [p.u.]   | `Pgv6`     | Power of gain curve point 6             | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_D, T_F, T_P, T_\mathrm{turb}\} \\
  P^\mathrm{cap} &> 0 \\
  T_T, D_1 &\ge 0 \\
  K_I &> 0 \\
  K_G &> 0 \\
  V_\mathrm{close} &< 0 < V_\mathrm{open} \\
  P^{\min} &< P^{\max} \\
  B_\mathrm{turb} &> 0 \\
  G_V^{(k)} &< G_V^{(k+1)} \quad k \in \{1, \ldots, 5\},\ \text{curve supplied} \\
  P_\mathrm{GV}^{(k)} &\le P_\mathrm{GV}^{(k+1)} \quad k \in \{1, \ldots, 5\} \\
  P_\mathrm{GV}^{(1)} &< P_\mathrm{GV}^{(6)} \quad \text{curve supplied} \\
  G_V^{(1)} &\le P^{\min}, \quad P^{\max} \le G_V^{(6)} \quad \text{curve supplied} \\
  \epsilon &= 0 \\
  D_2 &= 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{P^\mathrm{cap}} \\
  s_\mathrm{e} &= \begin{cases} 1 & T_T > 0 \\
  0 & \text{otherwise} \end{cases} \\
  T_T &\leftarrow \max(T_T, \epsilon_T) \\
  N_\mathrm{GV}(x) &= \begin{cases} x & \text{all curve points zero} \\
  P_\mathrm{GV}^{(1)} + \displaystyle\sum_{k=1}^{5} \text{linseg}\left(x;\, G_V^{(k)}, G_V^{(k+1)}, P_\mathrm{GV}^{(k+1)} - P_\mathrm{GV}^{(k)}\right) & \text{otherwise} \end{cases}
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

Symbol         | Units    | Description                     | Note
---------------|----------|---------------------------------|----------------------------------
$x_T$          | [p.u.]   | Turbine lead-lag state          | State 1 in Fig. 1; component base
$x_1$          | [p.u.]   | Input filter state              | State 2 in Fig. 1
$x_2$          | [p.u.]   | First derivative washout state  | States 3 and 4 in Fig. 1
$x_3$          | [p.u./s] | Second derivative washout state | State 5 in Fig. 1
$c$            | [p.u.]   | Governor output                 | State 6 in Fig. 1; component base
$x_\mathrm{e}$ | [p.u.]   | Filtered electrical power       | State 7 in Fig. 1; component base
$v$            | [p.u./s] | Gate velocity                   | State 8 in Fig. 1
$g$            | [p.u.]   | Gate position                   | State 9 in Fig. 1; component base

#### Algebraic

Symbol          | Units  | Description      | Note
----------------|--------|------------------|---------------------------------------
$P_\mathrm{GV}$ | [p.u.] | Gain-curve power | Component base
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
  d_1 &= \dfrac{1}{T_F}(x_1 - x_2) \\
  d_2 &= \dfrac{1}{T_F}(d_1 - x_3) \\
  P_\mathrm{fb} &= c + s_\mathrm{e}(x_\mathrm{e} - c)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_T + \dfrac{1}{B_\mathrm{turb}T_\mathrm{turb}}(P_\mathrm{GV} - x_T) \\
  0 &= -\dot{x}_1 + \dfrac{1}{T_D}(\omega_\mathrm{db} - x_1) \\
  0 &= -\dot{x}_2 + d_1 \\
  0 &= -\dot{x}_3 + d_2 \\
  0 &= -\dot{c} + \text{antiwindup}\left(c, K_I\left[k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - x_1 - K_1 d_1 - K_2 d_2 - R P_\mathrm{fb}\right];\, P^{\min}, P^{\max}\right) \\
  0 &= -\dot{x}_\mathrm{e} + \dfrac{1}{T_T}(k_\mathrm{base}P_\mathrm{e} - x_\mathrm{e}) \\
  0 &= -\dot{v} + \text{antiwindup}\left(v, \dfrac{1}{T_P}\left[K_G(\text{clamp}(c;\, P^{\min}, P^{\max}) - g) - v\right];\, V_\mathrm{close}, V_\mathrm{open}\right) \\
  0 &= -\dot{g} + \text{antiwindup}\left(g, \text{clamp}(v;\, V_\mathrm{close}, V_\mathrm{open});\, P^{\min}, P^{\max}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -P_\mathrm{GV} + N_\mathrm{GV}(g) \\
  0 &= -k_\mathrm{base} P_\mathrm{m} + \text{leadlag}(P_\mathrm{GV}, x_T; A_\mathrm{turb}T_\mathrm{turb}, B_\mathrm{turb}T_\mathrm{turb})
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
  P_\mathrm{GV} &\leftarrow k_\mathrm{base}P_\mathrm{m} \\
  x_T &\leftarrow P_\mathrm{GV} \\
  g &\leftarrow N_\mathrm{GV}^{-1}(P_\mathrm{GV}) \\
  v &\leftarrow \text{clamp}^{-1}(0;\, V_\mathrm{close}, V_\mathrm{open}) \\
  c_g &\leftarrow g + \dfrac{v}{K_G} \\
  c &\leftarrow \text{clamp}^{-1}(c_g;\, P^{\min}, P^{\max}) \\
  x_\mathrm{e} &\leftarrow k_\mathrm{base}P_\mathrm{e} \\
  P_\mathrm{fb} &\leftarrow c + s_\mathrm{e}(x_\mathrm{e} - c) \\
  x_1 &\leftarrow \dfrac{1}{f^\mathrm{sys}}\text{deadband1}(f^\mathrm{sys}\omega;\, -D_1, D_1) \\
  x_2 &\leftarrow x_1 \\
  x_3 &\leftarrow 0
\end{aligned}
```

Initialization rejects $P_\mathrm{GV}$ outside the gain curve $g$ outside
$[P^{\min}, P^{\max}]$, and $c_g$ outside $(P^{\min}, P^{\max})$.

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
