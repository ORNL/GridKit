# GASTGE

GASTGE is the PSLF gas turbine-governor model GAST_GE with a speed droop, an
exhaust-temperature load limit, a valve opening rate that drops after a
sustained load pickup, and a nonlinear gain curve.

## Notes

- `db1pu` applies to speed. The smooth deadband is evaluated on the system
  frequency base $f^\mathrm{sys}$.
- $R_\mathrm{lim}$ limits only the opening rate of the valve.
- The gain curve is constant beyond its end points.
- `Dturb` is on the turbine rating. Fig. 1 does not show it.
- The deadband hysteresis `Err` and the backlash `db2pu` are not modeled and
  must be zero.

## Block Diagram

![GASTGE governor block diagram](../../../../../docs/Figures/PhasorDynamics/GASTGE/diagram.png)

Figure 1: GASTGE governor model. Figure courtesy of the
[PowerWorld GASTGE model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20GAST_GE.htm).

## Model Parameters

Symbol                | Units    | JSON    | Description                                    | Typical Value | Note
----------------------|----------|---------|------------------------------------------------|---------------|--------------------------------
$P^\mathrm{cap}$      | [MW]     | `MWCap` | Turbine-rating power base                      | 100.0         | Required
$R$                   | [p.u.]   | `R`     | Permanent droop                                | 0.05          |
$T_1$                 | [s]      | `T1`    | Governor mechanism time constant               | 0.4           |
$T_2$                 | [s]      | `T2`    | Turbine power time constant                    | 0.1           |
$T_3$                 | [s]      | `T3`    | Turbine exhaust temperature time constant      | 3.0           |
$L^{\max}$            | [p.u.]   | `Lmax`  | Ambient temperature load limit                 | 1.0           |
$K_T$                 | [p.u.]   | `Kt`    | Temperature limiter gain                       | 3.0           |
$V^{\max}$            | [p.u.]   | `Vmax`  | Maximum valve position                         | 1.0           |
$V^{\min}$            | [p.u.]   | `Vmin`  | Minimum valve position                         | -0.05         |
$D_\mathrm{turb}$     | [p.u.]   | `Dturb` | Turbine damping coefficient                    | 0.0           |
$F_\mathrm{idle}$     | [p.u.]   | `Fidle` | Fuel flow at zero power output                 | 0.0           |
$R^{\max}$            | [p.u./s] | `Rmax`  | Maximum valve opening rate                     | 1.0           |
$L_\mathrm{inc}$      | [p.u.]   | `Linc`  | Valve position change allowed at the fast rate | 0.05          |
$T_\mathrm{ltr}$      | [s]      | `Tltr`  | Valve position averaging time constant         | 10.0          |
$L_\mathrm{trat}$     | [p.u./s] | `Ltrat` | Maximum long-term valve opening rate           | 0.02          |
$A$                   | [-]      | `A`     | Turbine lead scale factor                      | 0.0           |
$B$                   | [-]      | `B`     | Turbine lag scale factor                       | 1.0           |
$D_1$                 | [p.u.]   | `db1pu` | Speed deadband half-width                      | 0.0           |
$\epsilon$            | [p.u.]   | `Err`   | Deadband hysteresis                            | 0.0           | Nonzero values are rejected
$D_2$                 | [p.u.]   | `db2pu` | Valve backlash width                           | 0.0           | Nonzero values are rejected
$G_V^{(1)}$           | [p.u.]   | `Gv1`   | Fuel flow above idle of gain curve point 1     | 0.0           | All points zero: identity curve
$P_\mathrm{GV}^{(1)}$ | [p.u.]   | `Pgv1`  | Power of gain curve point 1                    | 0.0           |
$G_V^{(2)}$           | [p.u.]   | `Gv2`   | Fuel flow above idle of gain curve point 2     | 0.0           |
$P_\mathrm{GV}^{(2)}$ | [p.u.]   | `Pgv2`  | Power of gain curve point 2                    | 0.0           |
$G_V^{(3)}$           | [p.u.]   | `Gv3`   | Fuel flow above idle of gain curve point 3     | 0.0           |
$P_\mathrm{GV}^{(3)}$ | [p.u.]   | `Pgv3`  | Power of gain curve point 3                    | 0.0           |
$G_V^{(4)}$           | [p.u.]   | `Gv4`   | Fuel flow above idle of gain curve point 4     | 0.0           |
$P_\mathrm{GV}^{(4)}$ | [p.u.]   | `Pgv4`  | Power of gain curve point 4                    | 0.0           |
$G_V^{(5)}$           | [p.u.]   | `Gv5`   | Fuel flow above idle of gain curve point 5     | 0.0           |
$P_\mathrm{GV}^{(5)}$ | [p.u.]   | `Pgv5`  | Power of gain curve point 5                    | 0.0           |
$G_V^{(6)}$           | [p.u.]   | `Gv6`   | Fuel flow above idle of gain curve point 6     | 0.0           |
$P_\mathrm{GV}^{(6)}$ | [p.u.]   | `Pgv6`  | Power of gain curve point 6                    | 0.0           |
$K_a$                 | [p.u.]   | `Ka`    | Governor gain                                  | 1.0           |
$T_4$                 | [s]      | `T4`    | Governor lead time constant                    | 0.0           |
$T_5$                 | [s]      | `T5`    | Governor lag time constant                     | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_1, T_2, T_3, T_\mathrm{ltr}, T_5\} \\
  P^\mathrm{cap} &> 0 \\
  K_T, L_\mathrm{inc}, D_1, T_4 &\ge 0 \\
  R &> 0 \\
  K_a &> 0 \\
  B &> 0 \\
  R^{\max}, L_\mathrm{trat} &> 0 \\
  V^{\min} &< V^{\max} \\
  G_V^{(k)} &< G_V^{(k+1)} \quad k \in \{1, \ldots, 5\},\ \text{curve supplied} \\
  P_\mathrm{GV}^{(k)} &\le P_\mathrm{GV}^{(k+1)} \quad k \in \{1, \ldots, 5\} \\
  P_\mathrm{GV}^{(1)} &< P_\mathrm{GV}^{(6)} \quad \text{curve supplied} \\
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
  N_\mathrm{GV}(x) &= \begin{cases} x & \text{all curve points zero} \\
  P_\mathrm{GV}^{(1)} + \displaystyle\sum_{k=1}^{5} \text{linseg}\left(x;\, G_V^{(k)}, G_V^{(k+1)}, P_\mathrm{GV}^{(k+1)} - P_\mathrm{GV}^{(k)}\right) & \text{otherwise} \end{cases}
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

Symbol           | Units  | Description             | Note
-----------------|--------|-------------------------|----------------------------------
$x_\mathrm{LL}$  | [p.u.] | Governor lead-lag state | State 1 in Fig. 1; component base
$V$              | [p.u.] | Valve position          | State 2 in Fig. 1; component base
$x_\mathrm{T}$   | [p.u.] | Turbine lead-lag state  | State 3 in Fig. 1; component base
$T_\mathrm{ex}$  | [p.u.] | Exhaust temperature     | State 4 in Fig. 1; component base
$V^\mathrm{avg}$ | [p.u.] | Averaged valve position | State 5 in Fig. 1; component base

#### Algebraic

Symbol         | Units  | Description      | Note
---------------|--------|------------------|---------------------------------------
$P_\mathrm{m}$ | [p.u.] | Mechanical power | System base; published through `pmech`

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

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`deadband1`](../../../../CommonMath.md#type-i-deadband), [`leadlag`](../../../../CommonMath.md#lead-lag), [`min`](../../../../CommonMath.md#minimum).

```math
\begin{aligned}
  \omega_\mathrm{db} &= \dfrac{1}{f^\mathrm{sys}}\text{deadband1}(f^\mathrm{sys}\omega;\, -f^\mathrm{sys}D_1, f^\mathrm{sys}D_1) \\
  e_P &= k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - \dfrac{\omega_\mathrm{db}}{R} \\
  V_\mathrm{gov} &= K_a\,\text{leadlag}(e_P, x_\mathrm{LL}; T_4, T_5) \\
  V_\mathrm{temp} &= F_\mathrm{idle} + L^{\max} - K_T(T_\mathrm{ex} - L^{\max}) \\
  R_\mathrm{lim} &= R^{\max} + (L_\mathrm{trat} - R^{\max})\,\text{above}(V - V^\mathrm{avg};\, L_\mathrm{inc}) \\
  P_\mathrm{turb} &= \text{leadlag}(V - F_\mathrm{idle}, x_\mathrm{T}; A T_2, B T_2)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_\mathrm{LL} + \dfrac{1}{T_5}(e_P - x_\mathrm{LL}) \\
  0 &= -\dot{V} + \text{antiwindup}\left(V, \text{min}\left(\dfrac{1}{T_1}\left[\text{min}(V_\mathrm{gov}, V_\mathrm{temp}) - V\right], R_\mathrm{lim}\right);\, V^{\min}, V^{\max}\right) \\
  0 &= -\dot{x}_\mathrm{T} + \dfrac{1}{B T_2}(V - F_\mathrm{idle} - x_\mathrm{T}) \\
  0 &= -\dot{T}_\mathrm{ex} + \dfrac{1}{T_3}(P_\mathrm{turb} - T_\mathrm{ex}) \\
  0 &= -\dot{V}^\mathrm{avg} + \dfrac{1}{T_\mathrm{ltr}}(V - V^\mathrm{avg})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{base} P_\mathrm{m} + N_\mathrm{GV}(P_\mathrm{turb}) - D_\mathrm{turb}\omega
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
  P_\mathrm{GV} &\leftarrow k_\mathrm{base} P_\mathrm{m} + D_\mathrm{turb}\omega \\
  x_\mathrm{T} &\leftarrow N_\mathrm{GV}^{-1}(P_\mathrm{GV}) \\
  T_\mathrm{ex} &\leftarrow x_\mathrm{T} \\
  V &\leftarrow x_\mathrm{T} + F_\mathrm{idle} \\
  V^\mathrm{avg} &\leftarrow V \\
  R_\mathrm{lim} &\leftarrow R^{\max} + (L_\mathrm{trat} - R^{\max})\,\text{above}(0;\, L_\mathrm{inc}) \\
  V_\mathrm{LV} &\leftarrow V + T_1\,\text{min}^{-1}(0;\, R_\mathrm{lim}) \\
  V_\mathrm{temp} &\leftarrow F_\mathrm{idle} + L^{\max} - K_T(T_\mathrm{ex} - L^{\max}) \\
  x_\mathrm{LL} &\leftarrow \dfrac{1}{K_a}\text{min}^{-1}(V_\mathrm{LV};\, V_\mathrm{temp}) \\
  \omega_\mathrm{db} &\leftarrow \dfrac{1}{f^\mathrm{sys}}\text{deadband1}(f^\mathrm{sys}\omega;\, -f^\mathrm{sys}D_1, f^\mathrm{sys}D_1)
\end{aligned}
```

Initialization rejects $P_\mathrm{GV}$ outside the gain curve, $V$ outside
$[V^{\min}, V^{\max}]$, and an active temperature limit.

### Output Initialization

```math
\begin{aligned}
  P^\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}\left(x_\mathrm{LL} + \dfrac{\omega_\mathrm{db}}{R}\right) - P^\mathrm{aux}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor       | Units  | Description             | Note
--------------|--------|-------------------------|---------------------------------
`pmech`       | [p.u.] | Mechanical power output | $P_\mathrm{m}$ (system base)
`valve`       | [p.u.] | Valve position          | $V$ (component base)
`temperature` | [p.u.] | Exhaust temperature     | $T_\mathrm{ex}$ (component base)
