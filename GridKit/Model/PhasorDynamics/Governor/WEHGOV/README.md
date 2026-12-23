# WEHGOV

WEHGOV is the Woodward electric hydro governor model with a PID controller,
droop on governor output, gate position or electrical power, a pilot and a
distribution valve, and a nonlinear single-penstock turbine with flow and power
curves.

## Notes

- `Feedback` of 1 selects droop on governor output. `Feedback` of 0 selects
  droop on electrical power with `RpermPE` and on gate position with
  `RpermGate`.
- Speed enters the control error. Fig. 1 omits that input.
- `SpeedDeadband` applies to the control error. The smooth deadband is
  evaluated on the system frequency base $f^\mathrm{sys}$.
- The distribution valve is carried as the gate velocity $v$, its state in Fig.
  1 over $T_G$.
- The smooth antiwindup lets $v$ creep past its limits, so the gate integrator
  takes it through a clamp.
- Both curves are constant beyond their end points.

## Block Diagram

![WEHGOV governor block diagram](../../../../../docs/Figures/PhasorDynamics/WEHGOV/diagram.png)

Figure 1: WEHGOV governor model. Figure courtesy of the
[PowerWorld WEHGOV model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20WEHGOV.htm).

## Model Parameters

Symbol                 | Units     | JSON            | Description                                         | Typical Value | Note
-----------------------|-----------|-----------------|-----------------------------------------------------|---------------|----------------------------------------------------------
$T^\mathrm{rate}$      | [MW]      | `Trate`         | Turbine-rating power base                           | 100.0         | Required
$M_\mathrm{fb}$        | [integer] | `Feedback`      | Droop feedback signal selector                      | 1             | 0: electrical power and gate position; 1: governor output
$R_\mathrm{gate}$      | [p.u.]    | `RpermGate`     | Permanent droop on governor output or gate position | 0.05          |
$R_\mathrm{elec}$      | [p.u.]    | `RpermPE`       | Permanent droop on electrical power                 | 0.0           |
$T_\mathrm{PE}$        | [s]       | `Tpe`           | Electrical power transducer time constant           | 0.05          |
$K_P$                  | [p.u.]    | `Kp`            | Proportional gain                                   | 1.8           |
$K_I$                  | [p.u./s]  | `Ki`            | Integral gain                                       | 0.25          |
$K_D$                  | [s]       | `Kd`            | Derivative gain                                     | 0.3           |
$T_D$                  | [s]       | `Td`            | Derivative filter time constant                     | 0.05          |
$T_P$                  | [s]       | `Tp`            | Pilot valve time constant                           | 0.05          |
$T_\mathrm{DV}$        | [s]       | `Tdv`           | Distribution valve time constant                    | 0.05          |
$T_G$                  | [s]       | `Tg`            | Gate servo time constant                            | 0.5           |
$V_\mathrm{open}$      | [p.u./s]  | `GTMXOP`        | Maximum gate opening velocity                       | 0.2           |
$V_\mathrm{close}$     | [p.u./s]  | `GTMXCL`        | Maximum gate closing velocity, negative             | -0.2          |
$G^{\max}$             | [p.u.]    | `Gmax`          | Maximum gate opening                                | 1.0           |
$G^{\min}$             | [p.u.]    | `Gmin`          | Minimum gate opening                                | 0.0           |
$D_\mathrm{turb}$      | [p.u.]    | `Dturb`         | Turbine damping coefficient                         | 0.2           |
$T_W$                  | [s]       | `Tw`            | Water inertia time constant                         | 1.0           |
$D_1$                  | [p.u.]    | `SpeedDeadband` | Control error deadband half-width                   | 0.0           |
$D_\mathrm{PV}$        | [p.u.]    | `DPV`           | Pilot valve limit margin                            | 0.0           |
$D_\mathrm{ICN}$       | [p.u.]    | `DICN`          | Integral controller limit margin                    | 0.0           |
$G_V^{(1)}$            | [p.u.]    | `Gate1`         | Gate point 1 of the flow curve                      | 0.0           |
$G_V^{(2)}$            | [p.u.]    | `Gate2`         | Gate point 2 of the flow curve                      | 0.25          |
$G_V^{(3)}$            | [p.u.]    | `Gate3`         | Gate point 3 of the flow curve                      | 0.5           |
$G_V^{(4)}$            | [p.u.]    | `Gate4`         | Gate point 4 of the flow curve                      | 0.75          |
$G_V^{(5)}$            | [p.u.]    | `Gate5`         | Gate point 5 of the flow curve                      | 1.0           |
$Q_\mathrm{GV}^{(1)}$  | [p.u.]    | `FlowG1`        | Flow point 1 of the flow curve                      | 0.0           |
$Q_\mathrm{GV}^{(2)}$  | [p.u.]    | `FlowG2`        | Flow point 2 of the flow curve                      | 0.3           |
$Q_\mathrm{GV}^{(3)}$  | [p.u.]    | `FlowG3`        | Flow point 3 of the flow curve                      | 0.55          |
$Q_\mathrm{GV}^{(4)}$  | [p.u.]    | `FlowG4`        | Flow point 4 of the flow curve                      | 0.78          |
$Q_\mathrm{GV}^{(5)}$  | [p.u.]    | `FlowG5`        | Flow point 5 of the flow curve                      | 1.0           |
$Q_P^{(1)}$            | [p.u.]    | `FlowP1`        | Flow point 1 of the power curve                     | 0.1           |
$Q_P^{(2)}$            | [p.u.]    | `FlowP2`        | Flow point 2 of the power curve                     | 0.2           |
$Q_P^{(3)}$            | [p.u.]    | `FlowP3`        | Flow point 3 of the power curve                     | 0.3           |
$Q_P^{(4)}$            | [p.u.]    | `FlowP4`        | Flow point 4 of the power curve                     | 0.4           |
$Q_P^{(5)}$            | [p.u.]    | `FlowP5`        | Flow point 5 of the power curve                     | 0.5           |
$Q_P^{(6)}$            | [p.u.]    | `FlowP6`        | Flow point 6 of the power curve                     | 0.6           |
$Q_P^{(7)}$            | [p.u.]    | `FlowP7`        | Flow point 7 of the power curve                     | 0.7           |
$Q_P^{(8)}$            | [p.u.]    | `FlowP8`        | Flow point 8 of the power curve                     | 0.8           |
$Q_P^{(9)}$            | [p.u.]    | `FlowP9`        | Flow point 9 of the power curve                     | 0.9           |
$Q_P^{(10)}$           | [p.u.]    | `FlowP10`       | Flow point 10 of the power curve                    | 1.0           |
$P_\mathrm{ss}^{(1)}$  | [p.u.]    | `PMECH1`        | Power point 1 of the power curve                    | 0.0           |
$P_\mathrm{ss}^{(2)}$  | [p.u.]    | `PMECH2`        | Power point 2 of the power curve                    | 0.1           |
$P_\mathrm{ss}^{(3)}$  | [p.u.]    | `PMECH3`        | Power point 3 of the power curve                    | 0.21          |
$P_\mathrm{ss}^{(4)}$  | [p.u.]    | `PMECH4`        | Power point 4 of the power curve                    | 0.33          |
$P_\mathrm{ss}^{(5)}$  | [p.u.]    | `PMECH5`        | Power point 5 of the power curve                    | 0.46          |
$P_\mathrm{ss}^{(6)}$  | [p.u.]    | `PMECH6`        | Power point 6 of the power curve                    | 0.59          |
$P_\mathrm{ss}^{(7)}$  | [p.u.]    | `PMECH7`        | Power point 7 of the power curve                    | 0.72          |
$P_\mathrm{ss}^{(8)}$  | [p.u.]    | `PMECH8`        | Power point 8 of the power curve                    | 0.84          |
$P_\mathrm{ss}^{(9)}$  | [p.u.]    | `PMECH9`        | Power point 9 of the power curve                    | 0.94          |
$P_\mathrm{ss}^{(10)}$ | [p.u.]    | `PMECH10`       | Power point 10 of the power curve                   | 1.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{PE}, T_D, T_P, T_\mathrm{DV}, T_G, T_W\} \\
  T^\mathrm{rate} &> 0 \\
  D_1, D_\mathrm{PV}, D_\mathrm{ICN} &\ge 0 \\
  M_\mathrm{fb} &\in \{0, 1\} \\
  V_\mathrm{close} &< 0 < V_\mathrm{open} \\
  G^{\min} &< G^{\max} \\
  G_V^{(k)} &< G_V^{(k+1)} \\
  0 &\le Q_\mathrm{GV}^{(1)}, \quad Q_\mathrm{GV}^{(k)} \le Q_\mathrm{GV}^{(k+1)} \\
  G_V^{(1)} &\le G^{\min}, \quad G^{\max} \le G_V^{(5)} \\
  Q_P^{(k)} &< Q_P^{(k+1)} \\
  P_\mathrm{ss}^{(k)} &\le P_\mathrm{ss}^{(k+1)}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{T^\mathrm{rate}} \\
  s_u &= \begin{cases} 1 & M_\mathrm{fb} = 1 \\
  0 & \text{otherwise} \end{cases}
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

Symbol          | Units    | Description               | Note
----------------|----------|---------------------------|---------------------------------------------------------
$x_\mathrm{PV}$ | [p.u.]   | Pilot valve position      | State 1 in Fig. 1; component base
$v$             | [p.u./s] | Gate velocity             | State 2 in Fig. 1 over $T_G$
$g$             | [p.u.]   | Gate position             | State 3 in Fig. 1; component base
$q$             | [p.u.]   | Turbine flow              | State 4 in Fig. 1; component base
$x_D$           | [p.u.]   | Derivative washout state  | State 5 in Fig. 1
$x_I$           | [p.u.]   | Integral controller state | State 6 in Fig. 1; component base
$x_\mathrm{e}$  | [p.u.]   | Filtered electrical power | State 7 in Fig. 1 over $R_\mathrm{elec}$; component base

#### Algebraic

Symbol           | Units  | Description                      | Note
-----------------|--------|----------------------------------|---------------------------------------
$u$              | [p.u.] | Governor output                  | Component base
$q_\mathrm{ss}$  | [p.u.] | Steady-state flow at rated head  | Component base
$H$              | [p.u.] | Turbine head                     | Component base
$P_\mathrm{mss}$ | [p.u.] | Steady-state power at rated head | Component base
$P_\mathrm{m}$   | [p.u.] | Mechanical power                 | System base; published through `pmech`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description              | Note
-----------------|--------|--------------------------|-----------------------------------------------------------------------------------------
$\omega$         | [p.u.] | Machine speed deviation  | Signal port `speed`
$P_\mathrm{e}$   | [p.u.] | Machine electrical power | Signal port `pelec`; system base; Required when `Feedback` is 0 and `RpermPE` is nonzero
$P^\mathrm{ref}$ | [p.u.] | Active-power reference   | Signal port `pref`; system base
$P^\mathrm{aux}$ | [p.u.] | Auxiliary power input    | Signal port `paux`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband).

```math
\begin{aligned}
  e_R &= R_\mathrm{gate}\left[g + s_u(u - g)\right] + (1 - s_u)R_\mathrm{elec}x_\mathrm{e} \\
  e &= k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - \omega - e_R \\
  e_D &= \dfrac{1}{f^\mathrm{sys}}\text{deadband2}(f^\mathrm{sys}e;\, -f^\mathrm{sys}D_1, f^\mathrm{sys}D_1)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_\mathrm{PV} + \text{antiwindup}\left(x_\mathrm{PV}, \dfrac{1}{T_P}(u - x_\mathrm{PV});\, G^{\min} - D_\mathrm{PV}, G^{\max} + D_\mathrm{PV}\right) \\
  0 &= -\dot{v} + \text{antiwindup}\left(v, \dfrac{1}{T_\mathrm{DV}}\left[\dfrac{1}{T_G}(x_\mathrm{PV} - g) - v\right];\, V_\mathrm{close}, V_\mathrm{open}\right) \\
  0 &= -\dot{g} + \text{antiwindup}\left(g, \text{clamp}(v;\, V_\mathrm{close}, V_\mathrm{open});\, G^{\min}, G^{\max}\right) \\
  0 &= -\dot{q} + \dfrac{1}{T_W}(1 - H) \\
  0 &= -\dot{x}_D + \dfrac{1}{T_D}(e_D - x_D) \\
  0 &= -\dot{x}_I + \text{antiwindup}\left(x_I, K_I e_D;\, G^{\min} - D_\mathrm{ICN}, G^{\max} + D_\mathrm{ICN}\right) \\
  0 &= -\dot{x}_\mathrm{e} + \dfrac{1}{T_\mathrm{PE}}(k_\mathrm{base}P_\mathrm{e} - x_\mathrm{e})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -u + x_I + K_P e_D + \dfrac{K_D}{T_D}(e_D - x_D) \\
  0 &= -q_\mathrm{ss} + N_Q(g) \\
  0 &= -q^2 + H q_\mathrm{ss}^2 \\
  0 &= -P_\mathrm{mss} + N_P(q) \\
  0 &= -k_\mathrm{base} P_\mathrm{m} + H P_\mathrm{mss} - D_\mathrm{turb}\omega g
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
  H &\leftarrow 1 \\
  g &\leftarrow \text{root of } k_\mathrm{base}P_\mathrm{m} = N_P\left(N_Q(g)\right) - D_\mathrm{turb}\omega g \text{ in } [G^{\min}, G^{\max}] \\
  q_\mathrm{ss} &\leftarrow N_Q(g) \\
  q &\leftarrow q_\mathrm{ss} \\
  P_\mathrm{mss} &\leftarrow N_P(q) \\
  v &\leftarrow \text{clamp}^{-1}(0;\, V_\mathrm{close}, V_\mathrm{open}) \\
  x_\mathrm{PV} &\leftarrow g + T_G v \\
  u &\leftarrow x_\mathrm{PV} \\
  x_I &\leftarrow u \\
  x_D &\leftarrow 0 \\
  x_\mathrm{e} &\leftarrow k_\mathrm{base}P_\mathrm{e} \\
  e_R &\leftarrow R_\mathrm{gate}\left[g + s_u(u - g)\right] + (1 - s_u)R_\mathrm{elec}x_\mathrm{e}
\end{aligned}
```

Initialization rejects a power that no gate in $[G^{\min}, G^{\max}]$ gives and
$x_\mathrm{PV}$ or $x_I$ outside its limits.

### Output Initialization

```math
\begin{aligned}
  P^\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}(\omega + e_R) - P^\mathrm{aux}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor          | Units  | Description             | Note
-----------------|--------|-------------------------|-----------------------------
`pmech`          | [p.u.] | Mechanical power output | $P_\mathrm{m}$ (system base)
`governoroutput` | [p.u.] | Governor output         | $u$ (component base)
`gate`           | [p.u.] | Gate position           | $g$ (component base)
`flow`           | [p.u.] | Turbine flow            | $q$ (component base)
`head`           | [p.u.] | Turbine head            | $H$ (component base)

## Appendix A: Turbine Curves

The flow curve $N_Q$ passes through the points
$(G_V^{(k)}, Q_\mathrm{GV}^{(k)})$ and the power curve $N_P$ through
$(Q_P^{(k)}, P_\mathrm{ss}^{(k)})$. Both use the smooth
[`linseg`](../../../../CommonMath.md#linear-segment).

```math
\begin{aligned}
  N_Q(g) &=
    Q_\mathrm{GV}^{(1)}
    + \sum_{k=1}^{4} \text{linseg}\left(g;\, G_V^{(k)}, G_V^{(k+1)}, Q_\mathrm{GV}^{(k+1)} - Q_\mathrm{GV}^{(k)}\right) \\
  N_P(q) &=
    P_\mathrm{ss}^{(1)}
    + \sum_{k=1}^{9} \text{linseg}\left(q;\, Q_P^{(k)}, Q_P^{(k+1)}, P_\mathrm{ss}^{(k+1)} - P_\mathrm{ss}^{(k)}\right)
\end{aligned}
```
