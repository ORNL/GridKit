# PIDGOV

PIDGOV is a hydro turbine-governor model with a PID controller, droop on
electrical power or gate position, a rate-limited gate servo, a nonlinear gate
curve, and a linear penstock.

## Notes

- The PIDGOVD speed deadband is not modeled.

## Block Diagram

![PIDGOV governor block diagram](../../../../../docs/Figures/PhasorDynamics/PIDGOV/diagram.png)

Figure 1: PIDGOV governor model. Figure courtesy of the
[PowerWorld PIDGOV model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20PIDGOV%20and%20PIDGOVD.htm).

## Model Parameters

Symbol            | Units     | JSON       | Description                            | Typical Value | Note
------------------|-----------|------------|----------------------------------------|---------------|--------------------------------------
$T^\mathrm{rate}$ | [MW]      | `Trate`    | Turbine-rating power base              | 100.0         | Required
$M_\mathrm{fb}$   | [integer] | `Feedback` | Droop feedback signal selector         | 1             | 0: electrical power; 1: gate position
$R_\mathrm{perm}$ | [p.u.]    | `Rperm`    | Permanent droop                        | 0.05          |
$T_\mathrm{reg}$  | [s]       | `Treg`     | Droop input time constant              | 0.05          |
$K_P$             | [p.u.]    | `Kp`       | Proportional gain                      | 2.0           |
$K_I$             | [p.u./s]  | `Ki`       | Integral gain                          | 0.4           |
$K_D$             | [s]       | `Kd`       | Derivative gain                        | 0.5           |
$T_A$             | [s]       | `Ta`       | High-frequency cutoff time constant    | 0.05          |
$T_B$             | [s]       | `Tb`       | Gate servo time constant               | 0.4           |
$D_\mathrm{turb}$ | [p.u.]    | `Dturb`    | Turbine damping coefficient            | 0.0           |
$G_0$             | [p.u.]    | `G0`       | Gate opening at speed no load          | 0.1           |
$G_1$             | [p.u.]    | `G1`       | First intermediate gate opening        | 0.4           |
$P_1$             | [p.u.]    | `P1`       | Power at gate opening G1               | 0.4           |
$G_2$             | [p.u.]    | `G2`       | Second intermediate gate opening       | 0.8           |
$P_2$             | [p.u.]    | `P2`       | Power at gate opening G2               | 0.9           |
$P_3$             | [p.u.]    | `P3`       | Power at full gate opening             | 1.0           |
$G^{\max}$        | [p.u.]    | `Gmax`     | Maximum gate opening                   | 1.0           |
$G^{\min}$        | [p.u.]    | `Gmin`     | Minimum gate opening                   | 0.0           |
$A_\mathrm{tw}$   | [p.u.]    | `Atw`      | Water inertia time constant multiplier | 1.0           |
$T_W$             | [s]       | `Tw`       | Water inertia time constant            | 1.0           |
$V^{\max}$        | [p.u./s]  | `Velmax`   | Maximum gate opening velocity          | 0.1           |
$V^{\min}$        | [p.u./s]  | `Velmin`   | Maximum gate closing velocity          | -0.1          | Negative

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{reg}, T_A, T_B, T_W\} \\
  T^\mathrm{rate} &> 0 \\
  M_\mathrm{fb} &\in \{0, 1\} \\
  R_\mathrm{perm} &> 0 \\
  A_\mathrm{tw} &> 0 \\
  V^{\min} &< 0 < V^{\max} \\
  G^{\min} &< G^{\max} \le 1 \\
  G_0 &< G_1 < G_2 < 1 \\
  0 &\le P_1 \le P_2 \le P_3
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{T^\mathrm{rate}} \\
  s_g &= \begin{cases} 1 & M_\mathrm{fb} = 1 \\
  0 & \text{otherwise} \end{cases} \\
  T_Z &= A_\mathrm{tw}T_W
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

Symbol           | Units  | Description                           | Note
-----------------|--------|---------------------------------------|----------------------------------
$x_T$            | [p.u.] | Penstock state                        | State 1 in Fig. 1; component base
$x_\mathrm{reg}$ | [p.u.] | Filtered droop signal                 | State 2 in Fig. 1
$x_I$            | [p.u.] | Integral controller state             | State 3 in Fig. 1
$x_1$            | [p.u.] | Filtered proportional-integral output | State 4 in Fig. 1
$x_D$            | [p.u.] | Derivative washout state              | State 5 in Fig. 1
$x_2$            | [p.u.] | Gate demand                           | State 6 in Fig. 1; component base
$g$              | [p.u.] | Gate position                         | State 7 in Fig. 1; component base

#### Algebraic

Symbol          | Units  | Description      | Note
----------------|--------|------------------|---------------------------------------
$P_\mathrm{GV}$ | [p.u.] | Gate-curve power | Component base
$P_\mathrm{m}$  | [p.u.] | Mechanical power | System base; published through `pmech`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description              | Note
-----------------|--------|--------------------------|----------------------------------------------------------------
$\omega$         | [p.u.] | Machine speed deviation  | Signal port `speed`
$P_\mathrm{e}$   | [p.u.] | Machine electrical power | Signal port `pelec`; system base; Required when `Feedback` is 0
$P^\mathrm{ref}$ | [p.u.] | Active-power reference   | Signal port `pref`; system base
$P^\mathrm{aux}$ | [p.u.] | Auxiliary power input    | Signal port `paux`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  P_\mathrm{fb} &= k_\mathrm{base}P_\mathrm{e} + s_g(g - k_\mathrm{base}P_\mathrm{e}) \\
  e &= x_\mathrm{reg} - \omega
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_T + \dfrac{2}{T_Z}(P_\mathrm{GV} - x_T) \\
  0 &= -\dot{x}_\mathrm{reg} + \dfrac{1}{T_\mathrm{reg}}\left\{R_\mathrm{perm}\left[k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - P_\mathrm{fb}\right] - x_\mathrm{reg}\right\} \\
  0 &= -\dot{x}_I + K_I e \\
  0 &= -\dot{x}_1 + \dfrac{1}{T_A}(K_P e + x_I - x_1) \\
  0 &= -\dot{x}_D + \dfrac{1}{T_A}(e - x_D) \\
  0 &= -\dot{x}_2 + \dfrac{1}{T_A}\left[x_1 + \dfrac{K_D}{T_A}(e - x_D) - x_2\right] \\
  0 &= -\dot{g} + \text{antiwindup}\left(g, \text{clamp}\left(\dfrac{1}{T_B}(x_2 - g);\, V^{\min}, V^{\max}\right);\, G^{\min}, G^{\max}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -P_\mathrm{GV} + N_\mathrm{GV}(g) \\
  0 &= -k_\mathrm{base} P_\mathrm{m} + \text{leadlag}\left(P_\mathrm{GV}, x_T; -T_Z, \tfrac{1}{2}T_Z\right) - D_\mathrm{turb}\omega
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
  g &\leftarrow \text{root of } N_\mathrm{GV}(g) = k_\mathrm{base}P_\mathrm{m} + D_\mathrm{turb}\omega \text{ in } [G^{\min}, G^{\max}] \\
  P_\mathrm{GV} &\leftarrow N_\mathrm{GV}(g) \\
  x_T &\leftarrow P_\mathrm{GV} \\
  x_2 &\leftarrow g + T_B\,\text{clamp}^{-1}(0;\, V^{\min}, V^{\max}) \\
  x_1 &\leftarrow x_2 \\
  x_I &\leftarrow x_2 \\
  x_D &\leftarrow 0 \\
  x_\mathrm{reg} &\leftarrow \omega \\
  P_\mathrm{fb} &\leftarrow k_\mathrm{base}P_\mathrm{e} + s_g(g - k_\mathrm{base}P_\mathrm{e})
\end{aligned}
```

Initialization rejects a power that no gate in $[G^{\min}, G^{\max}]$ gives.

### Output Initialization

```math
\begin{aligned}
  P^\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}\left(P_\mathrm{fb} + \dfrac{x_\mathrm{reg}}{R_\mathrm{perm}}\right) - P^\mathrm{aux}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor      | Units  | Description             | Note
-------------|--------|-------------------------|-----------------------------
`pmech`      | [p.u.] | Mechanical power output | $P_\mathrm{m}$ (system base)
`gate`       | [p.u.] | Gate position           | $g$ (component base)
`gatedemand` | [p.u.] | Gate demand             | $x_2$ (component base)

## Appendix A: Gate Curve

The gate curve $N_\mathrm{GV}$ passes through $(G_0, 0)$, $(G_1, P_1)$,
$(G_2, P_2)$, and $(1, P_3)$. It uses the smooth
[`linseg`](../../../../CommonMath.md#linear-segment).

```math
\begin{aligned}
  N_\mathrm{GV}(g) &=
    \text{linseg}(g;\, G_0, G_1, P_1)
    + \text{linseg}(g;\, G_1, G_2, P_2 - P_1)
    + \text{linseg}(g;\, G_2, 1, P_3 - P_2)
\end{aligned}
```
