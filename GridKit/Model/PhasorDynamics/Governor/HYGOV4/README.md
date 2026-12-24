# HYGOV4

HYGOV4 is a hydro turbine-governor model with a speed deadband, a filtered
error, a rate-limited gate servo, permanent and temporary droop, and a
nonlinear single-penstock turbine.

## Notes

- `db1` is in Hz and applies to speed on the system frequency base
  $f^\mathrm{sys}$.
- The deadband hysteresis `Eps` and the gate backlash `db2` are not modeled and
  must be zero.
- The Kaplan blade servo is not modeled, as in PowerWorld Simulator.
  `Bgv0`-`Bgv5` and `Bmax` must be zero, and `Tblade` has no effect.
- All-zero `Gv` and `Pgv` points select the identity gate curve.

## Block Diagram

![HYGOV4 governor block diagram](../../../../../docs/Figures/PhasorDynamics/HYGOV4/diagram.png)

Figure 1: HYGOV4 governor model. Figure courtesy of the
[PowerWorld HYGOV4 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20HYGOV4.htm).

## Model Parameters

Symbol                 | Units    | JSON     | Description                         | Typical Value | Note
-----------------------|----------|----------|-------------------------------------|---------------|------------------------------
$T^\mathrm{rate}$      | [MW]     | `Trate`  | Turbine-rating power base           | 100.0         | Required
$T_G$                  | [s]      | `Tg`     | Gate servo time constant            | 0.2           |
$T_P$                  | [s]      | `Tp`     | Error filter time constant          | 0.04          |
$U_O$                  | [p.u./s] | `Uo`     | Maximum gate opening velocity       | 0.1           |
$U_C$                  | [p.u./s] | `Uc`     | Maximum gate closing velocity       | -0.1          | Negative
$P^{\max}$             | [p.u.]   | `Pmax`   | Maximum gate opening                | 1.0           |
$P^{\min}$             | [p.u.]   | `Pmin`   | Minimum gate opening                | 0.0           |
$R_\mathrm{perm}$      | [p.u.]   | `Rperm`  | Permanent droop                     | 0.05          |
$R_\mathrm{temp}$      | [p.u.]   | `Rtemp`  | Temporary droop                     | 0.3           |
$T_R$                  | [s]      | `Tr`     | Washout time constant               | 5.0           |
$T_W$                  | [s]      | `Tw`     | Water inertia time constant         | 1.0           |
$A_\mathrm{t}$         | [p.u.]   | `At`     | Turbine gain                        | 1.2           |
$D_\mathrm{turb}$      | [p.u.]   | `Dturb`  | Turbine damping coefficient         | 0.5           |
$H_\mathrm{dam}$       | [p.u.]   | `Hdam`   | Head available at the dam           | 1.0           |
$q_\mathrm{NL}$        | [p.u.]   | `Qnl`    | No-load flow at nominal head        | 0.08          |
$D_1$                  | [Hz]     | `db1`    | Speed deadband half-width           | 0.0           |
$\varepsilon$          | [Hz]     | `Eps`    | Speed deadband hysteresis           | 0.0           | Nonzero values are rejected
$D_2$                  | [MW]     | `db2`    | Gate backlash width                 | 0.0           | Nonzero values are rejected
$G_V^{(0)}$            | [p.u.]   | `Gv0`    | Gate point 0 of the gate curve      | 0.0           |
$P_\mathrm{GV}^{(0)}$  | [p.u.]   | `Pgv0`   | Power point 0 of the gate curve     | 0.0           |
$G_V^{(1)}$            | [p.u.]   | `Gv1`    | Gate point 1 of the gate curve      | 0.0           |
$P_\mathrm{GV}^{(1)}$  | [p.u.]   | `Pgv1`   | Power point 1 of the gate curve     | 0.0           |
$G_V^{(2)}$            | [p.u.]   | `Gv2`    | Gate point 2 of the gate curve      | 0.0           |
$P_\mathrm{GV}^{(2)}$  | [p.u.]   | `Pgv2`   | Power point 2 of the gate curve     | 0.0           |
$G_V^{(3)}$            | [p.u.]   | `Gv3`    | Gate point 3 of the gate curve      | 0.0           |
$P_\mathrm{GV}^{(3)}$  | [p.u.]   | `Pgv3`   | Power point 3 of the gate curve     | 0.0           |
$G_V^{(4)}$            | [p.u.]   | `Gv4`    | Gate point 4 of the gate curve      | 0.0           |
$P_\mathrm{GV}^{(4)}$  | [p.u.]   | `Pgv4`   | Power point 4 of the gate curve     | 0.0           |
$G_V^{(5)}$            | [p.u.]   | `Gv5`    | Gate point 5 of the gate curve      | 0.0           |
$P_\mathrm{GV}^{(5)}$  | [p.u.]   | `Pgv5`   | Power point 5 of the gate curve     | 0.0           |
$H_\mathrm{dam}^{(1)}$ | [p.u.]   | `Hdam1`  | Second value of the head at the dam | 0.0           | Replaces `Hdam` when positive
$B_V^{(0)}$            | [p.u.]   | `Bgv0`   | Kaplan blade servo point 0          | 0.0           | Nonzero values are rejected
$B_V^{(1)}$            | [p.u.]   | `Bgv1`   | Kaplan blade servo point 1          | 0.0           | Nonzero values are rejected
$B_V^{(2)}$            | [p.u.]   | `Bgv2`   | Kaplan blade servo point 2          | 0.0           | Nonzero values are rejected
$B_V^{(3)}$            | [p.u.]   | `Bgv3`   | Kaplan blade servo point 3          | 0.0           | Nonzero values are rejected
$B_V^{(4)}$            | [p.u.]   | `Bgv4`   | Kaplan blade servo point 4          | 0.0           | Nonzero values are rejected
$B_V^{(5)}$            | [p.u.]   | `Bgv5`   | Kaplan blade servo point 5          | 0.0           | Nonzero values are rejected
$B^{\max}$             | [p.u.]   | `Bmax`   | Maximum blade adjustment factor     | 0.0           | Nonzero values are rejected
$T_\mathrm{blade}$     | [s]      | `Tblade` | Blade servo time constant           | 0.0           | No effect

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_G, T_P, T_R, T_W\} \\
  T^\mathrm{rate} &> 0 \\
  D_1 &\ge 0 \\
  P^{\min} &< P^{\max} \\
  U_C &< 0 < U_O \\
  A_\mathrm{t}, H_0 &> 0 \\
  \varepsilon &= 0 \\
  D_2 &= 0 \\
  B_V^{(k)}, B^{\max} &= 0 \\
  G_V^{(k)} &< G_V^{(k+1)} \\
  P_\mathrm{GV}^{(k)} &\le P_\mathrm{GV}^{(k+1)} \\
  G_V^{(0)} &\le P^{\min}, \quad P^{\max} \le G_V^{(5)} \text{ when } s_\mathrm{GV} = 1
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{T^\mathrm{rate}} \\
  H_0 &= \begin{cases} H_\mathrm{dam}^{(1)} & H_\mathrm{dam}^{(1)} > 0 \\
  H_\mathrm{dam} & \text{otherwise} \end{cases} \\
  s_\mathrm{GV} &= \begin{cases} 0 & \text{every curve point is zero} \\
  1 & \text{otherwise} \end{cases} \\
  G_V^{(k)}, P_\mathrm{GV}^{(k)} &\leftarrow \dfrac{1}{5}k \quad \text{when } s_\mathrm{GV} = 0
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

Symbol | Units  | Description            | Note
-------|--------|------------------------|----------------------------------
$x_P$  | [p.u.] | Filtered control error | State 1 in Fig. 1
$g$    | [p.u.] | Gate position          | State 2 in Fig. 1; component base
$x_R$  | [p.u.] | Temporary droop state  | State 3 in Fig. 1; component base
$q$    | [p.u.] | Turbine flow           | State 4 in Fig. 1; component base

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

Symbol           | Units  | Description             | Note
-----------------|--------|-------------------------|--------------------------------
$\omega$         | [p.u.] | Machine speed deviation | Signal port `speed`
$P^\mathrm{ref}$ | [p.u.] | Active-power reference  | Signal port `pref`; system base
$P^\mathrm{aux}$ | [p.u.] | Auxiliary power input   | Signal port `paux`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`deadband1`](../../../../CommonMath.md#type-i-deadband).

```math
\begin{aligned}
  \omega_\mathrm{db} &= \dfrac{1}{f^\mathrm{sys}}\text{deadband1}(f^\mathrm{sys}\omega;\, -D_1, D_1) \\
  e &= k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - \omega_\mathrm{db} - R_\mathrm{perm}g - R_\mathrm{temp}(g - x_R)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_P + \dfrac{1}{T_P}(e - x_P) \\
  0 &= -\dot{g} + \text{antiwindup}\left(g, \text{clamp}\left(\dfrac{1}{T_G}x_P;\, U_C, U_O\right);\, P^{\min}, P^{\max}\right) \\
  0 &= -\dot{x}_R + \dfrac{1}{T_R}(g - x_R) \\
  0 &= -\dot{q} + \dfrac{1}{T_W}(H_0 - H)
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
  x_R &\leftarrow g \\
  x_P &\leftarrow T_G\,\text{clamp}^{-1}(0;\, U_C, U_O) \\
  \omega_\mathrm{db} &\leftarrow \dfrac{1}{f^\mathrm{sys}}\text{deadband1}(f^\mathrm{sys}\omega;\, -D_1, D_1)
\end{aligned}
```

Initialization rejects a power that no gate in $[P^{\min}, P^{\max}]$ gives.

### Output Initialization

```math
\begin{aligned}
  P^\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}(\omega_\mathrm{db} + R_\mathrm{perm}g + x_P) - P^\mathrm{aux}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor | Units  | Description             | Note
--------|--------|-------------------------|-----------------------------
`pmech` | [p.u.] | Mechanical power output | $P_\mathrm{m}$ (system base)
`gate`  | [p.u.] | Gate position           | $g$ (component base)
`flow`  | [p.u.] | Turbine flow            | $q$ (component base)
`head`  | [p.u.] | Turbine head            | $H$ (component base)

## Appendix A: Gate Curve

The gate curve $N_\mathrm{GV}$ passes through the points
$(G_V^{(k)}, P_\mathrm{GV}^{(k)})$. It uses the smooth
[`linseg`](../../../../CommonMath.md#linear-segment) and
[`ramp`](../../../../CommonMath.md#ramp). The identity curve continues past its
last point.

```math
\begin{aligned}
  N_\mathrm{GV}(g) &=
    P_\mathrm{GV}^{(0)}
    + \sum_{k=0}^{4} \text{linseg}\left(g;\, G_V^{(k)}, G_V^{(k+1)}, P_\mathrm{GV}^{(k+1)} - P_\mathrm{GV}^{(k)}\right)
    + (1 - s_\mathrm{GV})\,\text{ramp}\left(g - G_V^{(5)}\right)
\end{aligned}
```
