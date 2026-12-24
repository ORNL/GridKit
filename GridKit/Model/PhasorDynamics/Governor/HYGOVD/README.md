# HYGOVD

HYGOVD is the HYGOV hydro turbine-governor model with a speed deadband. It has
permanent and temporary droop, a rate-limited desired gate, a gate servo, and a
nonlinear single-penstock turbine.

## Notes

- With all deadbands at zero the model equals HYGOV. The HYGOV parameters that
  PowerWorld does not list for HYGOVD remain available and are inactive by
  default.
- The smooth deadbands are evaluated on the system frequency base
  $f^\mathrm{sys}$. `db1` is in p.u. speed; PowerWorld lists it in Hz. The
  damping `Dturb` acts on the speed ahead of the deadband, as in Fig. 1.
- The gate backlash `db2` is not modeled and must be zero. The deadband
  hysteresis, the turbine trip flag, and the Kaplan blade servo are not
  modeled.
- All-zero `Gv` and `Pgv` points select the identity gate curve.

## Block Diagram

![HYGOVD governor block diagram](../../../../../docs/Figures/PhasorDynamics/HYGOVD/diagram.png)

Figure 1: HYGOVD governor model. Figure courtesy of the
[PowerWorld HYGOVD model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20HYGOV%20and%20HYGOVD.htm).

## Model Parameters

Symbol                | Units    | JSON    | Description                              | Typical Value | Note
----------------------|----------|---------|------------------------------------------|---------------|----------------------------
$T^\mathrm{rate}$     | [MW]     | `Trate` | Turbine-rating power base                | 100.0         | Required
$R_\mathrm{perm}$     | [p.u.]   | `Rperm` | Permanent droop                          | 0.04          | `R` in Fig. 1
$R_\mathrm{temp}$     | [p.u.]   | `Rtemp` | Temporary droop                          | 0.3           | `r` in Fig. 1
$T_\mathrm{r}$        | [s]      | `Tr`    | Temporary-droop reset time constant      | 5.0           |
$T_\mathrm{f}$        | [s]      | `Tf`    | Governor error filter time constant      | 0.05          |
$T_\mathrm{g}$        | [s]      | `Tg`    | Gate servo time constant                 | 0.5           |
$V_\mathrm{elm}$      | [p.u./s] | `Velm`  | Maximum desired-gate velocity            | 0.2           |
$G^{\max}$            | [p.u.]   | `Gmax`  | Maximum gate position                    | 1.0           |
$G^{\min}$            | [p.u.]   | `Gmin`  | Minimum gate position                    | 0.0           |
$T_\mathrm{w}$        | [s]      | `Tw`    | Water inertia time constant              | 1.0           |
$A_\mathrm{t}$        | [p.u.]   | `At`    | Turbine gain                             | 1.2           |
$D_\mathrm{turb}$     | [p.u.]   | `Dturb` | Turbine damping coefficient              | 0.5           |
$q_\mathrm{NL}$       | [p.u.]   | `Qnl`   | No-load flow at nominal head             | 0.05          |
$T_\mathrm{n}$        | [s]      | `Tn`    | Speed lead-lag numerator time constant   | 0.0           |
$T_\mathrm{np}$       | [s]      | `Tnp`   | Speed lead-lag denominator time constant | 0.0           |
$D_\omega$            | [p.u.]   | `db1`   | Type 1 speed deadband threshold          | 0.0           |
$D_2$                 | [p.u.]   | `db2`   | Gate backlash width                      | 0.0           | Nonzero values are rejected
$H_\mathrm{dam}$      | [p.u.]   | `Hdam`  | Head available at the dam                | 1.0           |
$G_V^{(0)}$           | [p.u.]   | `Gv0`   | Gate point 0 of the gate curve           | 0.0           |
$G_V^{(1)}$           | [p.u.]   | `Gv1`   | Gate point 1 of the gate curve           | 0.0           |
$G_V^{(2)}$           | [p.u.]   | `Gv2`   | Gate point 2 of the gate curve           | 0.0           |
$G_V^{(3)}$           | [p.u.]   | `Gv3`   | Gate point 3 of the gate curve           | 0.0           |
$G_V^{(4)}$           | [p.u.]   | `Gv4`   | Gate point 4 of the gate curve           | 0.0           |
$G_V^{(5)}$           | [p.u.]   | `Gv5`   | Gate point 5 of the gate curve           | 0.0           |
$P_\mathrm{GV}^{(0)}$ | [p.u.]   | `Pgv0`  | Power point 0 of the gate curve          | 0.0           |
$P_\mathrm{GV}^{(1)}$ | [p.u.]   | `Pgv1`  | Power point 1 of the gate curve          | 0.0           |
$P_\mathrm{GV}^{(2)}$ | [p.u.]   | `Pgv2`  | Power point 2 of the gate curve          | 0.0           |
$P_\mathrm{GV}^{(3)}$ | [p.u.]   | `Pgv3`  | Power point 3 of the gate curve          | 0.0           |
$P_\mathrm{GV}^{(4)}$ | [p.u.]   | `Pgv4`  | Power point 4 of the gate curve          | 0.0           |
$P_\mathrm{GV}^{(5)}$ | [p.u.]   | `Pgv5`  | Power point 5 of the gate curve          | 0.0           |
$D_H$                 | [p.u.]   | `dbH`   | Upper speed deadband                     | 0.0           |
$D_L$                 | [p.u.]   | `dbL`   | Lower speed deadband                     | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{r}, T_\mathrm{f}, T_\mathrm{g}, T_\mathrm{w}, T_\mathrm{np}\} \\
  T^\mathrm{rate} &> 0 \\
  V_\mathrm{elm}, D_\mathrm{turb}, T_\mathrm{n}, D_\omega &\ge 0 \\
  R_\mathrm{temp} &> 0 \\
  G^{\min} &< G^{\max} \\
  A_\mathrm{t}, H_\mathrm{dam} &> 0 \\
  D_2 &= 0 \\
  G_V^{(k)} &< G_V^{(k+1)} \quad k \in \{0, \ldots, 4\} \\
  P_\mathrm{GV}^{(k)} &\le P_\mathrm{GV}^{(k+1)} \quad k \in \{0, \ldots, 4\}, \quad P_\mathrm{GV}^{(0)} < P_\mathrm{GV}^{(5)} \\
  G_V^{(0)} &\le G^{\min}, \quad G^{\max} \le G_V^{(5)} \\
  D_L &\le 0 \le D_H \\
  R_\mathrm{perm} &> 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{T^\mathrm{rate}} \\
  G_V^{(k)}, P_\mathrm{GV}^{(k)} &\leftarrow \dfrac{1}{5}k \quad \text{when every curve point is zero} \\
  N_\mathrm{GV}(x) &= P_\mathrm{GV}^{(0)} + \displaystyle\sum_{k=0}^{4} \text{linseg}\left(x;\, G_V^{(k)}, G_V^{(k+1)}, P_\mathrm{GV}^{(k+1)} - P_\mathrm{GV}^{(k)}\right)
\end{aligned}
```

## Model Ports

Name    | Port   | Init  | Description
--------|--------|-------|----------------------------------
`speed` | Input  | Known | Machine speed deviation
`pref`  | Input  | Known | Active-power reference
`paux`  | Input  | Known | Auxiliary power input
`pmech` | Output | Known | Mechanical power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol         | Units  | Description                  | Note
---------------|--------|------------------------------|----------------------------------
$x_\mathrm{n}$ | [p.u.] | Speed lead-lag state         | Not circled in Fig. 1
$x_\mathrm{f}$ | [p.u.] | Governor error filter output | State 1 in Fig. 1; component base
$c$            | [p.u.] | Desired gate position        | State 2 in Fig. 1; component base
$g$            | [p.u.] | Gate position                | State 3 in Fig. 1; component base
$q$            | [p.u.] | Turbine flow                 | State 4 in Fig. 1; component base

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

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`deadband1`](../../../../CommonMath.md#type-i-deadband), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  \omega_\mathrm{H} &= \dfrac{1}{f^\mathrm{sys}}\text{deadband2}(f^\mathrm{sys}\omega;\, f^\mathrm{sys}D_L, f^\mathrm{sys}D_H) \\
  \omega_\mathrm{db} &= \dfrac{1}{f^\mathrm{sys}}\text{deadband1}(f^\mathrm{sys}\omega_\mathrm{H};\, -f^\mathrm{sys}D_\omega, f^\mathrm{sys}D_\omega) \\
  e_\mathrm{f} &= k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - \text{leadlag}(\omega_\mathrm{db}, x_\mathrm{n}; T_\mathrm{n}, T_\mathrm{np}) - R_\mathrm{perm}c \\
  f_\mathrm{c} &= \dfrac{1}{R_\mathrm{temp}}\left[\dfrac{1}{T_\mathrm{r}}x_\mathrm{f} + \dfrac{1}{T_\mathrm{f}}(e_\mathrm{f} - x_\mathrm{f})\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_\mathrm{n} + \dfrac{1}{T_\mathrm{np}}(\omega_\mathrm{db} - x_\mathrm{n}) \\
  0 &= -\dot{x}_\mathrm{f} + \dfrac{1}{T_\mathrm{f}}(e_\mathrm{f} - x_\mathrm{f}) \\
  0 &= -\dot{c} + \text{antiwindup}\left(c, \text{clamp}(f_\mathrm{c};\, -V_\mathrm{elm}, V_\mathrm{elm});\, G^{\min}, G^{\max}\right) \\
  0 &= -\dot{g} + \dfrac{1}{T_\mathrm{g}}(c - g) \\
  0 &= -\dot{q} + \dfrac{1}{T_\mathrm{w}}(H_\mathrm{dam} - H)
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

### Initial Values

Symbol           | Units  | JSON    | Description             | Default
-----------------|--------|---------|-------------------------|--------
$P_\mathrm{m}$   | [p.u.] | `pmech` | Mechanical power output |
$\omega$         | [p.u.] | `speed` | Machine speed deviation | 0.0
$P^\mathrm{aux}$ | [p.u.] | `paux`  | Auxiliary power input   | 0.0
$P^\mathrm{ref}$ | [p.u.] | `pref`  | Active-power reference  | 0.0

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  \omega_\mathrm{H} &\leftarrow \dfrac{1}{f^\mathrm{sys}}\text{deadband2}(f^\mathrm{sys}\omega;\, f^\mathrm{sys}D_L, f^\mathrm{sys}D_H) \\
  \omega_\mathrm{db} &\leftarrow \dfrac{1}{f^\mathrm{sys}}\text{deadband1}(f^\mathrm{sys}\omega_\mathrm{H};\, -f^\mathrm{sys}D_\omega, f^\mathrm{sys}D_\omega) \\
  c &\leftarrow \min\left(\max\left(\dfrac{k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - \omega_\mathrm{db}}{R_\mathrm{perm}}, G^{\min}\right), G^{\max}\right) \\
  g &\leftarrow c \\
  P_\mathrm{GV} &\leftarrow N_\mathrm{GV}(g) \\
  x_\mathrm{n} &\leftarrow \omega_\mathrm{db} \\
  e_\mathrm{f} &\leftarrow k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - x_\mathrm{n} - R_\mathrm{perm}c \\
  x_\mathrm{f} &\leftarrow e_\mathrm{f} \\
  H &\leftarrow H_\mathrm{dam} \\
  q &\leftarrow \sqrt{H}\,P_\mathrm{GV}
\end{aligned}
```

A gate outside its limits starts at the nearest limit.

## Monitors

Monitor       | Units  | Description                  | Note
--------------|--------|------------------------------|--------------------------------
`pmech`       | [p.u.] | Mechanical power output      | $P_\mathrm{m}$ (system base)
`filter`      | [p.u.] | Governor error filter output | $x_\mathrm{f}$ (component base)
`desiredgate` | [p.u.] | Desired gate position        | $c$ (component base)
`gate`        | [p.u.] | Gate position                | $g$ (component base)
`flow`        | [p.u.] | Turbine flow                 | $q$ (component base)
`head`        | [p.u.] | Turbine head                 | $H$ (component base)
