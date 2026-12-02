# HYGOV

Steady state of the PhasorDynamics
[HYGOV](../../../PhasorDynamics/Governor/HYGOV/README.md) at zero speed
deviation and the configured dam head: the gate position and reference that the
mechanical power of its machine requires.

## Model Parameters

Symbol                  | Units  | Data          | Description                       | Typical Value | Note
------------------------|--------|---------------|-----------------------------------|---------------|-------------
$T^{\mathrm{rate}}$     | [MVA]  | `Trate`       | Governor component power base     | 100.0         | Default 100
$R_{\mathrm{perm}}$     | [p.u.] | `Rperm`       | Permanent droop                   | 0.04          | Default 0.04
$G^{\max}$              | [p.u.] | `Gmax`        | Upper gate response limit         | 1             | Default 1
$G^{\min}$              | [p.u.] | `Gmin`        | Lower gate response limit         | 0             | Default 0
$A_\mathrm{t}$          | [p.u.] | `At`          | Turbine gain                      | 1.2           | Default 1.2
$q_{\mathrm{NL}}$       | [p.u.] | `Qnl`         | No-load flow at nominal head      | 0.05          | Default 0.05
$H_{\mathrm{dam}}$      | [p.u.] | `Hdam`        | Head available at dam             | 1             | Default 1
$G_V^{(k)}$             | [p.u.] | `Gv0`-`Gv5`   | Gate point $k$ of the gain curve  | 0             | Default 0
$P_{\mathrm{GV}}^{(k)}$ | [p.u.] | `Pgv0`-`Pgv5` | Power point $k$ of the gain curve | 0             | Default 0

All-zero `Gv` and `Pgv` points select the identity curve.

### Parameter Validation

- $T^\mathrm{rate} > 0$
- $G^{\min} < G^{\max}$
- $A_\mathrm{t} > 0$
- $H_{\mathrm{dam}} > 0$
- $G_V^{(k)} < G_V^{(k+1)}$ and $P_{\mathrm{GV}}^{(k)} \le P_{\mathrm{GV}}^{(k+1)}$ for $k \in \{0, \ldots, 4\}$
- $G_V^{(0)} \le G^{\min}$ and $G^{\max} \le G_V^{(5)}$

### Model Derived Parameters

$N_{\mathrm{GV}}$ of HYGOV.

## Model Ports

Name    | Port   | Description
--------|--------|--------------------------------
`pmech` | Signal | Mechanical power of the machine

## Model Variables

### Internal Variables

Symbol            | Units  | Description                | Note
------------------|--------|----------------------------|---------------
$g$               | [p.u.] | Gate position              | Component base
$P_{\mathrm{GV}}$ | [p.u.] | Gate-to-power curve output | Component base
$P^\mathrm{ref}$  | [p.u.] | Governor reference         | Component base

### External Variables

Symbol         | Units  | Description      | Note
---------------|--------|------------------|----------------------------------
$P_\mathrm{m}$ | [p.u.] | Mechanical power | System base; owned by the machine

## Model Equations

Smooth functions: [`linseg`](../../../../CommonMath.md#linear-segment).

### Objective

None.

### Internal Constraints

#### Equality

```math
\begin{aligned}
0 &= -R_{\mathrm{perm}} g + P^\mathrm{ref} \\
0 &= -P_{\mathrm{GV}} + N_{\mathrm{GV}}(g) \\
0 &= -\dfrac{S^\mathrm{sys}}{T^\mathrm{rate}} P_\mathrm{m} + A_\mathrm{t} H_{\mathrm{dam}} \left(\sqrt{H_{\mathrm{dam}}} P_{\mathrm{GV}} - q_{\mathrm{NL}}\right)
\end{aligned}
```

#### Inequality

```math
\begin{aligned}
G^{\min} &\le g \le G^{\max}
\end{aligned}
```

### External Constraints

None.

## Initialization

```math
\begin{aligned}
g &\leftarrow 0 \\
P_{\mathrm{GV}} &\leftarrow 0 \\
P^\mathrm{ref} &\leftarrow 0
\end{aligned}
```
