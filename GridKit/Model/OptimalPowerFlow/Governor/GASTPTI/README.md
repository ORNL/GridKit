# GASTPTI

Steady state of the PhasorDynamics
[GASTPTI](../../../PhasorDynamics/Governor/GASTPTI/README.md) at zero speed
deviation with the load demand selected: the fuel flow and reference that the
mechanical power of its machine requires.

## Model Parameters

Symbol              | Units  | Data    | Description                    | Typical Value | Note
--------------------|--------|---------|--------------------------------|---------------|------------
$T^{\mathrm{rate}}$ | [MVA]  | `Trate` | Governor component power base  | 100.0         | Default 100
$A_T$               | [p.u.] | `At`    | Ambient-temperature load limit | 1             | Default 1
$V^{\max}$          | [p.u.] | `Vmax`  | Upper valve response limit     | 1             | Default 1
$V^{\min}$          | [p.u.] | `Vmin`  | Lower valve response limit     | 0             | Default 0

### Parameter Validation

- $T^\mathrm{rate} > 0$
- $A_T \ge 0$
- $V^{\min} \le V^{\max}$
- $V^{\min} \le A_T$

### Model Derived Parameters

None.

## Model Ports

Name    | Port   | Description
--------|--------|--------------------------------
`pmech` | Signal | Mechanical power of the machine

## Model Variables

### Internal Variables

Symbol           | Units  | Description        | Note
-----------------|--------|--------------------|---------------
$x_F$            | [p.u.] | Fuel flow          | Component base
$P^\mathrm{ref}$ | [p.u.] | Governor reference | Component base

### External Variables

Symbol         | Units  | Description      | Note
---------------|--------|------------------|----------------------------------
$P_\mathrm{m}$ | [p.u.] | Mechanical power | System base; owned by the machine

## Model Equations

### Objective

None.

### Internal Constraints

#### Equality

```math
\begin{aligned}
0 &= -x_F + P^\mathrm{ref} \\
0 &= -\dfrac{S^\mathrm{sys}}{T^\mathrm{rate}} P_\mathrm{m} + x_F
\end{aligned}
```

#### Inequality

The temperature limit passes the load demand while the fuel flow is below
$A_T$:

```math
\begin{aligned}
V^{\min} &\le x_F \le \min(V^{\max}, A_T)
\end{aligned}
```

### External Constraints

None.

## Initialization

```math
\begin{aligned}
x_F &\leftarrow 0 \\
P^\mathrm{ref} &\leftarrow 0
\end{aligned}
```
