# TGOV1

Steady state of the PhasorDynamics
[TGOV1](../../../PhasorDynamics/Governor/Tgov1/README.md) at zero speed
deviation: the valve position and reference that the mechanical power of its
machine requires.

## Model Parameters

Symbol                | Units  | Data    | Description                   | Typical Value | Note
----------------------|--------|---------|-------------------------------|---------------|-------------
$T_{\mathrm{rate}}$   | [MVA]  | `Trate` | Governor component power base | 100.0         | Default 100
$R$                   | [p.u.] | `R`     | Permanent droop               | 0.05          | Default 0.05
$P_\mathrm{v}^{\max}$ | [p.u.] | `Pvmax` | Maximum valve position        | 1             | Default 1
$P_\mathrm{v}^{\min}$ | [p.u.] | `Pvmin` | Minimum valve position        | 0             | Default 0

### Parameter Validation

- $T_\mathrm{rate} > 0$
- $R \ne 0$
- $P_\mathrm{v}^{\min} \le P_\mathrm{v}^{\max}$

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
$P_\mathrm{v}$   | [p.u.] | Valve position     | Component base
$P_\mathrm{ref}$ | [p.u.] | Governor reference | Component base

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
0 &= -P_\mathrm{v} + \dfrac{1}{R} P_\mathrm{ref} \\
0 &= -\dfrac{S^\mathrm{sys}}{T_\mathrm{rate}} P_\mathrm{m} + P_\mathrm{v}
\end{aligned}
```

#### Inequality

```math
\begin{aligned}
P_\mathrm{v}^{\min} &\le P_\mathrm{v} \le P_\mathrm{v}^{\max}
\end{aligned}
```

### External Constraints

None.

## Initialization

```math
\begin{aligned}
P_\mathrm{v} &\leftarrow 0 \\
P_\mathrm{ref} &\leftarrow 0
\end{aligned}
```
