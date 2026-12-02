# LoadZ

Steady state of the PhasorDynamics
[LoadZ](../../../PhasorDynamics/Load/LoadZ/README.md): a constant impedance to
ground.

## Model Parameters

Symbol | Units  | Data         | Description    | Typical Value | Note
-------|--------|--------------|----------------|---------------|--------------------------
$R$    | [p.u.] | `R`          | Resistance     |               | Default 1
$X$    | [p.u.] | `X`          | Reactance      |               | Default 0
$u$    | [-]    | `in_service` | Service status |               | State value; default true

### Parameter Validation

- $R^2 + X^2 > 0$

### Model Derived Parameters

```math
\begin{aligned}
G &= \dfrac{R}{R^2 + X^2} \\
B &= -\dfrac{X}{R^2 + X^2}
\end{aligned}
```

## Model Ports

Name  | Port | Description
------|------|------------
`bus` | Bus  | Port bus

## Model Variables

### Internal Variables

None.

### External Variables

Symbol         | Units  | Description       | Note
---------------|--------|-------------------|-----------------
$V_\mathrm{r}$ | [p.u.] | Real voltage      | Owned by the bus
$V_\mathrm{i}$ | [p.u.] | Imaginary voltage | Owned by the bus

## Model Equations

### Objective

None.

### Internal Constraints

#### Equality

None.

#### Inequality

None.

### External Constraints

Power into the bus, added to its balance:

```math
\begin{aligned}
\Delta P^\mathrm{bus} &\mathrel{+}= -u G (V_\mathrm{r}^2 + V_\mathrm{i}^2) \\
\Delta Q^\mathrm{bus} &\mathrel{+}= u B (V_\mathrm{r}^2 + V_\mathrm{i}^2)
\end{aligned}
```

## Initialization

None.
