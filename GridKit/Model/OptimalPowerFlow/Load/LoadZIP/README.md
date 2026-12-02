# LoadZIP

Steady state of the PhasorDynamics
[LoadZIP](../../../PhasorDynamics/Load/LoadZIP/README.md): a constant power,
the power of its state current at the state voltage of its bus.

## Model Parameters

Symbol         | Units  | Data         | Description                         | Typical Value | Note
---------------|--------|--------------|-------------------------------------|---------------|--------------------------
$I_\mathrm{r}$ | [p.u.] | `ir`         | Real current into the bus           |               | State value; default 0
$I_\mathrm{i}$ | [p.u.] | `ii`         | Imaginary current into the bus      |               | State value; default 0
$u$            | [-]    | `in_service` | Service status                      |               | State value; default true

The system gives the load the state voltage $V_\mathrm{r}^\mathrm{state}$,
$V_\mathrm{i}^\mathrm{state}$ of its bus, which is 1 and 0 until then.

### Parameter Validation

None.

### Model Derived Parameters

```math
\begin{aligned}
P &= -(V_\mathrm{r}^\mathrm{state} I_\mathrm{r} + V_\mathrm{i}^\mathrm{state} I_\mathrm{i}) \\
Q &= -(V_\mathrm{i}^\mathrm{state} I_\mathrm{r} - V_\mathrm{r}^\mathrm{state} I_\mathrm{i})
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
\Delta P^\mathrm{bus} &\mathrel{+}= -u P \\
\Delta Q^\mathrm{bus} &\mathrel{+}= -u Q
\end{aligned}
```

## Initialization

None.
