# Target

Objective that brings a quantity of other components close to a value.

## Model Parameters

Symbol    | Units | Data    | Description       | Typical Value | Note
----------|-------|---------|-------------------|---------------|-----
$\hat{h}$ | [-]   | `value` | Value to approach |               | Units of the quantity

### Parameter Validation

- $\hat{h}$ is finite

### Model Derived Parameters

None.

## Model Ports

A quantity $h$ has one port for each group of variables that it reads. `Quantity.hpp`
defines the quantities:

Quantity           | Value                                             | Ports
-------------------|---------------------------------------------------|------
`VariableValue`    | $x$                                               | Variable
`VoltageMagnitude` | $\sqrt{V_\mathrm{r}^2 + V_\mathrm{i}^2}$          | Bus voltage
`ActivePower`      | $V_\mathrm{r} I_\mathrm{r} + V_\mathrm{i} I_\mathrm{i}$ | Bus voltage, terminal current
`ReactivePower`    | $V_\mathrm{i} I_\mathrm{r} - V_\mathrm{r} I_\mathrm{i}$ | Bus voltage, terminal current

Currents and powers are positive into the bus.

## Model Variables

### Internal Variables

None.

### External Variables

The variables at the ports.

## Model Equations

### Objective

```math
f = \frac{1}{2} \left(h - \hat{h}\right)^2
```

### Internal Constraints

None.

### External Constraints

None.

## Initialization

None.
