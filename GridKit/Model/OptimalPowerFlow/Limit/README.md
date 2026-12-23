# Limit

Constraint that keeps a quantity of other components between two values.

## Model Parameters

Symbol     | Units | Data  | Description | Typical Value | Note
-----------|-------|-------|-------------|---------------|-----
$h^{\min}$ | [-]   | `min` | Lower limit |               | Units of the quantity, default unbounded
$h^{\max}$ | [-]   | `max` | Upper limit |               | Units of the quantity, default unbounded

### Parameter Validation

- $h^{\min} \le h^{\max}$

### Model Derived Parameters

None.

## Model Ports

The quantity $h$ and its ports are those of a [Target](../Target/README.md#model-ports).

## Model Variables

### Internal Variables

None.

### External Variables

The variables at the ports.

## Model Equations

### Objective

None.

### Internal Constraints

#### Equality

None.

#### Inequality

```math
h^{\min} \le h \le h^{\max}
```

Equal limits set the value of the quantity.

### External Constraints

None.

## Initialization

None.
