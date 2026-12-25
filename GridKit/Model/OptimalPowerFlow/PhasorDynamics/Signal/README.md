# Signal

Signal of a PhasorDynamics case.

## Model Parameters

None.

### Parameter Validation

None.

### Model Derived Parameters

None.

## Model Ports

None.

## Model Variables

### Internal Variables

Symbol | Units  | Description         | Note
-------|--------|---------------------|-----
$s$    | [p.u.] | Value of the signal |

### External Variables

None.

## Model Equations

### Objective

None.

### Internal Constraints

#### Equality

```math
\begin{aligned}
0 &= -s + \Delta s
\end{aligned}
```

The connected models add $\Delta s$, which is zero when none of them does.

#### Inequality

None.

### External Constraints

None.

## Initialization

None.
