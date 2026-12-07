# Injection

A gas turbine governor can request fuel through `phi_inj` and read the delivered flow from `phi`. Positive flow supplies gas and negative flow withdraws gas. The delivered flow falls below the request when the junction pressure falls below the regulated delivery pressure.

## Block Diagram

![Mass-flow signal, limited by the junction pressure, driving an injection into the junction](../../../../docs/Figures/Gas/Injection/diagram.png)

Figure 1: Injection model.

## Model Parameters

Symbol           | Units  | JSON   | Description                 | Default Value | Note
-----------------|--------|--------|-----------------------------|---------------|---------------------
$p^\mathrm{reg}$ | [p.u.] | `Preg` | Regulated delivery pressure | 0.0           | Zero applies no limit

### Parameter Validation

```math
p^\mathrm{reg} \in [0, \infty)
```

### Model Derived Parameters

None.

## Model Ports

Name       | Port     | Description
-----------|----------|-------------------------------------------------
`junction` | Junction | Required junction terminal
`phi_inj`  | Input    | Required input of the requested mass flow [p.u.]
`phi`      | Output   | Optional output of the delivered mass flow [p.u.]

## Model Variables

### Internal Variables

#### Differential

None.

#### Algebraic

Symbol | Units  | Description         | Note
-------|--------|---------------------|---------------------------
$\phi$ | [p.u.] | Delivered mass flow | Positive means into the junction

### External Variables

#### Differential

Symbol | Units  | Description       | Note
-------|--------|-------------------|-----
$p$    | [p.u.] | Junction pressure |

#### Algebraic

Symbol              | Units  | Description         | Note
--------------------|--------|---------------------|---------------------------
$\phi^\mathrm{inj}$ | [p.u.] | Requested mass flow | Positive means into the junction

## Model Equations

Smooth functions: [`min`](../../../CommonMath.md#minimum).

Define the delivered fraction $h$:

```math
h =
\begin{cases}
  \text{min}(1, p/p^\mathrm{reg}) & p^\mathrm{reg} > 0 \\
  1 & p^\mathrm{reg} = 0
\end{cases}
```

### Internal Equations

#### Differential

None.

#### Algebraic

```math
0 = -\phi + h \phi^\mathrm{inj}
```

### External Equations

```math
\Delta \phi += \phi
```

## Initialization

### Initial Values

None.

## Monitors

Monitor | Units  | Description         | Note
--------|--------|---------------------|---------------------------
`phi`   | [p.u.] | Delivered mass flow | Positive means into the junction
