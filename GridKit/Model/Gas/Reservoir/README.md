# Reservoir

An ideal reservoir is a [Junction](../Junction/README.md) that holds constant pressure while supplying or absorbing gas.

## Block Diagram

![Device mass flows entering a reservoir at constant pressure p](../../../../docs/Figures/Gas/Reservoir/diagram.png)

Figure 1: Reservoir model.

## Model Parameters

None.

### Parameter Validation

None.

### Model Derived Parameters

None.

## Model Ports

Name | Port   | Description
-----|--------|-------------------------------------------------
`p`  | Output | Optional output of the reservoir pressure [p.u.]

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description        | Note
-------|--------|--------------------|-----
$p$    | [p.u.] | Reservoir pressure |

#### Algebraic

None.

### External Variables

#### Differential

None.

#### Algebraic

None.

## Model Equations

Let $\mathcal{D}$ denote the set of components connected to the reservoir and
let $q_d$ be the mass flow component $d$ adds.

### Internal Equations

#### Differential

```math
0 = -\dot p
```

#### Algebraic

None.

### External Equations

None.

## Initialization

### Initial Values

Symbol | Units  | JSON | Description                | Default Value | Note
-------|--------|------|----------------------------|---------------|--------------------
$p$    | [p.u.] | `p`  | Initial reservoir pressure | -             | Finite and positive

## Monitors

Monitor | Units  | Description        | Note
--------|--------|--------------------|-------------------------------
`p`     | [p.u.] | Reservoir pressure |
`q`     | [p.u.] | Supplied mass flow | $-\sum_{d \in \mathcal{D}} q_d$
