# TradingHub

The model represents a [physical trading hub](https://www.eia.gov/analysis/studies/lng/asia/pdf/lngasia.pdf#page=64)
as a single node where pipelines, suppliers and consumers exchange gas
at a common pressure $p$. It neglects local storage and pressure losses.
It also models a pipe end or a connection between two pipes.
For a hub held at constant pressure, use a [Reservoir](../Reservoir/README.md).

## Block Diagram

![Signed terminal flows at a trading hub with pressure p](../../../../docs/Figures/Gas/TradingHub/diagram.png)

Figure 1: Trading hub model.

## Model Parameters

None.

### Parameter Validation

None.

### Model Derived Parameters

None.

## Model Ports

Name | Port   | Description
-----|--------|-------------------------------------------
`p`  | Output | Optional output of the hub pressure [p.u.]

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description  | Note
-------|--------|--------------|-----
$p$    | [p.u.] | Hub pressure |

#### Algebraic

None.

### External Variables

#### Differential

None.

#### Algebraic

None.

## Model Equations

The hub balances the flows at $n$ terminals.
$C_H(p)$ is the sum of the $n$ [terminal storage coefficients](../README.md#pressure-nodes).

### Internal Equations

#### Differential

```math
0 = -C_H(p)\,\dot p + \sum_{i=1}^{n} \Delta m_i
```

#### Algebraic

None.

### Coupling Terms

Each [Injection](../Injection/README.md) uses one of the $n$ terminals.
The optional `p` output reports the common pressure $p$.

## Initialization

### Initial Values

Symbol | Units  | JSON | Description          | Default Value | Note
-------|--------|------|----------------------|---------------|---------
$p$    | [p.u.] | `p`  | Initial hub pressure | -             | Positive

## Monitors

Monitor | Units  | Description  | Note
--------|--------|--------------|-----
`p`     | [p.u.] | Hub pressure |
