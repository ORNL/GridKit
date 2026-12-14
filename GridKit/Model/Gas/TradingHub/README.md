# TradingHub

The model represents a [physical trading hub](https://www.eia.gov/analysis/studies/lng/asia/pdf/lngasia.pdf#page=64)
as a single node where pipelines, suppliers and consumers exchange gas
at a common pressure $p$. It neglects local storage and pressure losses.
For a hub held at constant pressure, use a [Reservoir](../Reservoir/README.md).

## Block Diagram

![Signed terminal flows and a withdrawal at a trading hub with pressure p](../../../../docs/Figures/Gas/TradingHub/diagram.png)

Figure 1: Trading hub model.

## Model Parameters

None.

### Parameter Validation

None.

### Model Derived Parameters

$C_H(p)$ is the sum of the $N$ [terminal storage coefficients](../README.md#pressure-nodes).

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

The hub balances the flows at $N$ terminals and the applied withdrawal $w$.

### Internal Equations

#### Differential

```math
0 = -C_H(p)\,\dot p - w + \sum_{i=1}^{N} \Delta m_i
```

#### Algebraic

None.

### Coupling Terms

Each [Injection](../Injection/README.md) uses one of the $N$ terminals.
The optional `p` output reports the common pressure $p$.

## Initialization

### Initial Values

Symbol | Units  | JSON | Description          | Default Value | Note
-------|--------|------|----------------------|---------------|--------------------
$p$    | [p.u.] | `p`  | Initial hub pressure | -             | Finite and positive

## Monitors

Monitor | Units  | Description  | Note
--------|--------|--------------|-----
`p`     | [p.u.] | Hub pressure |
