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

The hub storage coefficient $C_H(p)$ follows the
[junction formula](../Junction/README.md#model-derived-parameters)
over all connected pipe ends and compressor suction terminals.
The hub requires $C_H(0)>0$.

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

The mass balance follows
[Gyrya and Zlotnik, Eq. (30) and §4.3](https://arxiv.org/pdf/1803.00418#page=10).
The $N$ connected terminals include any [Injections](../Injection/README.md).
An additional applied flow $w$ in per unit is positive for withdrawal
and zero by default.

### Internal Equations

#### Differential

```math
0 = -C_H(p)\,\dot p - w + \sum_{i=1}^{N} \Delta m_i
```

#### Algebraic

None.

### Coupling Terms

None.

## Initialization

### Initial Values

Symbol | Units  | JSON | Description          | Default Value | Note
-------|--------|------|----------------------|---------------|--------------------
$p$    | [p.u.] | `p`  | Initial hub pressure | -             | Finite and positive

## Monitors

Monitor | Units  | Description  | Note
--------|--------|--------------|-----
`p`     | [p.u.] | Hub pressure |
