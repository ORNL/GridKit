# Junction

A junction is a three-terminal tee with a common pressure $p$, zero fitting
volume and no local pressure loss. It operates as a splitter (one inlet,
two outlets) or a mixer (two inlets, one outlet). Flow can reverse at any terminal.

## Block Diagram

![A tee splits flow from terminal 1 or mixes flows from terminals 1 and 2](../../../../docs/Figures/Gas/Junction/diagram.png)

Figure 1: Splitter and mixer operation at steady state.

## Model Parameters

None.

### Parameter Validation

None.

### Model Derived Parameters

$C_J(p)$ is the sum of the three [terminal storage coefficients](../README.md#pressure-nodes).

## Model Ports

Name | Port   | Description
-----|--------|------------------------------------------------
`p`  | Output | Optional output of the junction pressure [p.u.]

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description       | Note
-------|--------|-------------------|-----
$p$    | [p.u.] | Junction pressure |

#### Algebraic

None.

### External Variables

#### Differential

None.

#### Algebraic

None.

## Model Equations

The common pressure and signed mass balance follow
[Hossbach et al., Eqs. (3)–(6)](https://arxiv.org/pdf/2010.08614#page=3).
The tee has no separate withdrawal ($w=0$).

### Internal Equations

#### Differential

```math
0 = -C_J(p)\,\dot p + \sum_{i=1}^{3} \Delta m_i
```

#### Algebraic

None.

### Coupling Terms

Each [Injection](../Injection/README.md) uses one of the three terminals.
The optional `p` output reports the common pressure $p$.

## Initialization

### Initial Values

Symbol | Units  | JSON | Description               | Default Value | Note
-------|--------|------|---------------------------|---------------|--------------------
$p$    | [p.u.] | `p`  | Initial junction pressure | -             | Finite and positive

## Monitors

Monitor | Units  | Description       | Note
--------|--------|-------------------|-----
`p`     | [p.u.] | Junction pressure |
