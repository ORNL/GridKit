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

Each [Pipe](../Pipe/README.md) end stores $m^\mathrm{sys} T_p\rho(p)/2$ kg,
giving a storage coefficient $T_p\rho'(p)/2$ in seconds.

Let $E_J$ be the pipe ends at junction $J$ and $K_J$ the
[compressors](../Compressor/README.md) drawing from it. The total storage
coefficient is

```math
C_J(p) = \sum_{e \in E_J} \frac{T_{p,e}}{2}\,\rho'_e(p)
       + \sum_{c \in K_J} \alpha_c\, C_c(\alpha_c p).
```

Here $C_c$ is the storage coefficient at compressor $c$'s discharge.
Its fixed pressure ratio gives $\dot p_c=\alpha_c\dot p$. The junction
requires $C_J(0)>0$.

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
The pressure dynamics account for gas stored in the adjacent pipe ends
as in [Gyrya and Zlotnik, §4.3](https://arxiv.org/pdf/1803.00418#page=13).
An [Injection](../Injection/README.md) uses one of the three terminals.

### Internal Equations

#### Differential

```math
0 = -C_J(p)\,\dot p + \sum_{i=1}^{3} \Delta m_i
```

#### Algebraic

None.

### Coupling Terms

None.

## Initialization

### Initial Values

Symbol | Units  | JSON | Description               | Default Value | Note
-------|--------|------|---------------------------|---------------|--------------------
$p$    | [p.u.] | `p`  | Initial junction pressure | -             | Finite and positive

## Monitors

Monitor | Units  | Description       | Note
--------|--------|-------------------|-----
`p`     | [p.u.] | Junction pressure |
