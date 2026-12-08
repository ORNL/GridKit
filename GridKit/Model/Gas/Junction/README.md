# Junction

A junction connects its terminals at a common pressure $p$, with zero fitting
volume and no local pressure loss. Gas stored in the adjacent pipes determines
the pressure dynamics.

## Block Diagram

![Device mass flows entering a junction at pressure p](../../../../docs/Figures/Gas/Junction/diagram.png)

Figure 1: Junction model.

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

The signed nodal mass balance follows
[Gyrya and Zlotnik, Eq. (30) and §4.3](https://arxiv.org/pdf/1803.00418#page=10).
Here $D$ is the set of connected terminals and $w$ is the applied mass flow
in per unit, positive for withdrawal and zero by default.

### Internal Equations

#### Differential

```math
0 = -C_J(p)\,\dot p - w + \sum_{d \in D} \Delta m_d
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
