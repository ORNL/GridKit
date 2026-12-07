# Junction

A junction owns the pressure $p$ and balances the terminal mass flows of its connected devices.

## Block Diagram

![Device mass flows entering a junction at pressure p](../../../../docs/Figures/Gas/Junction/diagram.png)

Figure 1: Junction model.

## Model Parameters

None.

### Parameter Validation

None.

### Model Derived Parameters

Let $\mathcal{P}$ denote the set of [Pipe](../Pipe/README.md) terminals connected
to the junction and $\mathcal{C}$ the set of [Compressor](../Compressor/README.md)
models drawing from it. The junction requires $T_1 > 0$.

```math
\begin{aligned}
  T_1 &= \dfrac{1}{2} \sum_{k \in \mathcal{P}} T_{p,k}\, b_{1,k} + \sum_{c \in \mathcal{C}} \alpha_c\, T_{1,c} \\
  T_2 &= \sum_{k \in \mathcal{P}} T_{p,k}\, \beta_k + \sum_{c \in \mathcal{C}} \alpha_c^2\, T_{2,c}
\end{aligned}
```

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

Let $\mathcal{D}$ denote the set of components connected to the junction, let
$q_d$ be the mass flow component $d$ adds, and let $w$ be the withdrawal applied
to the junction, zero when none is applied.

### Internal Equations

#### Differential

```math
0 = -\dot p + \dfrac{1}{T_1 + T_2\, p} \left( -w + \sum_{d \in \mathcal{D}} q_d \right)
```

#### Algebraic

None.

### External Equations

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
