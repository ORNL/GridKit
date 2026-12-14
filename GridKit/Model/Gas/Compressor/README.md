# Compressor

The compressor holds its discharge pressure at a fixed ratio $\alpha$ to the suction pressure.

## Notes

- The compressor assumes zero internal gas storage and zero fuel consumption.

## Block Diagram

![Device mass flows entering a compressor at pressure ratio alpha to its suction node](../../../../docs/Figures/Gas/Compressor/diagram.png)

Figure 1: Compressor model.

## Model Parameters

None.

### Parameter Validation

None.

### Model Derived Parameters

None.

## Model Ports

Name       | Port     | Description
-----------|----------|-------------------------------------------------
`junction` | Gas node | Required suction terminal
`p`        | Output   | Optional output of the discharge pressure [p.u.]

## Model Variables

### Internal Variables

#### Differential

None.

#### Algebraic

Symbol | Units  | Description        | Note
-------|--------|--------------------|-----
$p$    | [p.u.] | Discharge pressure |

### External Variables

#### Differential or Algebraic

Symbol         | Units  | Description      | Note
---------------|--------|------------------|-----
$p^\mathrm{s}$ | [p.u.] | Suction pressure |

## Model Equations

The ideal pressure ratio follows
[Gyrya and Zlotnik, Eq. (31)](https://arxiv.org/pdf/1803.00418#page=10).
Ratios $0<\alpha<1$ model a fixed pressure reduction.

### Internal Equations

#### Differential

None.

#### Algebraic

```math
0 = -p + \alpha p^\mathrm{s}
```

### Coupling Terms

Let $D$ be the discharge terminals and $C_c(p)$ their total
[storage coefficient](../README.md#pressure-nodes). The fixed pressure ratio
gives $\dot p=\alpha\dot p^\mathrm{s}$.

Terminal   | Mass flow $\Delta m_i$ [p.u.] | Storage coefficient $C_i(p^\mathrm{s})$ [s]
-----------|-------------------------------|---------------------------------------------
`junction` | $\sum_{d \in D} \Delta m_d$   | $\alpha C_c(\alpha p^\mathrm{s})$

The optional `p` output reports the discharge pressure $p$.

## Initialization

### Initial Values

Symbol   | Units | JSON    | Description                         | Default Value | Note
---------|-------|---------|-------------------------------------|---------------|--------------------
$\alpha$ | [-]   | `alpha` | Discharge-to-suction pressure ratio | -             | Finite and positive

## Monitors

Monitor | Units  | Description          | Note
--------|--------|----------------------|-------------------------------
`p`     | [p.u.] | Discharge pressure   |
`m`     | [p.u.] | Discharged mass flow | $C_c(p)\,\alpha\dot p^\mathrm{s} - \sum_{d \in D} \Delta m_d$
