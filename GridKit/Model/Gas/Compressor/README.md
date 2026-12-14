# Compressor

The compressor has one suction inlet and one discharge outlet. It holds
the discharge pressure at a fixed ratio $\alpha$ to the suction pressure.

## Notes

- The compressor stores no gas and consumes no fuel. Both terminals carry
  the same mass flow $m$, positive from suction to discharge.

## Block Diagram

![Mass flow from suction to discharge with a pressure transmitter at the outlet](../../../../docs/Figures/Gas/Compressor/diagram.png)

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

The downstream component connects to the discharge using the compressor ID.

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

Let $d$ be the terminal connected to the discharge. Its
[flow and storage contributions](../README.md#pressure-nodes) enter the
suction balance with $\dot p=\alpha\dot p^\mathrm{s}$.

Terminal   | Mass flow $\Delta m_i$ [p.u.] | Storage coefficient $C_i(p^\mathrm{s})$ [s]
-----------|-------------------------------|---------------------------------------------
`junction` | $\Delta m_d$                  | $\alpha C_d(\alpha p^\mathrm{s})$

## Initialization

### Initial Values

Symbol   | Units | JSON    | Description                         | Default Value | Note
---------|-------|---------|-------------------------------------|---------------|--------------------
$\alpha$ | [-]   | `alpha` | Discharge-to-suction pressure ratio | -             | Finite and positive

## Monitors

Monitor | Units  | Description          | Note
--------|--------|----------------------|-------------------------------
`p`     | [p.u.] | Discharge pressure   |
`m`     | [p.u.] | Discharged mass flow | $C_d(p)\,\dot p - \Delta m_d$
