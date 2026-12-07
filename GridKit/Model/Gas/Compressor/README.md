# Compressor

The compressor is a [Junction](../Junction/README.md) held at the pressure ratio $\alpha$ to its suction junction.

## Notes

- The compressor assumes zero internal gas storage and zero fuel consumption.

## Block Diagram

![Device mass flows entering a compressor at pressure ratio alpha to its suction junction](../../../../docs/Figures/Gas/Compressor/diagram.png)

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
`junction` | Junction | Required suction junction terminal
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

#### Differential

Symbol         | Units  | Description               | Note
---------------|--------|---------------------------|-----
$p^\mathrm{s}$ | [p.u.] | Suction junction pressure |

#### Algebraic

None.

## Model Equations

Let $\mathcal{D}$ denote the set of components connected to the compressor and
let $q_d$ be the mass flow component $d$ adds.

### Internal Equations

#### Differential

None.

#### Algebraic

```math
0 = -p + \alpha p^\mathrm{s}
```

### External Equations

```math
\Delta q += \sum_{d \in \mathcal{D}} q_d
```

## Initialization

### Initial Values

Symbol   | Units | JSON    | Description                         | Default Value | Note
---------|-------|---------|-------------------------------------|---------------|--------------------
$\alpha$ | [-]   | `alpha` | Discharge-to-suction pressure ratio | -             | Finite and positive

## Monitors

Monitor | Units  | Description          | Note
--------|--------|----------------------|-------------------------------
`p`     | [p.u.] | Discharge pressure   |
`q`     | [p.u.] | Discharged mass flow | $-\sum_{d \in \mathcal{D}} q_d$
