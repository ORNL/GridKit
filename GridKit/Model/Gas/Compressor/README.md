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

#### Differential or Algebraic

Symbol         | Units  | Description               | Note
---------------|--------|---------------------------|-----
$p^\mathrm{s}$ | [p.u.] | Suction junction pressure |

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

The suction junction receives the sum of the contributions from the
discharge-side terminals $D$.

```math
\Delta m \leftarrow \sum_{d \in D} \Delta m_d
```

## Initialization

### Initial Values

Symbol   | Units | JSON    | Description                         | Default Value | Note
---------|-------|---------|-------------------------------------|---------------|--------------------
$\alpha$ | [-]   | `alpha` | Discharge-to-suction pressure ratio | -             | Finite and positive

## Monitors

The discharge-side [storage coefficient](../Junction/README.md#model-derived-parameters)
$C_c(p)$ accounts for gas accumulating in the connected pipe ends.

Monitor | Units  | Description          | Note
--------|--------|----------------------|-------------------------------
`p`     | [p.u.] | Discharge pressure   |
`m`     | [p.u.] | Discharged mass flow | $C_c(p)\,\alpha\dot p^\mathrm{s} - \sum_{d \in D} \Delta m_d$
