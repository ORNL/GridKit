# GasBus

A gas bus owns the pressure $p$ and the mass-flow balance residual. Each
connected device adds its mass flow after the bus resets the residual to the
injection $q$.

## Notes

- A gas load has a negative injection $q$.
- Connected GasBranch models add their terminal storage, so $p$ is a
  differential variable.

## Model Parameters

None.

### Parameter Validation

None.

### Model Derived Parameters

None.

## Model Ports

None.

## Model Variables

### Internal Variables

#### Differential

Symbol | Units | Description  | Note
-------|-------|--------------|-----
$p$    | [Pa]  | Bus pressure |

#### Algebraic

None.

### External Variables

#### Differential

None.

#### Algebraic

None.

## Model Equations

Let $\mathcal{D}$ denote the set of components connected to the bus, and let
$q_d$ be the mass flow component $d$ adds.

### Internal Equations

#### Differential

```math
0 = q + \sum_{d \in \mathcal{D}} q_d
```

#### Algebraic

None.

### External Equations

None.

## Initialization

### Initial Values

Symbol | Units  | JSON | Description          | Note
-------|--------|------|----------------------|---------------------------
$p$    | [Pa]   | `p`  | Initial bus pressure | Required; must be positive
$q$    | [kg/s] | `q`  | Initial injection    | Defaults to zero

A state file gives these entries for every gas bus, keyed by bus number.

The solver advances $\Delta p$ in MPa. Devices read $p=p_0+10^6\Delta p$ in Pa.

### Internal Initialization

The derivative vector entries initialize to zero.

## Monitors

Monitor | Units | Description  | Note
--------|-------|--------------|-----
`p`     | [Pa]  | Bus pressure |
