# GasCompressor

GasCompressor moves gas from bus 1 to bus 2 and holds the ratio of their
pressures at its initial value.

## Notes

- As in the GasTranSim ratio control, the compressor has no volume and uses no
  gas.
- The ratio is held through its time derivative, because the direct constraint
  $p_2 = \alpha p_1$ would make the system index 2.
- At least one terminal bus must be a GasBus.

## Model Parameters

None.

### Parameter Validation

None.

### Model Derived Parameters

None.

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|-----------------------
`bus1` | GasBus | Known | Required suction bus
`bus2` | GasBus | Known | Required discharge bus

## Model Variables

### Internal Variables

#### Differential

None.

#### Algebraic

Symbol | Units  | Description | Note
-------|--------|-------------|-----------------------------
$q$    | [kg/s] | Mass flow   | Positive from bus 1 to bus 2

### External Variables

#### Differential

Symbol | Units | Description        | Note
-------|-------|--------------------|--------------------
$p_1$  | [Pa]  | Suction pressure   | Owned by bus object
$p_2$  | [Pa]  | Discharge pressure | Owned by bus object

#### Algebraic

None.

## Model Equations

### Internal Equations

#### Differential

```math
0 = -\dot p_2 + \alpha \dot p_1
```

#### Algebraic

None.

### External Equations

```math
\begin{aligned}
  \Delta q^\mathrm{bus}_1 &+= -q \\
  \Delta q^\mathrm{bus}_2 &+= q
\end{aligned}
```

## Initialization

### Initial Values

Symbol | Units  | JSON | Description       | Note
-------|--------|------|-------------------|-----------------
$q$    | [kg/s] | `q`  | Initial mass flow | Defaults to zero

### Internal Initialization

Initialization requires $p_1, p_2 > 0$:

```math
\alpha \leftarrow \dfrac{p_2}{p_1}
```

## Monitors

Monitor | Units  | Description | Note
--------|--------|-------------|-----------------------------
`q`     | [kg/s] | Mass flow   | Positive from bus 1 to bus 2
