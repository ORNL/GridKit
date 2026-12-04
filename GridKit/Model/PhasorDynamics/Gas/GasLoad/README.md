# GasLoad

GasLoad withdraws gas from a gas bus in proportion to turbine mechanical power.

## Notes

- The gas lower heating value is $h_L = 47.1\ \mathrm{MJ/kg}$.

## Block Diagram

![GasLoad model block diagram](../../../../../docs/Figures/PhasorDynamics/GasLoad/diagram.png)

Figure 1: GasLoad model.

## Model Parameters

Symbol | Units       | JSON | Description       | Typical Value | Note
-------|-------------|------|-------------------|---------------|----------------------
$H$    | [MMBtu/MWh] | `H`  | Turbine heat rate | Required      | Per MWh of shaft work

### Parameter Validation

```math
H > 0
```

### Model Derived Parameters

```math
k_f = \dfrac{H}{h_L}, \qquad
k_f\,[\mathrm{kg/MJ}] = \dfrac{H\,[\mathrm{MMBtu/MWh}]}{160.712}
```

## Model Ports

Name    | Port   | Init  | Description
--------|--------|-------|----------------------------------
`bus`   | GasBus | Known | Required gas-bus terminal
`pmech` | Input  | Known | Required mechanical power on system base [p.u.]

## Model Variables

### Internal Variables

#### Differential

None.

#### Algebraic

None.

### External Variables

#### Differential

None.

#### Algebraic

Symbol         | Units | Description              | Note
---------------|-------|--------------------------|------------------------
$P_\mathrm{m}$ | [MW]  | Turbine mechanical power | `pmech` converted to MW

## Model Equations

### Internal Equations

#### Differential

None.

#### Algebraic

None.

### External Equations

```math
\begin{aligned}
  \Delta q^\mathrm{bus} &+= -k_f P_\mathrm{m}
\end{aligned}
```

## Initialization

None.

## Monitors

Monitor | Units  | Description        | Note
--------|--------|--------------------|--------------------------
`q`     | [kg/s] | Terminal mass flow | Oriented entering the bus
