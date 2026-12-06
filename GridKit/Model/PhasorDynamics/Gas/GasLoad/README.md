# GasLoad

GasLoad withdraws turbine fuel from a gas bus and can publish the terminal pressure.

## Block Diagram

![GasLoad model block diagram](../../../../../docs/Figures/PhasorDynamics/GasLoad/diagram.png)

Figure 1: GasLoad model.

## Model Parameters

Symbol | Units       | JSON | Description       | Typical Value | Note
-------|-------------|------|-------------------|---------------|----------------------
$H$    | [MMBtu/MWh] | `H`  | Turbine heat rate | With `pmech`  | Per MWh of shaft work, with gas lower heating value $h_L = 47.1\ \mathrm{MJ/kg}$

### Parameter Validation

```math
H > 0 \quad\text{with mechanical-power input}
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
`pmech` | Input  | Known | Mechanical power on system base [p.u.]
`qfuel` | Input  | Known | Turbine fuel mass flow [kg/s]
`pgas`  | Output | Known | Optional absolute gas-bus pressure [Pa]

Connect exactly one of `pmech` and `qfuel`. Governors on the same gas bus can share one `pgas` output.

## Model Variables

### Internal Variables

#### Differential

None.

#### Algebraic

$p_\mathrm{gas}$ [Pa] when the pressure output is connected.

### External Variables

#### Differential

Terminal pressure $p$ [Pa] at a dynamic gas bus. A fixed-pressure bus prescribes $p$.

#### Algebraic

Symbol         | Units | Description              | Note
---------------|-------|--------------------------|------------------------
$P_\mathrm{m}$ | [MW]  | Turbine mechanical power | `pmech` converted to MW
$q_\mathrm{fuel}$ | [kg/s] | Turbine fuel mass flow | `qfuel` input

## Model Equations

### Internal Equations

#### Differential

None.

#### Algebraic

With `pgas` connected, $0=(p-p_\mathrm{gas})/10^6$.

### External Equations

```math
\begin{aligned}
  \Delta q^\mathrm{bus} &+= \begin{cases}
    -q_\mathrm{fuel} & \text{with fuel-flow input} \\
    -k_f P_\mathrm{m} & \text{with mechanical-power input}
  \end{cases}
\end{aligned}
```

## Initialization

Set $p_\mathrm{gas}\leftarrow p$ when connected.

## Monitors

Monitor | Units  | Description        | Note
--------|--------|--------------------|--------------------------
`q`     | [kg/s] | Terminal mass flow | Oriented entering the bus
