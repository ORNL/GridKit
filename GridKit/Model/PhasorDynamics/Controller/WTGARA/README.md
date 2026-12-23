# WTGARA

WTGARA is the WECC wind-turbine aerodynamic model that lowers the mechanical
power as the blade pitch increases.

## Notes

- The wind speed is constant; a step on `pm0` represents a change of the
  available power.
- The rating `MVABase` is not inherited from the converter.

## Block Diagram

![WTGARA aerodynamic block diagram](../../../../../docs/Figures/PhasorDynamics/WTGARA/diagram.png)

Figure 1: WTGARA aerodynamic model. Figure courtesy of the
[PowerWorld WTGARA model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Aerodynamic%20Model%20WTGAR_A.htm).

## Model Parameters

Symbol            | Units        | JSON      | Description             | Typical Value | Note
------------------|--------------|-----------|-------------------------|---------------|-----
$K_a$             | [p.u./deg^2] | `Ka`      | Aerodynamic gain factor | 0.007         |
$\theta_0$        | [deg]        | `Theta`   | Initial pitch angle     | 0.0           |
$S^\mathrm{base}$ | [MVA]        | `MVABase` | Component power base    | 100.0         |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  S^\mathrm{base} &> 0 \\
  \theta_0 &\ge 0 \\
  K_a &> 0
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}}
\end{aligned}
```

## Model Ports

Name    | Port   | Init    | Description
--------|--------|---------|--------------------------------------
`theta` | Input  | Unknown | Blade pitch angle
`pm0`   | Input  | Unknown | Mechanical power at the initial pitch
`pmech` | Output | Known   | Mechanical power output; required

## Model Variables

### Internal Variables

#### Differential

None.

#### Algebraic

Symbol         | Units  | Description      | Note
---------------|--------|------------------|---------------------------------------
$P_\mathrm{m}$ | [p.u.] | Mechanical power | System base; published through `pmech`

### External Variables

#### Differential

None.

#### Algebraic

Symbol            | Units  | Description                           | Note
------------------|--------|---------------------------------------|-------------------------------
$\theta$          | [deg]  | Blade pitch angle                     | Signal port `theta`
$P_{\mathrm{m}0}$ | [p.u.] | Mechanical power at the initial pitch | Signal port `pm0`; system base

## Model Equations

### Internal Equations

#### Differential

None.

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{base} P_\mathrm{m} + k_\mathrm{base}P_{\mathrm{m}0} - K_a\theta(\theta - \theta_0)
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  P_\mathrm{m} &\leftarrow \text{mechanical power}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

### Output Initialization

```math
\begin{aligned}
  \theta &\leftarrow \theta_0 \\
  P_{\mathrm{m}0} &\leftarrow P_\mathrm{m}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor | Units  | Description             | Note
--------|--------|-------------------------|-----------------------------
`pmech` | [p.u.] | Mechanical power output | $P_\mathrm{m}$ (system base)
