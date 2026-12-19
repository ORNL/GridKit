# WTGARA

WTGARA computes Type 3 wind turbine mechanical power from blade pitch.

## Block Diagram

[PowerWorld WTGAR_A](https://www.powerworld.com/WebHelp/Content/TransientModels_PDF/Generator/Others/Aerodynamic%20Model%20WTGAR_A.pdf)

## Model Parameters

Symbol            | Units       | JSON  | Description        | Typical Value | Note
------------------|-------------|-------|--------------------|---------------|---------------
$S^\mathrm{base}$ | [MVA]       | `mva` | Turbine power base | Required      |
$K_\mathrm{a}$    | [p.u./deg²] | `Ka`  | Aerodynamic gain   | 0.007         | Component base

### Parameter Validation

```math
\begin{aligned}
  S^\mathrm{base} &> 0 \\
  K_\mathrm{a} &\ge 0
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}}
\end{aligned}
```

## Model Ports

Name    | Port   | Init  | Description
--------|--------|-------|--------------------------------
`pitch` | Input  | Known | Blade pitch angle
`pmech` | Output | Known | Mechanical power on system base

## Model Variables

### Internal Variables

#### Differential

None.

#### Algebraic

Symbol         | Units  | Description      | Note
---------------|--------|------------------|------------
$P_\mathrm{m}$ | [p.u.] | Mechanical power | System base

### External Variables

#### Differential

None.

#### Algebraic

Symbol   | Units | Description       | Note
---------|-------|-------------------|--------------------
$\theta$ | [deg] | Blade pitch angle | Signal port `pitch`

## Model Equations

### Internal Equations

#### Differential

None.

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{base}P_\mathrm{m} + P_\mathrm{m}^\mathrm{ref}
       - K_\mathrm{a}\theta(\theta-\theta^\mathrm{ref})
\end{aligned}
```

### External Equations

None.

## Initialization

Use the supplied pitch and mechanical power.

```math
\begin{aligned}
  \theta^\mathrm{ref} &\leftarrow \theta \\
  P_\mathrm{m}^\mathrm{ref} &\leftarrow k_\mathrm{base}P_\mathrm{m}
\end{aligned}
```

## Monitors

Monitor | Units  | Description      | Note
--------|--------|------------------|-----------------------------
`pmech` | [p.u.] | Mechanical power | $P_\mathrm{m}$ (system base)
