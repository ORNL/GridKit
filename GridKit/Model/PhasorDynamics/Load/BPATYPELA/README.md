# BPATYPELA

BPA type LA is a static load model with constant-impedance, constant-current,
and constant-power terms and a constant-power term with linear frequency
dependence for each of active and reactive power.

## Notes

- PowerWorld gives the active power only. The reactive power has the same form
  with its own fractions and frequency factor, as in the BPA program.
- With `P4` = `Q4` = 0 the load does not depend on the frequency, unlike
  [WSCC](../WSCC/README.md).
- The fractions refer to a voltage of 1 p.u. and need not sum to 1 because the
  initial operating point sets the scale.

## Block Diagram

![BPATYPELA load block diagram](../../../../../docs/Figures/PhasorDynamics/BPATYPELA/diagram.png)

Figure 1: BPATYPELA load model. Figure courtesy of the
[PowerWorld BPATYPELA model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Load%20Characteristic%20BPA%20TYPE%20LA.htm).

## Model Parameters

Symbol          | Units  | JSON  | Description                                                | Typical Value | Note
----------------|--------|-------|------------------------------------------------------------|---------------|-----
$P_1$           | [p.u.] | `P1`  | Constant-impedance active-power fraction                   | 0.0           |
$P_2$           | [p.u.] | `P2`  | Constant-current active-power fraction                     | 1.0           |
$P_3$           | [p.u.] | `P3`  | Constant-power active-power fraction                       | 0.0           |
$P_4$           | [p.u.] | `P4`  | Frequency-dependent constant-power active-power fraction   | 0.0           |
$Q_1$           | [p.u.] | `Q1`  | Constant-impedance reactive-power fraction                 | 1.0           |
$Q_2$           | [p.u.] | `Q2`  | Constant-current reactive-power fraction                   | 0.0           |
$Q_3$           | [p.u.] | `Q3`  | Constant-power reactive-power fraction                     | 0.0           |
$Q_4$           | [p.u.] | `Q4`  | Frequency-dependent constant-power reactive-power fraction | 0.0           |
$L_\mathrm{DP}$ | [p.u.] | `LDP` | Active-power frequency factor                              | 0.0           |
$L_\mathrm{DQ}$ | [p.u.] | `LDQ` | Reactive-power frequency factor                            | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

None.

### Model Derived Parameters

None.

## Model Ports

Name   | Port  | Init  | Description
-------|-------|-------|---------------------------------
`bus`  | Bus   | Known | Terminal bus voltage
`freq` | Input | Known | Bus frequency, absolute per unit

## Model Variables

### Internal Variables

#### Differential

None.

#### Algebraic

Symbol | Units  | Description                           | Note
-------|--------|---------------------------------------|------------
$I_r$  | [p.u.] | Terminal current, real component      | System base
$I_i$  | [p.u.] | Terminal current, imaginary component | System base

### External Variables

#### Differential

None.

#### Algebraic

Symbol | Units  | Description                           | Note
-------|--------|---------------------------------------|-------------------
$V_r$  | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$  | [p.u.] | Terminal voltage, imaginary component | Bus input
$f$    | [p.u.] | Bus frequency, absolute per unit      | Signal port `freq`

## Model Equations

```math
\begin{aligned}
  V^2 &= V_r^2 + V_i^2 \\
  \Delta_P &= L_\mathrm{DP}(f - 1) \\
  \Delta_Q &= L_\mathrm{DQ}(f - 1) \\
  P &= P_0\left[P_1 V^2 + P_2 V + P_3 + P_4(1 + \Delta_P)\right] \\
  Q &= Q_0\left[Q_1 V^2 + Q_2 V + Q_3 + Q_4(1 + \Delta_Q)\right]
\end{aligned}
```

### Internal Equations

#### Differential

None.

#### Algebraic

```math
\begin{aligned}
  0 &= -I_r - \dfrac{1}{V^2}(V_r P + V_i Q) \\
  0 &= -I_i - \dfrac{1}{V^2}(V_i P - V_r Q)
\end{aligned}
```

### External Equations

```math
\begin{aligned}
  \Delta I_r^\mathrm{bus} &+= I_r \\
  \Delta I_i^\mathrm{bus} &+= I_i
\end{aligned}
```

## Initialization

### Initial Values

Symbol | Units  | JSON         | Description                                                    | Default
-------|--------|--------------|----------------------------------------------------------------|--------
$I_r$  | [p.u.] | `ir`         | Initial real terminal current into the bus on system base      |
$I_i$  | [p.u.] | `ii`         | Initial imaginary terminal current into the bus on system base |
       | -      | `in_service` | Initial service status                                         | `true`
$f$    | [p.u.] | `freq`       | Bus frequency, absolute per unit                               | 1.0

### Input Initialization

```math
\begin{aligned}
  V_r, V_i &\leftarrow \text{terminal bus voltage}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  \Delta_P &\leftarrow L_\mathrm{DP}(f - 1) \\
  V^2 &\leftarrow V_r^2 + V_i^2 \\
  \Delta_Q &\leftarrow L_\mathrm{DQ}(f - 1) \\
  P_0 &\leftarrow -\dfrac{V_r I_r + V_i I_i}{P_1 V^2 + P_2 V + P_3 + P_4(1 + \Delta_P)} \\
  Q_0 &\leftarrow -\dfrac{V_i I_r - V_r I_i}{Q_1 V^2 + Q_2 V + Q_3 + Q_4(1 + \Delta_Q)}
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|--------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | System base
`q`     | [p.u.] | Reactive power into the bus           | System base
