# IEEL

IEEL is a static load model with three exponential voltage terms and a linear
frequency term for each of active and reactive power.

## Notes

None.

## Block Diagram

![IEEL load block diagram](../../../../../docs/Figures/PhasorDynamics/IEEL/diagram.png)

Figure 1: IEEL load model. Figure courtesy of the
[PowerWorld IEEL model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Load%20Characteristic%20IEEL.htm).

## Model Parameters

Symbol | Units  | JSON | Description                          | Typical Value | Note
-------|--------|------|--------------------------------------|---------------|-----
$a_1$  | [p.u.] | `a1` | Active-power fraction 1              | 1.0           |
$a_2$  | [p.u.] | `a2` | Active-power fraction 2              | 0.0           |
$a_3$  | [p.u.] | `a3` | Active-power fraction 3              | 0.0           |
$a_4$  | [p.u.] | `a4` | Reactive-power fraction 1            | 1.0           |
$a_5$  | [p.u.] | `a5` | Reactive-power fraction 2            | 0.0           |
$a_6$  | [p.u.] | `a6` | Reactive-power fraction 3            | 0.0           |
$a_7$  | [p.u.] | `a7` | Active-power frequency coefficient   | 0.0           |
$a_8$  | [p.u.] | `a8` | Reactive-power frequency coefficient | 0.0           |
$n_1$  | [-]    | `n1` | Active-power exponent 1              | 1.0           |
$n_2$  | [-]    | `n2` | Active-power exponent 2              | 0.0           |
$n_3$  | [-]    | `n3` | Active-power exponent 3              | 0.0           |
$n_4$  | [-]    | `n4` | Reactive-power exponent 1            | 2.0           |
$n_5$  | [-]    | `n5` | Reactive-power exponent 2            | 0.0           |
$n_6$  | [-]    | `n6` | Reactive-power exponent 3            | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  n_1, n_2, n_3, n_4, n_5, n_6 &\ge 0
\end{aligned}
```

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
  P &= P_\mathrm{load}(a_1 V^{n_1} + a_2 V^{n_2} + a_3 V^{n_3})\left[1 + a_7(f - 1)\right] \\
  Q &= Q_\mathrm{load}(a_4 V^{n_4} + a_5 V^{n_5} + a_6 V^{n_6})\left[1 + a_8(f - 1)\right]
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
  P_\mathrm{load} &\leftarrow -\dfrac{V_r I_r + V_i I_i}{(a_1 V^{n_1} + a_2 V^{n_2} + a_3 V^{n_3})\left[1 + a_7(f - 1)\right]} \\
  Q_\mathrm{load} &\leftarrow -\dfrac{V_i I_r - V_r I_i}{(a_4 V^{n_4} + a_5 V^{n_5} + a_6 V^{n_6})\left[1 + a_8(f - 1)\right]}
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|--------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | System base
`q`     | [p.u.] | Reactive power into the bus           | System base
