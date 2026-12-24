# LDFR

LDFR is a static load model whose constant-power and constant-current parts
depend exponentially on the bus frequency.

## Notes

- $\alpha_I$ splits the initial load because the state file gives only the
  terminal current.
- A constant-impedance part is a separate [LoadZ](../LoadZ/README.md).

## Block Diagram

![LDFR load block diagram](../../../../../docs/Figures/PhasorDynamics/LDFR/diagram.png)

Figure 1: LDFR load model. Figure courtesy of the
[PowerWorld LDFR model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Load%20Characteristic%20LDFR.htm).

## Model Parameters

Symbol     | Units | JSON     | Description                                          | Typical Value | Note
-----------|-------|----------|------------------------------------------------------|---------------|-------------------------------------------------------
$m$        | [-]   | `Ple`    | Constant-power active-power frequency exponent       | 0.0           |
$n$        | [-]   | `Qle`    | Constant-power reactive-power frequency exponent     | 0.0           |
$r$        | [-]   | `Iple`   | Constant-current active-current frequency exponent   | 0.0           |
$s$        | [-]   | `Iqle`   | Constant-current reactive-current frequency exponent | 0.0           |
$\alpha_I$ | [-]   | `alphaI` | Constant-current load fraction                       | 1.0           | Not a PowerWorld parameter; the rest is constant power

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \alpha_I &\ge 0 \\
  \alpha_I &\le 1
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
  P &= P_\mathrm{o} f^m + V I_\mathrm{po} f^r \\
  Q &= Q_\mathrm{o} f^n + V I_\mathrm{qo} f^s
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
  P &\leftarrow -(V_r I_r + V_i I_i) \\
  Q &\leftarrow -(V_i I_r - V_r I_i) \\
  P_\mathrm{o} &\leftarrow (1 - \alpha_I) P f^{-m} \\
  Q_\mathrm{o} &\leftarrow (1 - \alpha_I) Q f^{-n} \\
  I_\mathrm{po} &\leftarrow \dfrac{\alpha_I}{V} P f^{-r} \\
  I_\mathrm{qo} &\leftarrow \dfrac{\alpha_I}{V} Q f^{-s}
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|--------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | System base
`q`     | [p.u.] | Reactive power into the bus           | System base
