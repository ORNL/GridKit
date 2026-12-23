# ISOGOV1

ISOGOV1 is a steam turbine-governor model with proportional and integral speed
control, a limited steam valve, and a reheater lead-lag. The integral path
restores the speed to its reference.

## Notes

- The speed-control integrator is not limited and winds up while the valve is
  at a limit.

## Block Diagram

![ISOGOV1 governor block diagram](../../../../../docs/Figures/PhasorDynamics/ISOGOV1/diagram.png)

Figure 1: ISOGOV1 governor model. Figure courtesy of the
[PowerWorld ISOGOV1 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20ISOGOV1.htm).

## Model Parameters

Symbol            | Units    | JSON    | Description                 | Typical Value | Note
------------------|----------|---------|-----------------------------|---------------|---------
$R$               | [p.u.]   | `R`     | Permanent droop             | 0.05          |
$K_i$             | [p.u./s] | `Ki`    | Integrator gain             | 1.0           |
$T_1$             | [s]      | `T1`    | Steam bowl time constant    | 0.5           |
$V^{\max}$        | [p.u.]   | `Vmax`  | Maximum valve position      | 1.0           |
$V^{\min}$        | [p.u.]   | `Vmin`  | Minimum valve position      | 0.0           |
$T_2$             | [s]      | `T2`    | Reheater lead time constant | 2.1           |
$T_3$             | [s]      | `T3`    | Reheater lag time constant  | 7.0           |
$D_\mathrm{t}$    | [p.u.]   | `Dt`    | Turbine damping coefficient | 0.0           |
$T^\mathrm{rate}$ | [MW]     | `Trate` | Turbine-rating power base   | 100.0         | Required

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_1, T_3\} \\
  T^\mathrm{rate} &> 0 \\
  K_i, T_2 &\ge 0 \\
  R &> 0 \\
  V^{\min} &< V^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{T^\mathrm{rate}}
\end{aligned}
```

## Model Ports

Name    | Port   | Init    | Description
--------|--------|---------|----------------------------------
`speed` | Input  | Known   | Machine speed deviation
`pref`  | Input  | Unknown | Speed-load reference
`paux`  | Input  | Known   | Auxiliary power input
`pmech` | Output | Known   | Mechanical power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol         | Units  | Description              | Note
---------------|--------|--------------------------|----------------------------------
$x_\mathrm{T}$ | [p.u.] | Reheater lead-lag state  | State 1 in Fig. 1; component base
$V$            | [p.u.] | Valve position           | State 2 in Fig. 1; component base
$x_\mathrm{I}$ | [p.u.] | Speed-control integrator | State 3 in Fig. 1; component base

#### Algebraic

Symbol         | Units  | Description      | Note
---------------|--------|------------------|---------------------------------------
$P_\mathrm{m}$ | [p.u.] | Mechanical power | System base; published through `pmech`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description             | Note
-----------------|--------|-------------------------|--------------------------------
$\omega$         | [p.u.] | Machine speed deviation | Signal port `speed`
$P^\mathrm{ref}$ | [p.u.] | Speed-load reference    | Signal port `pref`; system base
$P^\mathrm{aux}$ | [p.u.] | Auxiliary power input   | Signal port `paux`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  e_\omega &= k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - \omega
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_\mathrm{T} + \dfrac{1}{T_3}(V - x_\mathrm{T}) \\
  0 &= -\dot{V} + \text{antiwindup}\left(V, \dfrac{1}{T_1}\left[\dfrac{e_\omega}{R} + x_\mathrm{I} - V\right];\, V^{\min}, V^{\max}\right) \\
  0 &= -\dot{x}_\mathrm{I} + K_i e_\omega
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{base} P_\mathrm{m} + \text{leadlag}(V, x_\mathrm{T}; T_2, T_3) - D_\mathrm{t}\omega
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  P_\mathrm{m} &\leftarrow \text{mechanical power} \\
  \omega &\leftarrow \text{machine speed deviation or 0} \\
  P^\mathrm{aux} &\leftarrow \text{auxiliary power input or 0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  V &\leftarrow k_\mathrm{base} P_\mathrm{m} + D_\mathrm{t}\omega \\
  x_\mathrm{T} &\leftarrow V \\
  x_\mathrm{I} &\leftarrow V
\end{aligned}
```

Initialization rejects $V$ outside $[V^{\min}, V^{\max}]$.

### Output Initialization

```math
\begin{aligned}
  P^\mathrm{ref} &\leftarrow \dfrac{\omega}{k_\mathrm{base}} - P^\mathrm{aux}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor    | Units  | Description              | Note
-----------|--------|--------------------------|--------------------------------
`pmech`    | [p.u.] | Mechanical power output  | $P_\mathrm{m}$ (system base)
`valve`    | [p.u.] | Valve position           | $V$ (component base)
`integral` | [p.u.] | Speed-control integrator | $x_\mathrm{I}$ (component base)
