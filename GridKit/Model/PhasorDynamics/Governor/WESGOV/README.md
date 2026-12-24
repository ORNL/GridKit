# WESGOV

WESGOV is the Westinghouse digital governor for gas turbines, a
proportional-integral speed control with a droop on measured electrical power
and a two-lag turbine.

## Notes

- The digital control is continuous, the limit of a zero sampling period. The
  periods `DeltaTC` and `DeltaTP` and the change limit per period `Alim` must
  be zero. PowerWorld reads `Alim` without using it.
- The `dbL`/`dbH` speed deadband is part of WESGOVD only and is inactive when
  both are zero.
- The control and the turbine have no position limits.

## Block Diagram

![WESGOV governor block diagram](../../../../../docs/Figures/PhasorDynamics/WESGOV/diagram.png)

Figure 1: WESGOV governor model. Figure courtesy of the
[PowerWorld WESGOV model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20WESGOV%20and%20WESGOVD.htm).

## Model Parameters

Symbol            | Units  | JSON      | Description                             | Typical Value | Note
------------------|--------|-----------|-----------------------------------------|---------------|----------
$\Delta T_C$      | [s]    | `DeltaTC` | Sampling period of the speed            | 0.0           | Must be 0
$\Delta T_P$      | [s]    | `DeltaTP` | Sampling period of the electrical power | 0.0           | Must be 0
$R$               | [p.u.] | `Droop`   | Droop on electrical power               | 0.05          |
$K_p$             | [p.u.] | `Kp`      | Proportional gain                       | 10.0          |
$T_i$             | [s]    | `Ti`      | Integrator time constant                | 0.5           |
$T_1$             | [s]    | `T1`      | First turbine time constant             | 0.1           |
$T_2$             | [s]    | `T2`      | Second turbine time constant            | 0.3           |
$A_\mathrm{lim}$  | [p.u.] | `Alim`    | Maximum change per sampling period      | 0.0           | Must be 0
$T_\mathrm{pe}$   | [s]    | `Tpe`     | Power transducer time constant          | 0.1           |
$D_\mathrm{H}$    | [p.u.] | `dbH`     | Speed deadband upper limit              | 0.0           | WESGOVD
$D_\mathrm{L}$    | [p.u.] | `dbL`     | Speed deadband lower limit              | 0.0           | WESGOVD
$T^\mathrm{rate}$ | [MW]   | `Trate`   | Turbine-rating power base               | 100.0         | Required

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_i, T_1, T_2, T_\mathrm{pe}\} \\
  T^\mathrm{rate} &> 0 \\
  R &\ge 0 \\
  \Delta T_C, \Delta T_P &= 0 \\
  A_\mathrm{lim} &= 0 \\
  K_p &> 0 \\
  D_\mathrm{L} &\le 0 \le D_\mathrm{H}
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
--------|--------|---------|-----------------------------------
`speed` | Input  | Known   | Machine speed deviation
`pelec` | Input  | Known   | Machine electrical power; required
`pref`  | Input  | Unknown | Speed-load reference
`paux`  | Input  | Known   | Auxiliary power input
`pmech` | Output | Known   | Mechanical power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol            | Units  | Description               | Note
------------------|--------|---------------------------|----------------------------------
$P^\mathrm{meas}$ | [p.u.] | Filtered electrical power | State 1 in Fig. 1; component base
$x_\mathrm{I}$    | [p.u.] | Control integrator        | State 2 in Fig. 1; component base
$V$               | [p.u.] | Valve power               | State 3 in Fig. 1; component base
$P_\mathrm{T}$    | [p.u.] | Turbine power             | State 4 in Fig. 1; component base

#### Algebraic

Symbol         | Units  | Description      | Note
---------------|--------|------------------|---------------------------------------
$P_\mathrm{m}$ | [p.u.] | Mechanical power | System base; published through `pmech`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description              | Note
-----------------|--------|--------------------------|---------------------------------
$\omega$         | [p.u.] | Machine speed deviation  | Signal port `speed`
$P_\mathrm{e}$   | [p.u.] | Machine electrical power | Signal port `pelec`; system base
$P^\mathrm{ref}$ | [p.u.] | Speed-load reference     | Signal port `pref`; system base
$P^\mathrm{aux}$ | [p.u.] | Auxiliary power input    | Signal port `paux`; system base

## Model Equations

Functions: [`deadband2`](../../../../CommonMath.md#type-ii-deadband).

```math
\begin{aligned}
  u_p &= K_p\left[k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - R P^\mathrm{meas}\right] - \text{deadband2}(K_p\omega;\, K_p D_\mathrm{L}, K_p D_\mathrm{H})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{P}^\mathrm{meas} + \dfrac{1}{T_\mathrm{pe}}(k_\mathrm{base}P_\mathrm{e} - P^\mathrm{meas}) \\
  0 &= -\dot{x}_\mathrm{I} + \dfrac{u_p}{K_p T_i} \\
  0 &= -\dot{V} + \dfrac{1}{T_1}(u_p + x_\mathrm{I} - V) \\
  0 &= -\dot{P}_\mathrm{T} + \dfrac{1}{T_2}(V - P_\mathrm{T})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{base} P_\mathrm{m} + P_\mathrm{T}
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
  P_\mathrm{e} &\leftarrow \text{machine electrical power} \\
  P^\mathrm{aux} &\leftarrow \text{auxiliary power input or 0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  P_\mathrm{T} &\leftarrow k_\mathrm{base}P_\mathrm{m} \\
  V &\leftarrow P_\mathrm{T} \\
  x_\mathrm{I} &\leftarrow P_\mathrm{T} \\
  P^\mathrm{meas} &\leftarrow k_\mathrm{base}P_\mathrm{e} \\
  u_\omega &\leftarrow \text{deadband2}(K_p\omega;\, K_p D_\mathrm{L}, K_p D_\mathrm{H})
\end{aligned}
```

### Output Initialization

```math
\begin{aligned}
  P^\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}\left[R P^\mathrm{meas} + \dfrac{u_\omega}{K_p}\right] - P^\mathrm{aux}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor    | Units  | Description               | Note
-----------|--------|---------------------------|-----------------------------------
`pmech`    | [p.u.] | Mechanical power output   | $P_\mathrm{m}$ (system base)
`integral` | [p.u.] | Control integrator        | $x_\mathrm{I}$ (component base)
`pmeas`    | [p.u.] | Filtered electrical power | $P^\mathrm{meas}$ (component base)
