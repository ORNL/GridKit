# HYGOV2

HYGOV2 is a hydro turbine-governor model with a proportional-integral speed
signal, permanent and temporary droop, a rate-limited gate integrator, and a
linear penstock. It covers HYGOV2D, which adds a speed deadband.

## Notes

- The integral of speed restores zero speed deviation, so `R` does not share
  load between units in the steady state.
- `dbH` and `dbL` are the HYGOV2D parameters. The smooth deadband is evaluated
  on the system frequency base $f^\mathrm{sys}$.
- The gate limits act on the integrator output, as in Fig. 1, so $x_G$ winds
  up.

## Block Diagram

![HYGOV2 governor block diagram](../../../../../docs/Figures/PhasorDynamics/HYGOV2/diagram.png)

Figure 1: HYGOV2 governor model. Figure courtesy of the
[PowerWorld HYGOV2 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20HYGOV2%20and%20HYGOV2D.htm).

## Model Parameters

Symbol            | Units    | JSON    | Description                     | Typical Value | Note
------------------|----------|---------|---------------------------------|---------------|-------------
$T^\mathrm{rate}$ | [MW]     | `Trate` | Turbine-rating power base       | 100.0         | Required
$K_P$             | [p.u.]   | `Kp`    | Proportional gain               | 2.0           |
$K_I$             | [p.u./s] | `Ki`    | Integral gain                   | 0.02          |
$K_A$             | [p.u./s] | `Ka`    | Governor gain                   | 5.0           |
$T_1$             | [s]      | `T1`    | Governor lead time constant     | 1.0           |
$T_2$             | [s]      | `T2`    | Gate servo lead time constant   | 0.0           |
$T_3$             | [s]      | `T3`    | Governor integral time constant | 1.0           |
$T_4$             | [s]      | `T4`    | Gate servo lag time constant    | 0.05          |
$T_5$             | [s]      | `T5`    | Penstock lead time constant     | 1.0           |
$T_6$             | [s]      | `T6`    | Penstock lag time constant      | 0.5           |
$T_R$             | [s]      | `Tr`    | Temporary droop time constant   | 10.0          |
$R_\mathrm{temp}$ | [p.u.]   | `Rtemp` | Temporary droop                 | 0.5           |
$R$               | [p.u.]   | `R`     | Permanent droop                 | 0.05          |
$V_G^{\max}$      | [p.u./s] | `Vgmax` | Maximum gate velocity           | 0.2           |
$G^{\max}$        | [p.u.]   | `Gmax`  | Maximum gate opening            | 1.0           |
$G^{\min}$        | [p.u.]   | `Gmin`  | Minimum gate opening            | 0.0           |
$P^{\max}$        | [p.u.]   | `Pmax`  | Turbine power at full gate      | 1.0           |
$D_H$             | [p.u.]   | `dbH`   | Upper speed deadband            | 0.0           | HYGOV2D only
$D_L$             | [p.u.]   | `dbL`   | Lower speed deadband            | 0.0           | HYGOV2D only

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_3, T_4, T_6, T_R\} \\
  T^\mathrm{rate} &> 0 \\
  T_1, T_2, T_5 &\ge 0 \\
  K_A &> 0 \\
  V_G^{\max} &> 0 \\
  G^{\min} &< G^{\max} \\
  P^{\max} &> 0 \\
  D_L &\le 0 \le D_H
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
`pref`  | Input  | Unknown | Active-power reference
`paux`  | Input  | Known   | Auxiliary power input
`pmech` | Output | Known   | Mechanical power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol | Units    | Description                     | Note
-------|----------|---------------------------------|----------------------------------
$x_I$  | [p.u.]   | Integral of the speed deviation | State 1 in Fig. 1
$x_A$  | [p.u./s] | Governor integrator state       | State 2 in Fig. 1
$x_V$  | [p.u./s] | Gate servo lead-lag state       | State 3 in Fig. 1
$x_R$  | [p.u.]   | Temporary droop state           | State 4 in Fig. 1; component base
$x_G$  | [p.u.]   | Gate integrator state           | State 5 in Fig. 1; component base
$x_T$  | [p.u.]   | Penstock state                  | State 6 in Fig. 1; component base

#### Algebraic

Symbol         | Units  | Description      | Note
---------------|--------|------------------|---------------------------------------
$g$            | [p.u.] | Gate position    | Component base
$P_\mathrm{m}$ | [p.u.] | Mechanical power | System base; published through `pmech`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description             | Note
-----------------|--------|-------------------------|--------------------------------
$\omega$         | [p.u.] | Machine speed deviation | Signal port `speed`
$P^\mathrm{ref}$ | [p.u.] | Active-power reference  | Signal port `pref`; system base
$P^\mathrm{aux}$ | [p.u.] | Auxiliary power input   | Signal port `paux`; system base

## Model Equations

Functions: [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  \omega_\mathrm{db} &= \dfrac{1}{f^\mathrm{sys}}\text{deadband2}(f^\mathrm{sys}\omega;\, f^\mathrm{sys}D_L, f^\mathrm{sys}D_H) \\
  e &= k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - K_P\omega_\mathrm{db} - x_I - R g - R_\mathrm{temp}(g - x_R) \\
  u_A &= x_A + \dfrac{K_A T_1}{T_3}e
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_I + K_I\omega_\mathrm{db} \\
  0 &= -\dot{x}_A + \dfrac{K_A}{T_3}e \\
  0 &= -\dot{x}_V + \dfrac{1}{T_4}(u_A - x_V) \\
  0 &= -\dot{x}_R + \dfrac{1}{T_R}(g - x_R) \\
  0 &= -\dot{x}_G + \text{clamp}\left(\text{leadlag}(u_A, x_V; T_2, T_4);\, -V_G^{\max}, V_G^{\max}\right) \\
  0 &= -\dot{x}_T + \dfrac{1}{T_6}(g - x_T)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -g + \text{clamp}(x_G;\, G^{\min}, G^{\max}) \\
  0 &= -k_\mathrm{base} P_\mathrm{m} + P^{\max}\,\text{leadlag}(g, x_T; -T_5, T_6)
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
  g &\leftarrow \dfrac{k_\mathrm{base}}{P^{\max}}P_\mathrm{m} \\
  x_G &\leftarrow \text{clamp}^{-1}(g;\, G^{\min}, G^{\max}) \\
  x_T &\leftarrow g \\
  x_R &\leftarrow g \\
  x_I, x_A, x_V &\leftarrow 0 \\
  \omega_\mathrm{db} &\leftarrow \dfrac{1}{f^\mathrm{sys}}\text{deadband2}(f^\mathrm{sys}\omega;\, f^\mathrm{sys}D_L, f^\mathrm{sys}D_H)
\end{aligned}
```

Initialization rejects a nonzero initial $\omega$ unless $K_I = 0$ and $g$
outside $(G^{\min}, G^{\max})$.

### Output Initialization

```math
\begin{aligned}
  P^\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}(K_P\omega_\mathrm{db} + R g) - P^\mathrm{aux}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor | Units  | Description             | Note
--------|--------|-------------------------|-----------------------------
`pmech` | [p.u.] | Mechanical power output | $P_\mathrm{m}$ (system base)
`gate`  | [p.u.] | Gate position           | $g$ (component base)
