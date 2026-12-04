# GasBranch

The GasBranch model represents an isothermal gas pipe between two gas buses,
divided into $N$ equal segments. Terminal mass flows are oriented entering the
adjacent buses.

## Notes

- Each terminal holds half a segment of gas storage, like the split line shunt
  of [Branch](../../Branch/README.md).
- Node pressures and segment mass fluxes lie on the staggered grid of
  [Gyrya and Zlotnik](https://doi.org/10.1016/j.apm.2018.07.051).
- Convective acceleration and elevation change are neglected, as in
  [GasTranSim](https://github.com/kaarthiksundar/GasTranSim.jl).
- [Gas Laws](../README.md#gas-laws) gives $a$, $b_1$, and $b_2$ for common gas
  laws.

## Block Diagram

![GasBranch model block diagram](../../../../../docs/Figures/PhasorDynamics/GasBranch/diagram.png)

Figure 1: GasBranch model.

## Model Parameters

Symbol            | Units  | JSON     | Description                | Typical Value | Note
------------------|--------|----------|----------------------------|---------------|-----
$L$               | [m]    | `L`      | Pipe length                | Required      |
$D$               | [m]    | `D`      | Pipe diameter              | Required      |
$\lambda$         | [-]    | `lambda` | Darcy friction factor      | Required      |
$a$               | [m/s]  | `a`      | Isothermal speed of sound  | Required      |
$b_1$             | [-]    | `b1`     | First density coefficient  | 1.0           |
$b_2$             | [1/Pa] | `b2`     | Second density coefficient | 0.0           |
$\Delta x^{\max}$ | [m]    | `dxmax`  | Maximum segment length     | 1000.0        |

### Parameter Validation

A valid GasBranch parameter set must satisfy the following conditions:

```math
\begin{aligned}
  L, D, \lambda, a, b_1, \Delta x^{\max} &> 0 \\
  b_2 &\ge 0
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
  N &= \left\lceil \dfrac{L}{\Delta x^{\max}} \right\rceil \\
  \Delta x &= \dfrac{L}{N} \\
  A &= \dfrac{\pi}{4} D^2
\end{aligned}
```

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|------------------------
`bus1` | GasBus | Known | Required bus-1 terminal
`bus2` | GasBus | Known | Required bus-2 terminal

## Model Variables

### Internal Variables

#### Differential

Symbol   | Units                                 | Description       | Note
---------|---------------------------------------|-------------------|------------------------------------------------------
$p_j$    | [Pa]                                  | Node pressure     | $j \in \{1,\ldots,N-1\}$
$\phi_k$ | $[\mathrm{kg}\,\mathrm{m}^{-2}\,\mathrm{s}^{-1}]$ | Segment mass flux | $k \in \{1,\ldots,N\}$; positive from bus 1 to bus 2

#### Algebraic

None.

### External Variables

#### Differential

Symbol | Units | Description    | Note
-------|-------|----------------|--------------------
$p_0$  | [Pa]  | Bus-1 pressure | Owned by bus object
$p_N$  | [Pa]  | Bus-2 pressure | Owned by bus object

#### Algebraic

None.

## Model Equations

Node $j$ lies $j\Delta x$ from bus 1, and segment $k$ joins nodes $k-1$ and
$k$. Define the density $\rho$, its pressure derivative $\rho'$, its mean
$\bar\rho_k$ over segment $k$, its integral $\Pi$ over pressure, and the
terminal mass flows $q_1$ and $q_2$:

```math
\begin{aligned}
  \rho(p) &= \dfrac{1}{a^2} p (b_1 + b_2 p) \\
  \rho'(p) &= \dfrac{1}{a^2} (b_1 + 2 b_2 p) \\
  \bar\rho_k &= \dfrac{1}{a^2} \left(\dfrac{1}{2} b_1 (p_{k-1} + p_k) + \dfrac{1}{3} b_2 (p_{k-1}^2 + p_{k-1} p_k + p_k^2)\right) \\
  \Pi(p) &= \dfrac{1}{a^2} \left(\dfrac{1}{2} b_1 p^2 + \dfrac{1}{3} b_2 p^3\right) \\
  q_1 &= -A \phi_1 - \dfrac{1}{2} A \Delta x\, \rho'(p_0) \dot p_0 \\
  q_2 &= A \phi_N - \dfrac{1}{2} A \Delta x\, \rho'(p_N) \dot p_N
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot p_j + \dfrac{1}{\rho'(p_j) \Delta x} (\phi_j - \phi_{j+1}), && j \in \{1,\ldots,N-1\} \\
  0 &= -\dot \phi_k + \dfrac{1}{\Delta x} (p_{k-1} - p_k) - \dfrac{\lambda}{2 D \bar\rho_k} \phi_k |\phi_k|, && k \in \{1,\ldots,N\}
\end{aligned}
```

#### Algebraic

None.

### External Equations

```math
\begin{aligned}
  \Delta q^\mathrm{bus}_1 &+= q_1 \\
  \Delta q^\mathrm{bus}_2 &+= q_2
\end{aligned}
```

## Initialization

### Initial Values

None.

### Internal Initialization

Initialization requires $p_0, p_N > 0$. All internal derivatives initialize to
zero. The internal variables take the steady flow between the terminal
pressures:

```math
\begin{aligned}
  \Delta\Pi &\leftarrow \Pi(p_0) - \Pi(p_N) \\
  \phi_k &\leftarrow \text{sign}(\Delta\Pi) \sqrt{\dfrac{2 D}{\lambda L} |\Delta\Pi|} \\
  p_j &\leftarrow \Pi^{-1}\left(\Pi(p_0) - \dfrac{j}{N} \Delta\Pi\right)
\end{aligned}
```

## Monitors

Monitor    | Units  | Description               | Note
-----------|--------|---------------------------|---------------------------------------------------------------------------
`q1`       | [kg/s] | Terminal mass flow, bus 1 | Oriented entering bus 1
`q2`       | [kg/s] | Terminal mass flow, bus 2 | Oriented entering bus 2
`linepack` | [kg]   | Gas mass in the pipe      | $A \Delta x \left(\frac{1}{2}(\rho(p_0) + \rho(p_N)) + \sum_{j=1}^{N-1} \rho(p_j)\right)$
