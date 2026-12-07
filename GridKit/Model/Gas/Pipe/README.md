# Pipe

The pipe models isothermal gas flow between two junctions using $N$ equal segments.

## Notes

- Each terminal contributes half a segment of gas storage to its junction.
- Interior nodes balance mass flow like a [Junction](../Junction/README.md), so the pipe equals $N$ one-segment pipes joined by junctions.
- Node pressures and segment mass flows lie on the staggered grid of
  [Gyrya and Zlotnik](https://doi.org/10.1016/j.apm.2018.07.051).
- The pipe neglects convective acceleration and elevation change.

## Block Diagram

![Pipe segments with mass flows between pressure nodes and terminal flows directed into each junction](../../../../docs/Figures/Gas/Pipe/diagram.png)

Figure 1: Pipe model.

## Model Parameters

Symbol            | Units  | JSON     | Description                         | Default Value | Note
------------------|--------|----------|-------------------------------------|---------------|-----
$L$               | [m]    | `L`      | Pipe length                         | -             |
$D$               | [m]    | `D`      | Pipe diameter                       | -             |
$\lambda$         | [-]    | `lambda` | Darcy friction factor               | -             |
$a$               | [m/s]  | `a`      | Reference isothermal speed of sound | -             |
$b_1$             | [-]    | `b1`     | First density coefficient           | 1.0           |
$b_2$             | [1/Pa] | `b2`     | Second density coefficient          | 0.0           |
$\Delta x^{\max}$ | [m]    | `dxmax`  | Maximum segment length              | 1000.0        |

### Parameter Validation

```math
\begin{aligned}
  L, D, \lambda, a, b_1, \Delta x^{\max} &\in (0, \infty) \\
  b_2 &\in [0, \infty)
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
  N &= \left\lceil \dfrac{L}{\Delta x^{\max}} \right\rceil \\
  \Delta x &= \dfrac{L}{N} \\
  A &= \dfrac{\pi}{4} D^2 \\
  \beta &= b_2\, p^\mathrm{sys} \\
  T_p &= \dfrac{A \Delta x\, p^\mathrm{sys}}{a^2 \phi^\mathrm{sys}} \\
  T_\phi &= \dfrac{\Delta x\, \phi^\mathrm{sys}}{A p^\mathrm{sys}} \\
  K_f &= \dfrac{\lambda a^2 \phi^\mathrm{sys}}{2 D A p^\mathrm{sys}}
\end{aligned}
```

## Model Ports

Name        | Port     | Description
------------|----------|-----------------------------
`junction1` | Junction | Required junction 1 terminal
`junction2` | Junction | Required junction 2 terminal

## Model Variables

### Internal Variables

#### Differential

Symbol   | Units  | Description       | Note
---------|--------|-------------------|---------------------------------------------------------------
$p_j$    | [p.u.] | Node pressure     | $j \in \{1,\ldots,N-1\}$
$\phi_k$ | [p.u.] | Segment mass flow | $k \in \{1,\ldots,N\}$, positive from junction 1 to junction 2

#### Algebraic

None.

### External Variables

#### Differential

Symbol | Units  | Description         | Note
-------|--------|---------------------|-----
$p_0$  | [p.u.] | Junction 1 pressure |
$p_N$  | [p.u.] | Junction 2 pressure |

#### Algebraic

None.

## Model Equations

Node $j$ lies $j\Delta x$ from junction 1, and segment $k$ joins nodes $k-1$ and
$k$. Define the density $\rho$ on the base $p^\mathrm{sys} / a^2$, its pressure
derivative $\rho'$ and its mean $\bar\rho_k$ over segment $k$.

```math
\begin{aligned}
  \rho(p) &= p (b_1 + \beta p) \\
  \rho'(p) &= b_1 + 2 \beta p \\
  \bar\rho_k &= \dfrac{1}{2} b_1 (p_{k-1} + p_k) + \dfrac{1}{3} \beta (p_{k-1}^2 + p_{k-1} p_k + p_k^2)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot p_j + \dfrac{1}{T_p\, \rho'(p_j)} (\phi_j - \phi_{j+1}), && j \in \{1,\ldots,N-1\} \\
  0 &= -\dot \phi_k + \dfrac{1}{T_\phi} (p_{k-1} - p_k) - \dfrac{K_f}{\bar\rho_k} \phi_k |\phi_k|, && k \in \{1,\ldots,N\}
\end{aligned}
```

#### Algebraic

None.

### External Equations

```math
\begin{aligned}
  \Delta \phi_1 &+= -\phi_1 \\
  \Delta \phi_2 &+= \phi_N
\end{aligned}
```

## Initialization

### Initial Values

None.

## Monitors

Monitor    | Units  | Description          | Note
-----------|--------|----------------------|------------------------------------------------------------------------------------------------------------
`phi1`     | [p.u.] | Mass flow            | Positive into junction 1
`phi2`     | [p.u.] | Mass flow            | Positive into junction 2
`linepack` | [kg]   | Gas mass in the pipe | $\phi^\mathrm{sys} T_p \left(\frac{1}{2}(\rho(p_0) + \rho(p_N)) + \sum_{j=1}^{N-1} \rho(p_j)\right)$
