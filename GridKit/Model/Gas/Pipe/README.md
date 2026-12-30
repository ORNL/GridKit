# Pipe

The pipe models isothermal gas flow between two nodes using $N$ equal segments.

## Notes

- Each segment contributes half its volume to each end node.
- The pipe uses the isothermal mass and momentum balances and the spatially
  staggered pressures and flows of [Gyrya and Zlotnik, Eqs. (4)–(8)](https://arxiv.org/pdf/1803.00418#page=4).
- The pipe neglects convective acceleration and elevation change.

## Block Diagram

![Pipe segments with mass flows between pressure nodes and terminal flows directed into the end nodes](../../../../docs/Figures/Gas/Pipe/diagram.png)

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

$T_p$ and $T_m$ are the pressure and mass-flow time scales in seconds.

```math
\begin{aligned}
  N &= \left\lceil \dfrac{L}{\Delta x^{\max}} \right\rceil \\
  \Delta x &= \dfrac{L}{N} \\
  A &= \dfrac{\pi}{4} D^2 \\
  \beta &= b_2\, p^\mathrm{sys} \\
  T_p &= \dfrac{A \Delta x\, p^\mathrm{sys}}{a^2 m^\mathrm{sys}} \\
  T_m &= \dfrac{\Delta x\, m^\mathrm{sys}}{A p^\mathrm{sys}} \\
  K_f &= \dfrac{\lambda a^2 m^\mathrm{sys}}{2 D A p^\mathrm{sys}}
\end{aligned}
```

## Model Ports

Name    | Port     | Description
--------|----------|-----------------------------
`node1` | Gas node | Required terminal 1 at $x=0$
`node2` | Gas node | Required terminal 2 at $x=L$

## Model Variables

### Internal Variables

#### Differential

Symbol   | Units  | Description       | Note
---------|--------|-------------------|-------------------------------------------------------------------------
$p_j$    | [p.u.] | Node pressure     | $j \in \lbrace 1,\ldots,N-1 \rbrace$
$m_k$    | [p.u.] | Segment mass flow | $k \in \lbrace 1,\ldots,N \rbrace$, positive from terminal 1 to terminal 2

#### Algebraic

None.

### External Variables

#### Differential or Algebraic

Symbol | Units  | Description         | Note
-------|--------|---------------------|-----
$p_0$  | [p.u.] | Terminal 1 pressure |
$p_N$  | [p.u.] | Terminal 2 pressure |

## Model Equations

Node $j$ lies $j\Delta x$ from terminal 1, and segment $k$ joins nodes $k-1$ and
$k$. Density is per unit on $p^\mathrm{sys}/a^2$. The friction term uses the
mean density $\bar\rho_k$ over the segment's pressure interval, obtained from
the CNGA pressure potential $\Pi'(p)=\rho(p)$ in
[Srinivasan et al., Eqs. (8)–(14)](https://arxiv.org/pdf/2204.00071#page=3).

```math
\begin{aligned}
  \rho(p) &= p (b_1 + \beta p) \\
  \rho'(p) &= b_1 + 2 \beta p \\
  \Pi(p) &= \dfrac{b_1}{2} p^2 + \dfrac{\beta}{3} p^3 \\
  \bar\rho_k &= \dfrac{1}{2} b_1 (p_{k-1} + p_k) + \dfrac{1}{3} \beta (p_{k-1}^2 + p_{k-1} p_k + p_k^2)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot p_j + \dfrac{1}{T_p\, \rho'(p_j)} (m_j - m_{j+1}), && j \in \{1,\ldots,N-1\} \\
  0 &= -\dot m_k + \dfrac{1}{T_m} (p_{k-1} - p_k) - \dfrac{K_f}{\bar\rho_k} m_k |m_k|, && k \in \{1,\ldots,N\}
\end{aligned}
```

#### Algebraic

None.

### Coupling Terms

Each pipe end stores $m^\mathrm{sys} T_p\rho(p)/2$ kg at its
[node pressure](../README.md#pressure-nodes) $p$.

Terminal | Mass flow $\Delta m_i$ [p.u.] | Storage coefficient $C_i(p)$ [s]
---------|-------------------------------|----------------------------------
`node1`  | $-m_1$                        | $\tfrac{1}{2}T_p\rho'(p_0)$
`node2`  | $m_N$                         | $\tfrac{1}{2}T_p\rho'(p_N)$

## Initialization

### Initial Values

None.

### Internal Initialization

Use the initial pressures $p_0$ and $p_N$ of the connected nodes. At zero
derivatives the pressure potential varies linearly and the flow is uniform.

```math
\begin{aligned}
  p_j &\leftarrow \Pi^{-1}\left(\Pi(p_0) + \dfrac{j}{N}\left[\Pi(p_N)-\Pi(p_0)\right]\right) \\
  m_k &\leftarrow \operatorname{sgn}(p_0-p_N)\sqrt{\dfrac{|\Pi(p_0)-\Pi(p_N)|}{N K_f T_m}}
\end{aligned}
```

## Monitors

Terminal outflow is $\Delta m_i$ minus the rate of accumulation in the adjacent half segment.

Monitor    | Units  | Description           | Note
-----------|--------|-----------------------|------------------------------------------------------------------------------------------------------------
`mout1`    | [p.u.] | Outflow at terminal 1 | $-m_1 - \tfrac{1}{2}T_p\rho'(p_0)\dot p_0$
`mout2`    | [p.u.] | Outflow at terminal 2 | $m_N - \tfrac{1}{2}T_p\rho'(p_N)\dot p_N$
`linepack` | [kg]   | Gas mass in the pipe  | $m^\mathrm{sys} T_p \left(\frac{1}{2}(\rho(p_0) + \rho(p_N)) + \sum_{j=1}^{N-1} \rho(p_j)\right)$
