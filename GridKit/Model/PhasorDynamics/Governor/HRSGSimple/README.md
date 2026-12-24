# HRSGSimple

HRSGSimple is a simplified heat recovery steam generator. The steam turbine
power follows a weighted sum of the mechanical powers of up to six source
generators through a limited lag.

## Notes

- The source powers are signals on system base, so the MVA bases of the source
  generators cancel. An unattached source is zero.
- `mva` is the base of `Pmax`.
- The initialization multiplier `Init_Mult` in Fig. 1 matches the initial
  source powers to `pmech`. It is 1 for a consistent case.
- PowerWorld lists no parameter names for this model. The names follow the
  labels of Fig. 1.

## Block Diagram

![HRSGSimple governor block diagram](../../../../../docs/Figures/PhasorDynamics/HRSGSimple/diagram.png)

Figure 1: HRSGSimple governor model. Figure courtesy of the
[PowerWorld HRSGSimple model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20HRSGSimple.htm).

## Model Parameters

Symbol            | Units  | JSON   | Description                    | Typical Value | Note
------------------|--------|--------|--------------------------------|---------------|-----
$S^\mathrm{base}$ | [MVA]  | `mva`  | Component power base           | 100.0         |
$K_1$             | [p.u.] | `K1`   | Gain of source 1               | 0.5           |
$K_2$             | [p.u.] | `K2`   | Gain of source 2               | 0.5           |
$K_3$             | [p.u.] | `K3`   | Gain of source 3               | 0.5           |
$K_4$             | [p.u.] | `K4`   | Gain of source 4               | 0.5           |
$K_5$             | [p.u.] | `K5`   | Gain of source 5               | 0.5           |
$K_6$             | [p.u.] | `K6`   | Gain of source 6               | 0.5           |
$T$               | [s]    | `T`    | Steam generation time constant | 60.0          |
$P^{\max}$        | [p.u.] | `Pmax` | Maximum turbine power          | 1.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T\} \\
  S^\mathrm{base} &> 0 \\
  K_1, K_2, K_3, K_4, K_5, K_6 &\ge 0 \\
  P^{\max} &> 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  K_\mathrm{init} &= \text{initialization multiplier, set by initialization}
\end{aligned}
```

## Model Ports

Name       | Port   | Init  | Description
-----------|--------|-------|---------------------------------------
`psource1` | Input  | Known | Mechanical power of source generator 1
`psource2` | Input  | Known | Mechanical power of source generator 2
`psource3` | Input  | Known | Mechanical power of source generator 3
`psource4` | Input  | Known | Mechanical power of source generator 4
`psource5` | Input  | Known | Mechanical power of source generator 5
`psource6` | Input  | Known | Mechanical power of source generator 6
`pmech`    | Output | Known | Mechanical power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description   | Note
-------|--------|---------------|----------------------------------
$x_P$  | [p.u.] | Turbine power | State 1 in Fig. 1; component base

#### Algebraic

Symbol         | Units  | Description      | Note
---------------|--------|------------------|---------------------------------------
$P_\mathrm{m}$ | [p.u.] | Mechanical power | System base; published through `pmech`

### External Variables

#### Differential

None.

#### Algebraic

Symbol               | Units  | Description                            | Note
---------------------|--------|----------------------------------------|------------------------------------
$P_\mathrm{s}^{(1)}$ | [p.u.] | Mechanical power of source generator 1 | Signal port `psource1`; system base
$P_\mathrm{s}^{(2)}$ | [p.u.] | Mechanical power of source generator 2 | Signal port `psource2`; system base
$P_\mathrm{s}^{(3)}$ | [p.u.] | Mechanical power of source generator 3 | Signal port `psource3`; system base
$P_\mathrm{s}^{(4)}$ | [p.u.] | Mechanical power of source generator 4 | Signal port `psource4`; system base
$P_\mathrm{s}^{(5)}$ | [p.u.] | Mechanical power of source generator 5 | Signal port `psource5`; system base
$P_\mathrm{s}^{(6)}$ | [p.u.] | Mechanical power of source generator 6 | Signal port `psource6`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup).

```math
\begin{aligned}
  P_\Sigma &= k_\mathrm{base}\displaystyle\sum_{k=1}^{6} K_k P_\mathrm{s}^{(k)}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_P + \dfrac{1}{T}\text{antiwindup}(x_P, K_\mathrm{init}P_\Sigma - x_P;\, 0, P^{\max})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{base} P_\mathrm{m} + x_P
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol               | Units  | JSON       | Description                            | Default
---------------------|--------|------------|----------------------------------------|--------
$P_\mathrm{m}$       | [p.u.] | `pmech`    | Mechanical power output                |
$P_\mathrm{s}^{(1)}$ | [p.u.] | `psource1` | Mechanical power of source generator 1 | 0.0
$P_\mathrm{s}^{(2)}$ | [p.u.] | `psource2` | Mechanical power of source generator 2 | 0.0
$P_\mathrm{s}^{(3)}$ | [p.u.] | `psource3` | Mechanical power of source generator 3 | 0.0
$P_\mathrm{s}^{(4)}$ | [p.u.] | `psource4` | Mechanical power of source generator 4 | 0.0
$P_\mathrm{s}^{(5)}$ | [p.u.] | `psource5` | Mechanical power of source generator 5 | 0.0
$P_\mathrm{s}^{(6)}$ | [p.u.] | `psource6` | Mechanical power of source generator 6 | 0.0

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  x_P &\leftarrow k_\mathrm{base}P_\mathrm{m} \\
  P_\Sigma &\leftarrow k_\mathrm{base}\displaystyle\sum_{k=1}^{6} K_k P_\mathrm{s}^{(k)} \\
  K_\mathrm{init} &\leftarrow \dfrac{x_P}{P_\Sigma}
\end{aligned}
```

## Monitors

Monitor      | Units  | Description               | Note
-------------|--------|---------------------------|-----------------------------
`pmech`      | [p.u.] | Mechanical power output   | $P_\mathrm{m}$ (system base)
`multiplier` | [p.u.] | Initialization multiplier |
