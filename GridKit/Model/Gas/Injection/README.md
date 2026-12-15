# Injection

Positive flow supplies gas and negative flow withdraws gas. Below the
regulated pressure, the model reduces the magnitude of the delivered flow.

## Block Diagram

![Mass-flow signal driving an injection limited by the node pressure](../../../../docs/Figures/Gas/Injection/diagram.png)

Figure 1: Injection model.

## Model Parameters

Symbol           | Units  | JSON   | Description                 | Default Value | Note
-----------------|--------|--------|-----------------------------|---------------|----------------------------
$p^\mathrm{reg}$ | [p.u.] | `Preg` | Regulated delivery pressure | 0.0           | If zero, $m=m^\mathrm{inj}$

### Parameter Validation

```math
p^\mathrm{reg} \in [0, \infty)
```

### Model Derived Parameters

None.

## Model Ports

Name       | Port     | Description
-----------|----------|-------------------------------------------------
`junction` | Gas node | Required gas terminal
`m_inj`    | Input    | Required input of the requested mass flow [p.u.]
`m`        | Output   | Optional output of the delivered mass flow [p.u.]

## Model Variables

### Internal Variables

#### Differential

None.

#### Algebraic

Symbol | Units  | Description         | Note
-------|--------|---------------------|---------------------------
$m$    | [p.u.] | Delivered mass flow | Positive into the node

### External Variables

#### Differential or Algebraic

Symbol | Units  | Description   | Note
-------|--------|---------------|-----
$p$    | [p.u.] | Node pressure |

#### Algebraic

Symbol              | Units  | Description         | Note
--------------------|--------|---------------------|---------------------------
$m^\mathrm{inj}$    | [p.u.] | Requested mass flow | Positive into the node

## Model Equations

Smooth functions: [`min`](../../../CommonMath.md#minimum).

GridKit scales the prescribed nodal flow of
[Gyrya and Zlotnik, Eq. (30)](https://arxiv.org/pdf/1803.00418#page=10)
by the pressure-dependent delivery fraction $h$.

```math
h =
\begin{cases}
  \text{min}(1, p/p^\mathrm{reg}) & p^\mathrm{reg} > 0 \\
  1 & p^\mathrm{reg} = 0
\end{cases}
```

### Internal Equations

#### Differential

None.

#### Algebraic

```math
0 = -m + h m^\mathrm{inj}
```

### Coupling Terms

Terminal   | Mass flow $\Delta m_i$ [p.u.] | Storage coefficient $C_i(p)$ [s]
-----------|-------------------------------|----------------------------------
`junction` | $m$                           | $0$

A gas turbine governor requests fuel with a negative flow on `m_inj`
and reads the delivered flow $m$ from the optional `m` output.

## Initialization

### Initial Values

None.

## Monitors

Monitor | Units  | Description         | Note
--------|--------|---------------------|---------------------------
`m`     | [p.u.] | Delivered mass flow | Positive into the node
