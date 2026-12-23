# Bus

A bus owns the terminal voltage components $V_r$ and $V_i$ and the
current-balance residuals. Each connected device adds its current injection
after the bus sets the residuals to the fault current, zero for an unfaulted bus.

## Notes

Current entering the bus has positive sign, and current exiting the bus has
negative sign.

## Block Diagram

![](../../../../docs/Figures/bus_variables.jpg)

Figure 1: Bus-variable diagram. This should be updated to represent current
balance instead of power balance.

## Model Parameters

Symbol            | Units | JSON | Description         | Typical Value | Note
------------------|-------|------|---------------------|---------------|-------
$V_\mathrm{base}$ | [kV]  | `kv` | Nominal bus voltage |               | Unused

### Parameter Validation

None.

### Model Derived Parameters

None.

## Model Ports

None.

## Model Variables

### Internal Variables

#### Differential

None.

#### Algebraic

Symbol | Units  | Description                      | Note
-------|--------|----------------------------------|-----
$V_r$  | [p.u.] | Bus voltage, real component      |
$V_i$  | [p.u.] | Bus voltage, imaginary component |

### External Variables

#### Differential

None.

#### Algebraic

None.

## Model Equations

### Internal Equations

#### Differential

None.

#### Algebraic

Let $\mathcal{D}$ denote the components connected to the bus. Fault events
$k = 1, \dots, N$ in time order move the fault admittance $Y_f = G_f + jB_f$ with the
[CommonMath sigmoid](../../../CommonMath.md#logistic-function) $\sigma$.

```math
\begin{aligned}
Y_0 &= 0 \\
Y_k &= Y_{k-1} + \sigma\left(\dfrac{2\ln 9}{\mu}\dfrac{t-t_k}{\tau_k}\right)\left(Y_{e,k}-Y_{k-1}\right) \\
Y_f &= Y_N
\end{aligned}
```

An applied fault has $Y_{e,k} = 1/(R_f + jX_f)$ and the 10-90% rise time $\tau_k$.
A cleared fault has $Y_{e,k} = 0$ and the 90-10% fall time $\tau_k$.

```math
\begin{aligned}
0 &= -(G_f V_r - B_f V_i) + \sum_{d \in \mathcal{D}} I_{r,d} \\
0 &= -(B_f V_r + G_f V_i) + \sum_{d \in \mathcal{D}} I_{i,d}
\end{aligned}
```

### External Equations

None.

## Initialization

### Internal Initialization

Bus initializes its algebraic voltage variables as

```math
\begin{aligned}
V_r &\leftarrow \text{bus voltage, real component} \\
V_i &\leftarrow \text{bus voltage, imaginary component}
\end{aligned}
```

The derivative vector entries initialize to zero.

## Monitors

Monitor | Units  | Description                     | Note
--------|--------|---------------------------------|-----
`Vr`    | [p.u.] | Bus voltage, real component      |
`Vi`    | [p.u.] | Bus voltage, imaginary component |
`Vm`    | [p.u.] | Bus voltage magnitude            | $\sqrt{V_r^2+V_i^2}$
`Va`    | [rad]  | Bus voltage angle                | $\operatorname{atan2}(V_i,V_r)$
