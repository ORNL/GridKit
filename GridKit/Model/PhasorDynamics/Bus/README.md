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

Let $\mathcal{D}$ denote the components connected to the bus. At each time $t$,
start with $Y_f = G_f + jB_f = 0$ and apply the fault events in chronological order
using the [CommonMath sigmoid](../../../CommonMath.md#logistic-function).

```math
\begin{aligned}
Y_f &\leftarrow Y_f + \sigma\!\left(\frac{2\ln(9)}{\mu}\frac{t-t_e}{\tau_e}\right)(Y_e-Y_f)
\end{aligned}
```

On application, $Y_e=1/(R_f+jX_f)$ and $\tau_e$ is the 10–90% `rise_time`.
On clearing, $Y_e=0$ and $\tau_e$ is the 90–10% `fall_time`.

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
