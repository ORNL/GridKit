# Bus

A bus owns the terminal voltage components $V_r$ and $V_i$ and the
current-balance residuals. The bus sets the residuals to the fault current
before connected devices add their current injections.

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

A connected `fault` input requires a finite, nonzero impedance $R_f + jX_f$
in per unit. Set it with `setFaultImpedance(R, X)` before allocation.

### Model Derived Parameters

The fault admittance is $G_f + jB_f = 1/(R_f + jX_f)$ when a fault
impedance is configured and zero otherwise.

## Model Ports

Name    | Port  | Init  | Description
--------|-------|-------|---------------------------------
`fault` | Input | Known | Fault admittance multiplier $u_f$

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

Symbol | Units | Description                    | Note
-------|-------|--------------------------------|-----
$u_f$  | [-]   | Fault signal from port `fault` | Defaults to zero

## Model Equations

### Internal Equations

#### Differential

None.

#### Algebraic

Let $\mathcal{D}$ denote the components connected to the bus. The input $u_f$
scales the fault admittance.

```math
\begin{aligned}
0 &= -u_f (G_f V_r - B_f V_i) + \sum_{d \in \mathcal{D}} I_{r,d} \\
0 &= -u_f (B_f V_r + G_f V_i) + \sum_{d \in \mathcal{D}} I_{i,d}
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol | Units  | JSON | Description           | Default
-------|--------|------|-----------------------|--------
$V_r$  | [p.u.] | `Vr` | Real bus voltage      | 1.0
$V_i$  | [p.u.] | `Vi` | Imaginary bus voltage | 0.0

### Input Initialization

The connected source supplies $u_f$. With no connection, $u_f$ defaults
to zero. `setFault(true, R, X)` sets it to one and `clearFault()` resets
it to zero. Both calls reject a connected input.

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
