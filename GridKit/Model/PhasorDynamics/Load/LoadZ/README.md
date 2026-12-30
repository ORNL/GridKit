# LoadZ

Static constant-impedance load model. `LoadZ` owns terminal current states and
writes their values to its external residual for the bus to sum.

## Model Parameters

Symbol | Units  | JSON | Description     | Typical Value | Note
-------|--------|------|-----------------|---------------|-----
$R$    | [p.u.] | `R`  | Load resistance |               |
$X$    | [p.u.] | `X`  | Load reactance  |               |

### Parameter Validation

None.

### Model Derived Parameters

```math
\begin{aligned}
G &= \dfrac{R}{R^2 + X^2} \\
B &= -\dfrac{X}{R^2 + X^2}
\end{aligned}
```

## Model Ports

Name   | Port  | Description
-------|-------|---------------------------------------------------------------------------------
`bus`  | Bus   | Connected bus that owns terminal voltage variables and current-balance residuals
`shed` | Input | Optional fraction of the load disconnected

## Model Variables

### Internal Variables

#### Differential

None.

#### Algebraic

Symbol | Units  | Description                           | Note
-------|--------|---------------------------------------|--------------------------------
$I_r$  | [p.u.] | Terminal current, real component      | Added to connected bus residual
$I_i$  | [p.u.] | Terminal current, imaginary component | Added to connected bus residual

### External Variables

#### Differential

None.

#### Algebraic

Symbol               | Units  | Description                           | Note
---------------------|--------|---------------------------------------|----------------------------
$V_r$                | [p.u.] | Terminal voltage, real component      | Owned by connected bus
$V_i$                | [p.u.] | Terminal voltage, imaginary component | Owned by connected bus
$\phi_\mathrm{shed}$ | [-]    | Fraction of the load disconnected     | Optional signal port `shed`

## Model Equations

### Internal Equations

#### Differential

None.

#### Algebraic

```math
\begin{aligned}
0 &= I_r + G V_r - B V_i \\
0 &= I_i + B V_r + G V_i
\end{aligned}
```

### External Equations

```math
\begin{aligned}
I_r^{\mathrm{bus}} &\leftarrow I_r^{\mathrm{bus}} + (1 - \phi_\mathrm{shed}) I_r \\
I_i^{\mathrm{bus}} &\leftarrow I_i^{\mathrm{bus}} + (1 - \phi_\mathrm{shed}) I_i
\end{aligned}
```

## Initialization

### Initial Values

Symbol               | Units     | JSON         | Description                       | Default
---------------------|-----------|--------------|-----------------------------------|--------
$I_r$                | [p.u.]    | `ir`         | Real current into the bus         |
$I_i$                | [p.u.]    | `ii`         | Imaginary current into the bus    |
—                    | [boolean] | `in_service` | Service status                    | `true`
$\phi_\mathrm{shed}$ | [-]       | `shed`       | Fraction of the load disconnected | 0.0

### Internal Initialization

The model computes the terminal currents from the bus voltage and admittance.

```math
\begin{aligned}
I_r &\leftarrow -G V_r + B V_i \\
I_i &\leftarrow -B V_r - G V_i
\end{aligned}
```

The derivative vector entries initialize to zero.

## Monitors

Monitor | Units  | Description                                  | Note
--------|--------|----------------------------------------------|----------------------------------------------
`p`     | [p.u.] | Active power at the connected bus terminal   | Positive for injection into the connected bus
`q`     | [p.u.] | Reactive power at the connected bus terminal | Positive for injection into the connected bus
