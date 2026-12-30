# LoadZIP

Static ZIP load model with constant impedance, constant current, and constant
power fractions. `LoadZIP` owns current states and writes their values
to its external residual for the bus to sum.

## Model Parameters

Symbol     | Units | JSON     | Description                    | Typical Value | Note
-----------|-------|----------|--------------------------------|---------------|-----
$\alpha_I$ | [-]   | `alphaI` | Constant current load fraction | 0.0           |
$\alpha_P$ | [-]   | `alphaP` | Constant power load fraction   | 0.0           |

### Parameter Validation

None.

### Model Derived Parameters

$V_\mathrm{nom}$ is the initial voltage magnitude of the respective bus.

```math
\begin{aligned}
G &= -\dfrac{1}{V_\mathrm{nom}^2}(V_r I_r + V_i I_i) \\
B &= \dfrac{1}{V_\mathrm{nom}^2}(V_i I_r - V_r I_i) \\
\alpha_Z &= 1 - \alpha_I - \alpha_P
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

Let $V = \sqrt{V_r^2 + V_i^2}$.

### Internal Equations

#### Differential

None.

#### Algebraic

```math
\begin{aligned}
0 &= I_r + (G V_r - B V_i)
\left[
\alpha_Z
+ \alpha_I \dfrac{V_\mathrm{nom}}{V}
+ \alpha_P \dfrac{V_\mathrm{nom}^2}{V^2}
\right] \\
0 &= I_i + (G V_i + B V_r)
\left[
\alpha_Z
+ \alpha_I \dfrac{V_\mathrm{nom}}{V}
+ \alpha_P \dfrac{V_\mathrm{nom}^2}{V^2}
\right]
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
$I_r$                | [p.u.]    | `ir`         | Real current into the bus         | 0.0
$I_i$                | [p.u.]    | `ii`         | Imaginary current into the bus    | 0.0
—                    | [boolean] | `in_service` | Service status                    | `true`
$\phi_\mathrm{shed}$ | [-]       | `shed`       | Fraction of the load disconnected | 0.0

### Internal Initialization

Set $I_r$ and $I_i$ to `ir` and `ii` and both derivatives to zero.

## Monitors

Monitor | Units  | Description                                  | Note
--------|--------|----------------------------------------------|----------------------------------------------
`ir`    | [p.u.] | Terminal current, real component             | Added to connected bus residual
`ii`    | [p.u.] | Terminal current, imaginary component        | Added to connected bus residual
`im`    | [p.u.] | Terminal current magnitude                   |
`p`     | [p.u.] | Active power at the connected bus terminal   | Positive for injection into the connected bus
`q`     | [p.u.] | Reactive power at the connected bus terminal | Positive for injection into the connected bus
