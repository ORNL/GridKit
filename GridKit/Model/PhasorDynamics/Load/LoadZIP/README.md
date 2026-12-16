# LoadZIP

Static ZIP load model with constant impedance, constant current, and constant
power fractions. `LoadZIP` adds the terminal current directly to the bus residual.

## Model Parameters

Symbol           | Units  | JSON     | Description                     | Typical Value | Note
-----------------|--------|----------|---------------------------------|---------------|-----
$\alpha_I$       | [-]    | `alphaI` | Constant current load fraction  | 0.0           |
$\alpha_P$       | [-]    | `alphaP` | Constant power load fraction    | 0.0           |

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

Name  | Port | Init  | Description
------|------|-------|------------
`bus` | Bus  | Known | Connected bus that owns terminal voltage variables and current-balance residuals

## Model Variables

### Internal Variables

#### Differential

None.

#### Algebraic

None.

### External Variables

#### Differential

None.

#### Algebraic

Symbol | Units  | Description                              | Note
-------|--------|------------------------------------------|------
$V_r$  | [p.u.] | Terminal voltage, real component         | Owned by connected bus
$V_i$  | [p.u.] | Terminal voltage, imaginary component    | Owned by connected bus

## Model Equations

Let $V = \sqrt{V_r^2 + V_i^2}$. For a pure impedance load, $k = 1$ even at $V = 0$.

### Internal Equations

#### Differential

None.

#### Algebraic

None.

### External Equations

```math
\begin{aligned}
k &:= \alpha_Z + \alpha_I \dfrac{V_\mathrm{nom}}{V} + \alpha_P \dfrac{V_\mathrm{nom}^2}{V^2} \\
I_r &:= -(G V_r - B V_i) k \\
I_i &:= -(G V_i + B V_r) k \\
I_r^{\mathrm{bus}} &\leftarrow I_r^{\mathrm{bus}} + I_r \\
I_i^{\mathrm{bus}} &\leftarrow I_i^{\mathrm{bus}} + I_i
\end{aligned}
```

## Initialization

The state values `ir` and `ii` set the terminal current on system base at
$V_\mathrm{nom}$ and default to zero.

## Monitors

Monitor | Units  | Description                                  | Note
--------|--------|----------------------------------------------|------
`ir` | [p.u.] | Terminal current, real component             | Added to connected bus residual
`ii` | [p.u.] | Terminal current, imaginary component        | Added to connected bus residual
`im` | [p.u.] | Terminal current magnitude                   |
`p`  | [p.u.] | Active power at the connected bus terminal   | Positive for injection into the connected bus
`q`  | [p.u.] | Reactive power at the connected bus terminal | Positive for injection into the connected bus
