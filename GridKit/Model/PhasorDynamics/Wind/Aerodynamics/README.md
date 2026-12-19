# Aerodynamics

Aerodynamics computes wind turbine mechanical power from wind speed, turbine speed, and blade pitch.

## Notes

The [power coefficient](https://pure.manchester.ac.uk/ws/portalfiles/portal/234005953/FULL_TEXT.PDF#page=55)
uses a generic turbine curve. Power tapers to zero over 1 m/s inside each
operating limit. Electrical disconnection and restart are outside this model.

## Model Parameters

Symbol                  | Units   | JSON          | Description                 | Typical Value | Note
------------------------|---------|---------------|-----------------------------|---------------|--------
$R$                     | [m]     | `radius`      | Rotor radius                | Required      |
$\rho$                  | [kg/m³] | `rho`         | Air density                 | 1.225         |
$\Omega^\mathrm{rated}$ | [rad/s] | `omega_rated` | Rated turbine angular speed | Required      |
$N$                     | [-]     | `turbines`    | Number of turbines          | 1             | Integer
$v^\mathrm{in}$         | [m/s]   | `cutin`       | Cut-in wind speed           | 3.0           |
$v^\mathrm{out}$        | [m/s]   | `cutout`      | Cut-out wind speed          | 25.0          |

### Parameter Validation

```math
\begin{aligned}
  R,\rho,\Omega^\mathrm{rated},N,v^\mathrm{in} &> 0 \\
  v^\mathrm{out}-v^\mathrm{in} &\ge 2
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
  A &= N\pi R^2
\end{aligned}
```

## Model Ports

Name        | Port   | Init  | Description
------------|--------|-------|--------------------------------
`windspeed` | Input  | Known | Wind speed
`tspeed`    | Input  | Known | Turbine speed deviation
`pitch`     | Input  | Known | Blade pitch angle
`pmech`     | Output | Known | Mechanical power on system base

## Model Variables

### Internal Variables

#### Differential

None.

#### Algebraic

Symbol         | Units  | Description      | Note
---------------|--------|------------------|------------
$P_\mathrm{m}$ | [p.u.] | Mechanical power | System base

### External Variables

#### Differential

None.

#### Algebraic

Symbol              | Units  | Description             | Note
--------------------|--------|-------------------------|------------------------
$v$                 | [m/s]  | Wind speed              | Signal port `windspeed`
$\omega_\mathrm{t}$ | [p.u.] | Turbine speed deviation | Signal port `tspeed`
$\theta$            | [deg]  | Blade pitch angle       | Signal port `pitch`

## Model Equations

Functions: [`max`](../../../../CommonMath.md#maximum).

```math
\begin{aligned}
  [x]_+ &= \tfrac{1}{2}(x+|x|) \\
  u(x) &= [x]_+-[x-1]_+ \\
  h(x) &= u(x)^2(3-2u(x)) \\
  g(v) &= h(v-v^\mathrm{in})h(v^\mathrm{out}-v) \\
  \beta &= [\theta]_+ \\
  \lambda &= \dfrac{R\Omega^\mathrm{rated}(1+\omega_\mathrm{t})}{\text{max}(v,v^\mathrm{in})} \\
  z &= \dfrac{1}{\text{max}(\lambda+0.08\beta,0.01)}-\dfrac{0.035}{1+\beta^3} \\
  C_\mathrm{p} &= \left[0.5176(116z-0.4\beta-5)e^{-21z}+0.0068\lambda\right]_+ \\
  P_\mathrm{a} &= \dfrac{\rho A v^3 C_\mathrm{p}g(v)}{2S^\mathrm{sys}}
\end{aligned}
```

### Internal Equations

#### Differential

None.

#### Algebraic

```math
\begin{aligned}
  0 &= -P_\mathrm{m}+P_\mathrm{a}
\end{aligned}
```

### External Equations

None.

## Initialization

Require $v,\theta\ge 0$ and $\omega_\mathrm{t}>-1$. For a time-dependent
input, require $v(0)=v$. Check the supplied mechanical power.

```math
\begin{aligned}
  P_\mathrm{m} &= P_\mathrm{a}
\end{aligned}
```

## Monitors

Monitor     | Units  | Description      | Note
------------|--------|------------------|-----------------------------
`windspeed` | [m/s]  | Wind speed       | $v$
`pmech`     | [p.u.] | Mechanical power | $P_\mathrm{m}$ (system base)
