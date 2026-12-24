# WNDTRB

WNDTRB is a wind-turbine governor that sets the mechanical power through the
blade pitch from the rotor speed error.

## Notes

- Rotor speed and speed reference are deviations, 0 at synchronous speed.
- The wind power is constant. `Pwo` must be at least the initial mechanical
  power; the initial blade angle takes the difference.
- At $P_\mathrm{m} = P_\mathrm{wo}$ the blade angle is 0 and a speed error
  lowers the power only to second order.

## Block Diagram

![WNDTRB governor block diagram](../../../../../docs/Figures/PhasorDynamics/WNDTRB/diagram.png)

Figure 1: WNDTRB governor model. Figure courtesy of the
[PowerWorld WNDTRB model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20WNDTRB.htm).

## Model Parameters

Symbol            | Units        | JSON    | Description                               | Typical Value | Note
------------------|--------------|---------|-------------------------------------------|---------------|---------
$P^\mathrm{rate}$ | [MW]         | `Trate` | Turbine rating                            | 100.0         | Required
$T_a$             | [s]          | `Ta`    | Actuator time constant                    | 0.1           |
$K_P$             | [deg/s/p.u.] | `Kp`    | Speed regulator gain                      | 100.0         |
$T_1$             | [s]          | `T1`    | Speed regulator numerator time constant   | 5.0           |
$T_2$             | [s]          | `T2`    | Speed regulator denominator time constant | 1.0           |
$R^{\max}$        | [deg/s]      | `BPRmx` | Maximum blade pitch rate                  | 10.0          |
$P_\mathrm{wo}$   | [p.u.]       | `Pwo`   | Initial wind power                        | 1.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_a, T_2\} \\
  P^\mathrm{rate} &> 0 \\
  K_P, T_1 &\ge 0 \\
  R^{\max} &> 0 \\
  P_\mathrm{wo} &> 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{P^\mathrm{rate}}
\end{aligned}
```

## Model Ports

Name    | Port   | Init  | Description
--------|--------|-------|--------------------------------------------------
`speed` | Input  | Known | Rotor speed deviation
`wref`  | Input  | Known | Speed reference, deviation from synchronous speed
`pmech` | Output | Known | Mechanical-power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol     | Units  | Description           | Note
-----------|--------|-----------------------|------------------
$x_R$      | [p.u.] | Speed regulator state | State 1 in Fig. 1
$\theta$   | [deg]  | Blade angle           | State 2 in Fig. 1
$f_\theta$ | [p.u.] | Blade pitch factor    | State 3 in Fig. 1

#### Algebraic

Symbol         | Units  | Description      | Note
---------------|--------|------------------|---------------------------------------
$P_\mathrm{m}$ | [p.u.] | Mechanical power | System base; published through `pmech`

### External Variables

#### Differential

None.

#### Algebraic

Symbol                | Units  | Description                                       | Note
----------------------|--------|---------------------------------------------------|--------------------
$\omega$              | [p.u.] | Rotor speed deviation                             | Signal port `speed`
$\omega_\mathrm{ref}$ | [p.u.] | Speed reference, deviation from synchronous speed | Signal port `wref`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`leadlag`](../../../../CommonMath.md#lead-lag), [`slew`](../../../../CommonMath.md#slew).

```math
\begin{aligned}
  e_\omega &= \omega - \omega_\mathrm{ref} \\
  r_\theta &= \text{slew}\left(K_P\,\text{leadlag}(e_\omega, x_R; T_1, T_2);\, R^{\max}\right)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_R + \dfrac{1}{T_2}(e_\omega - x_R) \\
  0 &= -\dot{\theta} + \text{antiwindup}(\theta, r_\theta;\, 0, 90) \\
  0 &= -\dot{f}_\theta + \dfrac{1}{T_a}\left(\cos\dfrac{\pi\theta}{180} - f_\theta\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{base} P_\mathrm{m} + P_\mathrm{wo}f_\theta
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol                | Units  | JSON    | Description                                       | Default
----------------------|--------|---------|---------------------------------------------------|--------
$P_\mathrm{m}$        | [p.u.] | `pmech` | Mechanical-power output                           |
$\omega$              | [p.u.] | `speed` | Rotor speed deviation                             | 0.0
$\omega_\mathrm{ref}$ | [p.u.] | `wref`  | Speed reference, deviation from synchronous speed | 0.0

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  e_\omega &\leftarrow \omega - \omega_\mathrm{ref} \\
  x_R &\leftarrow e_\omega \\
  f_\theta &\leftarrow \dfrac{k_\mathrm{base}P_\mathrm{m}}{P_\mathrm{wo}} \\
  \theta &\leftarrow \dfrac{180}{\pi}\arccos f_\theta
\end{aligned}
```

## Monitors

Monitor | Units  | Description             | Note
--------|--------|-------------------------|-----------------------------
`pmech` | [p.u.] | Mechanical power output | $P_\mathrm{m}$ (system base)
`theta` | [deg]  | Blade angle             | $\theta$
