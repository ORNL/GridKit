# WT3T

WT3T is the mechanical model of a type 3 wind turbine: a linearized aerodynamic
power and one mass, or a turbine mass and a generator mass on a flexible shaft.

## Notes

- Turbine and generator speeds are absolute per unit, not deviations.
- The power-speed curve of WT3E1 sets the resting value of `speedg`.
- The pitch $\theta_0$ follows from `VW` and `Theta2`. The state file gives the
  initial `theta`.
- `Htfrac` = 0 selects the one-mass model; both speeds are then equal.
- `Damp` acts in the one-mass model only, as in Fig. 1.
- The wind speed is constant; a step on `pm0` represents a change of the
  available power.
- The generator angle ramps while the generator speed differs from its initial
  value; no other equation uses it.
- The rating `mva` is not inherited from the converter.

## Block Diagram

![WT3T drive-train block diagram](../../../../../docs/Figures/PhasorDynamics/WT3T/diagram.png)

Figure 1: WT3T drive-train model. Figure courtesy of the
[PowerWorld WT3T model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20WT3T.htm).

## Model Parameters

Symbol              | Units        | JSON     | Description                               | Typical Value | Note
--------------------|--------------|----------|-------------------------------------------|---------------|---------------------------------
$S^\mathrm{base}$   | [MVA]        | `mva`    | Component power base                      | 100.0         |
$V_W$               | [p.u.]       | `VW`     | Initial wind speed                        | 1.25          | Per unit of the rated wind speed
$H$                 | [s]          | `H`      | Total inertia                             | 4.94          |
$D$                 | [p.u.]       | `Damp`   | Damping factor of the one-mass model      | 0.0           | Power per unit speed deviation
$K_\mathrm{aero}$   | [p.u./deg^2] | `Kaero`  | Aerodynamic gain factor                   | 0.007         |
$\theta_2$          | [deg]        | `Theta2` | Blade pitch at twice the rated wind speed | 21.98         |
$H_t^\mathrm{frac}$ | [p.u.]       | `Htfrac` | Turbine inertia fraction                  | 0.875         | 0 selects one mass
$F_1$               | [Hz]         | `Freq1`  | First shaft torsional resonant frequency  | 1.8           |
$D_\mathrm{shaft}$  | [p.u.]       | `DShaft` | Shaft damping factor                      | 1.5           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  S^\mathrm{base} &> 0 \\
  D, K_\mathrm{aero}, \theta_2, H_t^\mathrm{frac}, F_1, D_\mathrm{shaft} &\ge 0 \\
  V_W &> 0 \\
  H &> 0 \\
  H_t^\mathrm{frac} &< 1 \\
  F_1 &> 0 \quad \text{if } H_t^\mathrm{frac} > 0
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  s_2 &= \begin{cases} 1 & H_t^\mathrm{frac} > 0 \\
  0 & H_t^\mathrm{frac} = 0 \end{cases} \\
  H_t &= \begin{cases} H H_t^\mathrm{frac} & H_t^\mathrm{frac} > 0 \\
  H & H_t^\mathrm{frac} = 0 \end{cases} \\
  H_g &= H - H_t \\
  k_g &= \begin{cases} \dfrac{1}{2H_g} & H_g > 0 \\
  0 & H_g = 0 \end{cases} \\
  \omega_\mathrm{base}K_\mathrm{shaft} &= \dfrac{2H_tH_g(2\pi F_1)^2}{H} \\
  D_1 &= (1 - s_2)D \\
  \theta_0 &= \begin{cases} \dfrac{\theta_2}{0.75}\left(1 - \dfrac{1}{V_W^2}\right) & V_W > 1 \\
  0 & V_W \le 1 \end{cases}
\end{aligned}
```

## Model Ports

Name     | Port   | Init  | Description
---------|--------|-------|----------------------------------------------------
`pelec`  | Input  | Known | Electrical power; required
`theta`  | Input  | Known | Blade pitch angle
`pm0`    | Input  | Known | Mechanical power at the initial pitch
`speedg` | Output | Known | Generator speed output, absolute per unit; required
`speedt` | Output | Known | Turbine speed output, absolute per unit

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description         | Note
----------------|--------|---------------------|---------------------------------------------------------------
$\omega_t$      | [p.u.] | Turbine speed       | 1 plus state 1 in Fig. 1; absolute; published through `speedt`
$T_\mathrm{tw}$ | [p.u.] | Shaft spring torque | State 2 multiplied by $K$ in Fig. 1; component base
$\omega_g$      | [p.u.] | Generator speed     | 1 plus state 3 in Fig. 1; absolute; published through `speedg`
$\delta_g$      | [rad]  | Generator angle     | State 4 in Fig. 1; relative to $\omega_0$

#### Algebraic

Symbol         | Units  | Description      | Note
---------------|--------|------------------|------------
$P_\mathrm{m}$ | [p.u.] | Mechanical power | System base

### External Variables

#### Differential

None.

#### Algebraic

Symbol            | Units  | Description                           | Note
------------------|--------|---------------------------------------|---------------------------------
$P_\mathrm{e}$    | [p.u.] | Electrical power                      | Signal port `pelec`; system base
$\theta$          | [deg]  | Blade pitch angle                     | Signal port `theta`
$P_{\mathrm{m}0}$ | [p.u.] | Mechanical power at the initial pitch | Signal port `pm0`; system base

## Model Equations

```math
\begin{aligned}
  \omega_\mathrm{base} &= 2\pi f_\mathrm{sys} \\
  T_\mathrm{m} &= \dfrac{k_\mathrm{base}P_\mathrm{m}}{\omega_t} \\
  T_\mathrm{e} &= \dfrac{1}{\omega_g}\left[k_\mathrm{base}P_\mathrm{e} + D_1(\omega_g - 1)\right] \\
  T_\mathrm{shaft} &= T_\mathrm{tw} + D_\mathrm{shaft}(\omega_t - \omega_g) \\
  a_t &= \dfrac{1}{2H_t}\left[T_\mathrm{m} - s_2 T_\mathrm{shaft} - (1 - s_2)T_\mathrm{e}\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{\omega}_t + a_t \\
  0 &= -\dot{T}_\mathrm{tw} + \omega_\mathrm{base}K_\mathrm{shaft}(\omega_t - \omega_g) \\
  0 &= -\dot{\omega}_g + k_g(T_\mathrm{shaft} - T_\mathrm{e}) + (1 - s_2)a_t \\
  0 &= -\dot{\delta}_g + \omega_\mathrm{base}(\omega_g - \omega_0)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{base} P_\mathrm{m} + k_\mathrm{base}P_{\mathrm{m}0} - K_\mathrm{aero}\theta(\theta - \theta_0)
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol            | Units  | JSON     | Description                               | Default
------------------|--------|----------|-------------------------------------------|--------
$\omega_g$        | [p.u.] | `speedg` | Generator speed output, absolute per unit |
$\omega_t$        | [p.u.] | `speedt` | Turbine speed output, absolute per unit   |
$P_\mathrm{e}$    | [p.u.] | `pelec`  | Electrical power                          | 0.0
$\theta$          | [deg]  | `theta`  | Blade pitch angle                         | 0.0
$P_{\mathrm{m}0}$ | [p.u.] | `pm0`    | Mechanical power at the initial pitch     | 0.0

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  P_\mathrm{m} &\leftarrow \dfrac{1}{k_\mathrm{base}}\left(k_\mathrm{base}P_{\mathrm{m}0} - K_\mathrm{aero}\theta(\theta - \theta_0)\right) \\
  \omega_0 &\leftarrow \omega_g \\
  \delta_g &\leftarrow 0 \\
  T_\mathrm{e} &\leftarrow \dfrac{1}{\omega_g}\left[k_\mathrm{base}P_\mathrm{e} + D_1(\omega_g - 1)\right] \\
  T_\mathrm{tw} &\leftarrow s_2 T_\mathrm{e}
\end{aligned}
```

## Monitors

Monitor  | Units  | Description         | Note
---------|--------|---------------------|---------------------------------
`speedt` | [p.u.] | Turbine speed       | $\omega_t$ (absolute)
`speedg` | [p.u.] | Generator speed     | $\omega_g$ (absolute)
`twist`  | [p.u.] | Shaft spring torque | $T_\mathrm{tw}$ (component base)
`deltag` | [rad]  | Generator angle     | $\delta_g$
`pmech`  | [p.u.] | Mechanical power    | $P_\mathrm{m}$ (system base)
