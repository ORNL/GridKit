# WTGTB

WTGTB is a wind-turbine drive-train model with a turbine mass and a generator
mass on a flexible shaft. Without an aerodynamic model the mechanical power
follows the electrical power.

## Notes

- Turbine and generator speeds are absolute per unit, not deviations.
- `Hg` = 0 selects a single mass with inertia `Ht`; both speeds are then equal.
- With `pmech` attached the mechanical power is that signal, otherwise the
  filtered electrical power.
- With WTGTRQA, `W0` is the lookup-table speed at the initial electrical power.
- The generator angle ramps while the generator speed differs from `W0`; no
  other equation uses it.
- The rating `MWCap` is not inherited from the converter.

## Block Diagram

![WTGTB drive-train block diagram](../../../../../docs/Figures/PhasorDynamics/WTGTB/diagram.png)

Figure 1: WTGTB drive-train model. Figure courtesy of the
[PowerWorld WTGTB model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20WTGT_B.htm).

## Model Parameters

Symbol             | Units    | JSON     | Description                                       | Typical Value | Note
-------------------|----------|----------|---------------------------------------------------|---------------|-----------------------------------------------
$H_t$              | [s]      | `Ht`     | Turbine inertia                                   | 4.5           |
$H_g$              | [s]      | `Hg`     | Generator inertia                                 | 0.6           | 0 selects a single mass
$D_\mathrm{shaft}$ | [p.u.]   | `DShaft` | Shaft damping coefficient                         | 1.5           |
$K_\mathrm{shaft}$ | [p.u./s] | `KShaft` | Shaft spring constant                             | 100.0         | Torque per integrated speed difference
$S^\mathrm{base}$  | [MVA]    | `MWCap`  | Component power base                              | 100.0         |
$\omega_0$         | [p.u.]   | `W0`     | Initial speed                                     | 1.0           | Absolute
$T_p$              | [s]      | `Tp`     | Time constant from electrical to mechanical power | 10.0          | Used without the signal `pmech`
$D$                | [p.u.]   | `Damp`   | Damping coefficient of the generator mass         | 0.0           | Torque per unit speed difference to $\omega_0$

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_p\} \\
  S^\mathrm{base} &> 0 \\
  H_g, D_\mathrm{shaft}, K_\mathrm{shaft}, D &\ge 0 \\
  H_t &> 0 \\
  K_\mathrm{shaft} &> 0 \quad \text{if } H_g > 0 \\
  \omega_0 &> 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  s_2 &= \begin{cases} 1 & H_g > 0 \\
  0 & H_g = 0 \end{cases} \\
  k_g &= \begin{cases} \dfrac{1}{2H_g} & H_g > 0 \\
  0 & H_g = 0 \end{cases} \\
  c_\mathrm{shaft} &= \begin{cases} \dfrac{1}{K_\mathrm{shaft}} & H_g > 0 \\
  0 & H_g = 0 \end{cases} \\
  s_\mathrm{m} &= \begin{cases} 1 & \text{signal \texttt{pmech} attached} \\ 0 & \text{otherwise} \end{cases}
\end{aligned}
```

## Model Ports

Name     | Port   | Init  | Description
---------|--------|-------|------------------------------------------
`pmech`  | Input  | Known | Mechanical power
`pelec`  | Input  | Known | Electrical power; required
`speedt` | Output | Known | Turbine speed output, absolute per unit
`speedg` | Output | Known | Generator speed output, absolute per unit

## Model Variables

### Internal Variables

#### Differential

Symbol                  | Units  | Description               | Note
------------------------|--------|---------------------------|--------------------------------------------------------
$\omega_t$              | [p.u.] | Turbine speed             | State 1 in Fig. 1; absolute; published through `speedt`
$\theta_\mathrm{shaft}$ | [rad]  | Shaft angle               | State 2 in Fig. 1
$\omega_g$              | [p.u.] | Generator speed           | State 3 in Fig. 1; absolute; published through `speedg`
$\delta_g$              | [rad]  | Generator angle           | State 4 in Fig. 1; relative to $\omega_0$
$P_\mathrm{f}$          | [p.u.] | Filtered electrical power | State 5 in Fig. 1; component base

#### Algebraic

None.

### External Variables

#### Differential

None.

#### Algebraic

Symbol         | Units  | Description      | Note
---------------|--------|------------------|---------------------------------
$P_\mathrm{m}$ | [p.u.] | Mechanical power | Signal port `pmech`; system base
$P_\mathrm{e}$ | [p.u.] | Electrical power | Signal port `pelec`; system base

## Model Equations

```math
\begin{aligned}
  \omega_\mathrm{base} &= 2\pi f_\mathrm{sys} \\
  P_\mathrm{d} &= s_\mathrm{m}k_\mathrm{base}P_\mathrm{m} + (1 - s_\mathrm{m})P_\mathrm{f} \\
  T_\mathrm{m} &= \dfrac{P_\mathrm{d}}{\omega_t} \\
  T_\mathrm{e} &= \dfrac{k_\mathrm{base}P_\mathrm{e}}{\omega_g} + D(\omega_g - \omega_0) \\
  T_\mathrm{shaft} &= \dfrac{K_\mathrm{shaft}}{\omega_\mathrm{base}}\theta_\mathrm{shaft} + D_\mathrm{shaft}(\omega_t - \omega_g) \\
  a_t &= \dfrac{1}{2H_t}\left[T_\mathrm{m} - s_2 T_\mathrm{shaft} - (1 - s_2)T_\mathrm{e}\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{\omega}_t + a_t \\
  0 &= -\dot{\theta}_\mathrm{shaft} + \omega_\mathrm{base}(\omega_t - \omega_g) \\
  0 &= -\dot{\omega}_g + k_g(T_\mathrm{shaft} - T_\mathrm{e}) + (1 - s_2)a_t \\
  0 &= -\dot{\delta}_g + \omega_\mathrm{base}(\omega_g - \omega_0) \\
  0 &= -\dot{P}_\mathrm{f} + \dfrac{1}{T_p}(k_\mathrm{base}P_\mathrm{e} - P_\mathrm{f})
\end{aligned}
```

#### Algebraic

None.

### External Equations

None.

## Initialization

### Initial Values

Symbol         | Units  | JSON     | Description                               | Default
---------------|--------|----------|-------------------------------------------|--------
$\omega_t$     | [p.u.] | `speedt` | Turbine speed output, absolute per unit   |
$\omega_g$     | [p.u.] | `speedg` | Generator speed output, absolute per unit |
$P_\mathrm{e}$ | [p.u.] | `pelec`  | Electrical power                          | 0.0
$P_\mathrm{m}$ | [p.u.] | `pmech`  | Mechanical power                          | 0.0

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  P_\mathrm{f} &\leftarrow k_\mathrm{base}P_\mathrm{e} \\
  \theta_\mathrm{shaft} &\leftarrow \omega_\mathrm{base}c_\mathrm{shaft}\dfrac{k_\mathrm{base}P_\mathrm{e}}{\omega_g} \\
  \delta_g &\leftarrow 0
\end{aligned}
```

## Monitors

Monitor  | Units  | Description     | Note
---------|--------|-----------------|------------------------
`speedt` | [p.u.] | Turbine speed   | $\omega_t$ (absolute)
`speedg` | [p.u.] | Generator speed | $\omega_g$ (absolute)
`twist`  | [rad]  | Shaft angle     | $\theta_\mathrm{shaft}$
`deltag` | [rad]  | Generator angle | $\delta_g$
