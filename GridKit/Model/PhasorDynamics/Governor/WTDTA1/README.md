# WTDTA1

WTDTA1 is a wind-turbine drive-train model with a turbine mass and a generator
mass on a flexible shaft, given by the total inertia and the torsional
resonance.

## Notes

- Turbine and generator speeds are absolute per unit, not deviations.
- `Htfrac` = 0 selects a single mass with inertia `H`; both speeds are then
  equal.
- `W0` is a GridKit parameter. The page takes the value from the speed table of
  the active-power controller, 1 without one.
- The generator angle ramps while the generator speed differs from `W0`; no
  other equation uses it.
- The rating `mva` is not inherited from the converter.

## Block Diagram

![WTDTA1 drive-train block diagram](../../../../../docs/Figures/PhasorDynamics/WTDTA1/diagram.png)

Figure 1: WTDTA1 drive-train model. Figure courtesy of the
[PowerWorld WTDTA1 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20WTDTA1.htm).

## Model Parameters

Symbol             | Units  | JSON     | Description                              | Typical Value | Note
-------------------|--------|----------|------------------------------------------|---------------|-----------------------------------------------
$S^\mathrm{base}$  | [MVA]  | `mva`    | Component power base                     | 100.0         |
$H$                | [s]    | `H`      | Total inertia constant                   | 5.1           |
$D$                | [p.u.] | `Damp`   | Damping factor of the generator mass     | 0.0           | Torque per unit speed difference to $\omega_0$
$h_t$              | [p.u.] | `Htfrac` | Turbine inertia fraction                 | 0.88          | 0 selects a single mass
$f_1$              | [Hz]   | `Freq1`  | First shaft torsional resonant frequency | 1.6           |
$D_\mathrm{shaft}$ | [p.u.] | `Dshaft` | Shaft damping factor                     | 1.5           |
$\omega_0$         | [p.u.] | `W0`     | Initial speed                            | 1.0           | Absolute; not in the PowerWorld data

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  S^\mathrm{base} &> 0 \\
  D, h_t, f_1, D_\mathrm{shaft} &\ge 0 \\
  H &> 0 \\
  h_t &< 1 \\
  f_1 &> 0 \quad \text{if } h_t > 0 \\
  \omega_0 &> 0
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  s_2 &= \begin{cases} 1 & h_t > 0 \\
  0 & h_t = 0 \end{cases} \\
  H_t &= (h_t + 1 - s_2)H \\
  H_g &= s_2(1 - h_t)H \\
  K_\mathrm{shaft} &= \dfrac{2H_tH_g(2\pi f_1)^2}{H} \\
  k_g &= \begin{cases} \dfrac{1}{2H_g} & H_g > 0 \\
  0 & H_g = 0 \end{cases} \\
  c_\mathrm{shaft} &= \begin{cases} \dfrac{1}{K_\mathrm{shaft}} & H_g > 0 \\
  0 & H_g = 0 \end{cases}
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

Symbol                  | Units  | Description     | Note
------------------------|--------|-----------------|--------------------------------------------------------
$\omega_t$              | [p.u.] | Turbine speed   | State 1 in Fig. 1; absolute; published through `speedt`
$\theta_\mathrm{shaft}$ | [rad]  | Shaft angle     | State 2 in Fig. 1
$\omega_g$              | [p.u.] | Generator speed | State 3 in Fig. 1; absolute; published through `speedg`
$\delta_g$              | [rad]  | Generator angle | State 4 in Fig. 1; relative to $\omega_0$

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
  T_\mathrm{m} &= \dfrac{k_\mathrm{base}P_\mathrm{m}}{\omega_t} \\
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
  0 &= -\dot{\delta}_g + \omega_\mathrm{base}(\omega_g - \omega_0)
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
