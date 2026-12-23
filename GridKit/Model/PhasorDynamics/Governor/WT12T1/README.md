# WT12T1

WT12T1 is the drive-train model of type 1 and type 2 wind turbines with a
turbine mass and a generator mass on a flexible shaft.

## Notes

- Turbine and generator speeds are deviations, 0 at synchronous speed.
- The electrical torque equals `pelec` in per unit because the stator of the
  induction generator is lossless.
- The mechanical power enters as a torque, as in Fig. 1.
- `Htfrac` = 0 selects a single mass with inertia `H`; both speeds are then
  equal.
- Initialization follows WT2G1, which sets the initial generator speed through
  `speedg`.
- The generator angle ramps while the generator speed differs from its initial
  value; no other equation uses it.
- The rating `mva` is not inherited from the generator.

## Block Diagram

![WT12T1 drive-train block diagram](../../../../../docs/Figures/PhasorDynamics/WT12T1/diagram.png)

Figure 1: WT12T1 drive-train model. Figure courtesy of the
[PowerWorld WT12T1 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20WT12T1.htm).

## Model Parameters

Symbol             | Units  | JSON     | Description                              | Typical Value | Note
-------------------|--------|----------|------------------------------------------|---------------|---------------------------------
$S^\mathrm{base}$  | [MVA]  | `mva`    | Component power base                     | 100.0         |
$H$                | [s]    | `H`      | Total inertia constant                   | 5.3           |
$D$                | [p.u.] | `Damp`   | Damping factor of the generator mass     | 0.0           | Torque per unit speed deviation
$h_t$              | [-]    | `Htfrac` | Turbine inertia fraction                 | 0.92          | 0 selects a single mass
$f_1$              | [Hz]   | `Freq1`  | First shaft torsional resonant frequency | 5.0           |
$D_\mathrm{shaft}$ | [p.u.] | `DShaft` | Shaft damping factor                     | 1.0           | Torque per unit speed difference

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  S^\mathrm{base} &> 0 \\
  D, h_t, D_\mathrm{shaft} &\ge 0 \\
  H &> 0 \\
  h_t &< 1 \\
  f_1 &> 0
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  s_2 &= \begin{cases} 1 & h_t > 0 \\
  0 & h_t = 0 \end{cases} \\
  H_t &= (h_t + 1 - s_2)H \\
  H_g &= (1 - h_t)H \\
  K_\mathrm{s} &= \dfrac{2H_tH_g(2\pi f_1)^2}{H}
\end{aligned}
```

## Model Ports

Name     | Port   | Init    | Description
---------|--------|---------|---------------------------
`pmech`  | Input  | Unknown | Mechanical power
`pelec`  | Input  | Known   | Electrical power; required
`speedt` | Output | Known   | Turbine speed deviation
`speedg` | Output | Known   | Generator speed deviation

## Model Variables

### Internal Variables

#### Differential

Symbol                  | Units  | Description               | Note
------------------------|--------|---------------------------|------------------------------------------------------------------------------------
$\omega_t$              | [p.u.] | Turbine speed deviation   | State 1 in Fig. 1; published through `speedt`
$\theta_\mathrm{shaft}$ | [rad]  | Shaft angle               | State 2 in Fig. 1 divided by $K_\mathrm{shaft} = K_\mathrm{s}/\omega_\mathrm{base}$
$\omega_g$              | [p.u.] | Generator speed deviation | State 3 in Fig. 1; published through `speedg`
$\delta_g$              | [rad]  | Generator angle deviation | State 4 in Fig. 1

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
  T_\mathrm{shaft} &= \dfrac{K_\mathrm{s}}{\omega_\mathrm{base}}\theta_\mathrm{shaft} + D_\mathrm{shaft}(\omega_t - \omega_g) \\
  T_\mathrm{load} &= k_\mathrm{base}P_\mathrm{e} + D\omega_g \\
  a_t &= \dfrac{1}{2H_t}\left[k_\mathrm{base}P_\mathrm{m} - s_2 T_\mathrm{shaft} - (1 - s_2)T_\mathrm{load}\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{\omega}_t + a_t \\
  0 &= -\dot{\theta}_\mathrm{shaft} + \omega_\mathrm{base}(\omega_t - \omega_g) \\
  0 &= -\dot{\omega}_g + \dfrac{s_2}{2H_g}(T_\mathrm{shaft} - T_\mathrm{load}) + (1 - s_2)a_t \\
  0 &= -\dot{\delta}_g + \omega_\mathrm{base}(\omega_g - s_\mathrm{init})
\end{aligned}
```

#### Algebraic

None.

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  \omega_g &\leftarrow \text{generator speed deviation} \\
  P_\mathrm{e} &\leftarrow \text{electrical power}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  s_\mathrm{init} &\leftarrow \omega_g \\
  \omega_t &\leftarrow \omega_g \\
  T_\mathrm{load} &\leftarrow k_\mathrm{base}P_\mathrm{e} + D\omega_g \\
  \theta_\mathrm{shaft} &\leftarrow \dfrac{s_2\omega_\mathrm{base}}{K_\mathrm{s}}T_\mathrm{load} \\
  \delta_g &\leftarrow 0
\end{aligned}
```

### Output Initialization

```math
\begin{aligned}
  P_\mathrm{m} &\leftarrow \dfrac{1}{k_\mathrm{base}}T_\mathrm{load}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor  | Units  | Description               | Note
---------|--------|---------------------------|------------------------
`speedt` | [p.u.] | Turbine speed deviation   | $\omega_t$
`speedg` | [p.u.] | Generator speed deviation | $\omega_g$
`twist`  | [rad]  | Shaft angle               | $\theta_\mathrm{shaft}$
`deltag` | [rad]  | Generator angle deviation | $\delta_g$
