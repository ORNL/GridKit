# BBGOV1

BBGOV1 is a European steam turbine-governor model with a speed deadband, a
rate-limited power setpoint, a proportional-integral power controller, a
limited control valve, and a turbine with two reheat stages.

## Notes

- `Switch` selects the power feedback, the electrical power for 0 and the
  turbine inlet power otherwise.
- The power controller integrator is not limited and winds up while the valve
  demand is at a limit.
- PowerWorld lists no parameter names for this model. The names follow the
  labels of Fig. 1 and the validation rules of the page.

## Block Diagram

![BBGOV1 governor block diagram](../../../../../docs/Figures/PhasorDynamics/BBGOV1/diagram.png)

Figure 1: BBGOV1 governor model. Figure courtesy of the
[PowerWorld BBGOV1 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20BBGOV1.htm).

## Model Parameters

Symbol            | Units     | JSON     | Description                             | Typical Value | Note
------------------|-----------|----------|-----------------------------------------|---------------|-------------------------------------------
$S^\mathrm{base}$ | [MVA]     | `mva`    | Component power base                    | 100.0         |
$f_\mathrm{cut}$  | [p.u.]    | `fcut`   | Speed deadband half-width               | 0.0           |
$K_S$             | [p.u.]    | `Ks`     | Speed gain, reciprocal of droop         | 20.0          |
$K_\mathrm{LS}$   | [p.u.]    | `Kls`    | Setpoint rate limiter gain              | 0.1           |
$K_G$             | [p.u./s]  | `Kg`     | Setpoint integrator gain                | 0.02          | Maximum setpoint rate
$K_P$             | [p.u.]    | `Kp`     | Power controller gain                   | 1.0           |
$T_N$             | [s]       | `Tn`     | Power controller integral time constant | 10.0          |
$K_D$             | [p.u.]    | `Kd`     | Valve demand gain                       | 1.0           |
$T_D$             | [s]       | `Td`     | Valve demand time constant              | 0.1           |
$T_4$             | [s]       | `T4`     | Turbine inlet time constant             | 0.3           |
$K_2$             | [p.u.]    | `K2`     | Reheated power fraction                 | 0.7           |
$T_5$             | [s]       | `T5`     | Reheater time constant                  | 8.0           |
$K_3$             | [p.u.]    | `K3`     | Second stage power fraction             | 0.4           |
$T_6$             | [s]       | `T6`     | Second stage time constant              | 0.5           |
$T_1$             | [s]       | `T1`     | Power feedback time constant            | 0.1           |
$S_W$             | [integer] | `Switch` | Power feedback selector                 | 0             | 0: `pelec`, otherwise: turbine inlet power
$P^{\max}$        | [p.u.]    | `Pmax`   | Maximum valve demand                    | 1.0           |
$P^{\min}$        | [p.u.]    | `Pmin`   | Minimum valve demand                    | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_N, T_D, T_4, T_5, T_6, T_1\} \\
  S^\mathrm{base} &> 0 \\
  f_\mathrm{cut}, K_S, K_G &\ge 0 \\
  K_\mathrm{LS} &> 0 \\
  K_P, K_D &> 0 \\
  P^{\min} &< P^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  s_\mathrm{t} &= \begin{cases} 0 & S_W = 0 \\
  1 & S_W \ne 0 \end{cases}
\end{aligned}
```

## Model Ports

Name    | Port   | Init    | Description
--------|--------|---------|----------------------------------
`speed` | Input  | Known   | Machine speed deviation
`pelec` | Input  | Known   | Machine electrical power
`pref`  | Input  | Unknown | Active-power reference
`paux`  | Input  | Known   | Auxiliary power input
`pmech` | Output | Known   | Mechanical power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol            | Units  | Description                 | Note
------------------|--------|-----------------------------|----------------------------------
$x_G$             | [p.u.] | Setpoint integrator         | State 1 in Fig. 1; component base
$P^\mathrm{meas}$ | [p.u.] | Filtered power feedback     | State 2 in Fig. 1; component base
$x_\mathrm{I}$    | [p.u.] | Power controller integrator | State 3 in Fig. 1; component base
$x_D$             | [p.u.] | Valve demand                | State 4 in Fig. 1; component base
$P_4$             | [p.u.] | Turbine inlet power         | State 5 in Fig. 1; component base
$P_5$             | [p.u.] | Reheater power              | State 6 in Fig. 1; component base
$P_6$             | [p.u.] | Second stage power          | State 7 in Fig. 1; component base

#### Algebraic

Symbol         | Units  | Description      | Note
---------------|--------|------------------|---------------------------------------
$P_\mathrm{m}$ | [p.u.] | Mechanical power | System base; published through `pmech`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description              | Note
-----------------|--------|--------------------------|--------------------------------------------------------------
$\omega$         | [p.u.] | Machine speed deviation  | Signal port `speed`
$P_\mathrm{e}$   | [p.u.] | Machine electrical power | Signal port `pelec`; system base; Required when `Switch` is 0
$P^\mathrm{ref}$ | [p.u.] | Active-power reference   | Signal port `pref`; system base
$P^\mathrm{aux}$ | [p.u.] | Auxiliary power input    | Signal port `paux`; system base

## Model Equations

Functions: [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband).

```math
\begin{aligned}
  y_S &= \text{clamp}\left(k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - x_G - \text{deadband2}(K_S\omega;\, -K_S f_\mathrm{cut}, K_S f_\mathrm{cut});\, -K_\mathrm{LS}, K_\mathrm{LS}\right) \\
  e_P &= y_S + x_G - P^\mathrm{meas}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_G + \dfrac{K_G}{K_\mathrm{LS}}y_S \\
  0 &= -\dot{P}^\mathrm{meas} + \dfrac{1}{T_1}\left[(1 - s_\mathrm{t})k_\mathrm{base}P_\mathrm{e} + s_\mathrm{t}P_4 - P^\mathrm{meas}\right] \\
  0 &= -\dot{x}_\mathrm{I} + \dfrac{K_P}{T_N}e_P \\
  0 &= -\dot{x}_D + \dfrac{1}{T_D}\left[K_D(K_P e_P + x_\mathrm{I}) - x_D\right] \\
  0 &= -\dot{P}_4 + \dfrac{1}{T_4}\left[\text{clamp}(x_D;\, P^{\min}, P^{\max}) - P_4\right] \\
  0 &= -\dot{P}_5 + \dfrac{1}{T_5}(K_2 P_4 - P_5) \\
  0 &= -\dot{P}_6 + \dfrac{1}{T_6}(K_3 P_5 - P_6)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{base} P_\mathrm{m} + (1 - K_2)P_4 + (1 - K_3)P_5 + P_6
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  P_\mathrm{m} &\leftarrow \text{mechanical power} \\
  \omega &\leftarrow \text{machine speed deviation or 0} \\
  P_\mathrm{e} &\leftarrow \text{machine electrical power or 0} \\
  P^\mathrm{aux} &\leftarrow \text{auxiliary power input or 0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  P_4 &\leftarrow k_\mathrm{base}P_\mathrm{m} \\
  P_5 &\leftarrow K_2 P_4 \\
  P_6 &\leftarrow K_3 P_5 \\
  x_D &\leftarrow \text{clamp}^{-1}(P_4;\, P^{\min}, P^{\max}) \\
  x_\mathrm{I} &\leftarrow \dfrac{x_D}{K_D} \\
  P^\mathrm{meas} &\leftarrow (1 - s_\mathrm{t})k_\mathrm{base}P_\mathrm{e} + s_\mathrm{t}P_4 \\
  x_G &\leftarrow P^\mathrm{meas} \\
  \omega_\mathrm{db} &\leftarrow \text{deadband2}(K_S\omega;\, -K_S f_\mathrm{cut}, K_S f_\mathrm{cut})
\end{aligned}
```

Initialization rejects $P_4$ outside $(P^{\min}, P^{\max})$.

### Output Initialization

```math
\begin{aligned}
  P^\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}\left[x_G + \omega_\mathrm{db}\right] - P^\mathrm{aux}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor    | Units  | Description             | Note
-----------|--------|-------------------------|-----------------------------------
`pmech`    | [p.u.] | Mechanical power output | $P_\mathrm{m}$ (system base)
`setpoint` | [p.u.] | Setpoint integrator     | $x_G$ (component base)
`valve`    | [p.u.] | Valve demand            | $x_D$ (component base)
`pmeas`    | [p.u.] | Filtered power feedback | $P^\mathrm{meas}$ (component base)
