# WTGTB

WTGTB emulates the Type 4 drivetrain using filtered electrical power.

## Block Diagram

[WECC WTGT_B, Figure 10](https://www.wecc.org/sites/default/files/documents/products/2024/Memo_RES_Modeling_Updates_021623_Rev27b.pdf#page=24)

## Model Parameters

Symbol             | Units    | JSON     | Description                                     | Typical Value | Note
-------------------|----------|----------|-------------------------------------------------|---------------|-----
$S^\mathrm{base}$  | [MVA]    | `mva`    | Turbine power base                              | Required      |
$H_\mathrm{t}$     | [s]      | `Ht`     | Turbine inertia constant                        | Required      |
$H_\mathrm{g}$     | [s]      | `Hg`     | Generator inertia constant                      | Required      |
$D_\mathrm{shaft}$ | [p.u.]   | `Dshaft` | Shaft damping coefficient                       | Required      |
$K_\mathrm{shaft}$ | [p.u./s] | `Kshaft` | Shaft stiffness per integrated speed difference | Required      |
$T_\mathrm{p}$     | [s]      | `Tp`     | Electrical-power filter time constant           | Required      |

### Parameter Validation

```math
\begin{aligned}
  S^\mathrm{base},H_\mathrm{t},H_\mathrm{g},K_\mathrm{shaft},T_\mathrm{p} &> 0 \\
  D_\mathrm{shaft} &\ge 0
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  \omega_\mathrm{base} &= 2\pi f_\mathrm{base} \\
  K_\delta &= \dfrac{K_\mathrm{shaft}}{\omega_\mathrm{base}}
\end{aligned}
```

## Model Ports

Name     | Port   | Init  | Description
---------|--------|-------|--------------------------------
`pe`     | Input  | Known | Electrical power on system base
`tspeed` | Output | Known | Turbine speed deviation
`speed`  | Output | Known | Generator speed deviation

## Model Variables

### Internal Variables

#### Differential

Symbol                  | Units  | Description               | Note
------------------------|--------|---------------------------|------------
$P_\mathrm{m}$          | [p.u.] | Filtered electrical power | System base
$\omega_\mathrm{t}$     | [p.u.] | Turbine speed deviation   |
$\delta_\mathrm{shaft}$ | [rad]  | Shaft twist               |
$\omega$                | [p.u.] | Generator speed deviation |

#### Algebraic

Symbol             | Units  | Description              | Note
-------------------|--------|--------------------------|---------------
$T_\mathrm{shaft}$ | [p.u.] | Transmitted shaft torque | Component base

### External Variables

#### Differential

None.

#### Algebraic

Symbol         | Units  | Description      | Note
---------------|--------|------------------|-------------------------------
$P_\mathrm{e}$ | [p.u.] | Electrical power | Signal port `pe` (system base)

## Model Equations

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{P}_\mathrm{m} + \dfrac{P_\mathrm{e}-P_\mathrm{m}}{T_\mathrm{p}} \\
  0 &= -\dot{\omega}_\mathrm{t}
       + \dfrac{1}{2H_\mathrm{t}}\left(\dfrac{k_\mathrm{base}P_\mathrm{m}}{1+\omega_\mathrm{t}}-T_\mathrm{shaft}\right) \\
  0 &= -\dot{\delta}_\mathrm{shaft} + \omega_\mathrm{base}(\omega_\mathrm{t}-\omega) \\
  0 &= -\dot{\omega}
       + \dfrac{1}{2H_\mathrm{g}}\left(T_\mathrm{shaft}-\dfrac{k_\mathrm{base}P_\mathrm{e}}{1+\omega}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -T_\mathrm{shaft}+K_\delta\delta_\mathrm{shaft}+D_\mathrm{shaft}(\omega_\mathrm{t}-\omega)
\end{aligned}
```

### External Equations

None.

## Initialization

The supplied speeds must satisfy $\omega_\mathrm{t}=\omega>-1$.
Initialize the filter and shaft at zero derivatives.

```math
\begin{aligned}
  P_\mathrm{m} &\leftarrow P_\mathrm{e} \\
  T_\mathrm{shaft} &\leftarrow \dfrac{k_\mathrm{base}P_\mathrm{e}}{1+\omega} \\
  \delta_\mathrm{shaft} &\leftarrow \dfrac{T_\mathrm{shaft}}{K_\delta}
\end{aligned}
```

## Monitors

Monitor      | Units  | Description               | Note
-------------|--------|---------------------------|-----------------------------
`tspeed`     | [p.u.] | Turbine speed deviation   | $\omega_\mathrm{t}$
`speed`      | [p.u.] | Generator speed deviation | $\omega$
`shaftangle` | [rad]  | Shaft twist               | $\delta_\mathrm{shaft}$
`pmech`      | [p.u.] | Filtered electrical power | $P_\mathrm{m}$ (system base)
