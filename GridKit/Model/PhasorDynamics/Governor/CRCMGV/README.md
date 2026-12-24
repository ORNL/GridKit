# CRCMGV

CRCMGV is a cross-compound turbine-governor model. One droop governor and
reheat turbine drives the high-pressure machine and another the low-pressure
machine; both follow the high-pressure speed.

## Notes

- The bus is the terminal bus of the high-pressure machine. Its voltage scales
  the damping between the two shafts.
- The parameters of each shaft are on the base of its machine, `mva` and
  `mvalp`.
- PowerWorld lists no parameter names for this model. The names follow the
  labels of Fig. 1 and the validation rules of the page. The rules also name
  `T2HP` and `T2LP`, for which Fig. 1 has no block; they are omitted.

## Block Diagram

![CRCMGV governor block diagram](../../../../../docs/Figures/PhasorDynamics/CRCMGV/diagram.png)

Figure 1: CRCMGV governor model. Figure courtesy of the
[PowerWorld CRCMGV model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20CRCMGV.htm).

## Model Parameters

Symbol                     | Units  | JSON     | Description                                        | Typical Value | Note
---------------------------|--------|----------|----------------------------------------------------|---------------|------------------
$S^\mathrm{base}$          | [MVA]  | `mva`    | High-pressure power base                           | 100.0         |
$S^\mathrm{LP}$            | [MVA]  | `mvalp`  | Low-pressure power base                            | 0.0           | 0: equal to `mva`
$P^{\max,\mathrm{HP}}$     | [p.u.] | `PmaxHP` | High-pressure maximum power                        | 1.0           |
$R^\mathrm{HP}$            | [p.u.] | `RHP`    | High-pressure droop                                | 0.05          |
$T_1^\mathrm{HP}$          | [s]    | `T1HP`   | High-pressure governor time constant               | 0.2           |
$F^\mathrm{HP}$            | [p.u.] | `FHP`    | High-pressure power fraction ahead of the reheater | 0.3           |
$T_3^\mathrm{HP}$          | [s]    | `T3HP`   | High-pressure servo time constant                  | 0.1           |
$T_4^\mathrm{HP}$          | [s]    | `T4HP`   | High-pressure steam chest time constant            | 0.3           |
$T_5^\mathrm{HP}$          | [s]    | `T5HP`   | High-pressure reheater time constant               | 8.0           |
$D_\mathrm{H}^\mathrm{HP}$ | [p.u.] | `DHHP`   | High-pressure damping factor                       | 0.0           |
$P^{\max,\mathrm{LP}}$     | [p.u.] | `PmaxLP` | Low-pressure maximum power                         | 1.0           |
$R^\mathrm{LP}$            | [p.u.] | `RLP`    | Low-pressure droop                                 | 0.05          |
$T_1^\mathrm{LP}$          | [s]    | `T1LP`   | Low-pressure governor time constant                | 0.2           |
$F^\mathrm{LP}$            | [p.u.] | `FLP`    | Low-pressure power fraction ahead of the reheater  | 0.3           |
$T_3^\mathrm{LP}$          | [s]    | `T3LP`   | Low-pressure servo time constant                   | 0.1           |
$T_4^\mathrm{LP}$          | [s]    | `T4LP`   | Low-pressure steam chest time constant             | 0.3           |
$T_5^\mathrm{LP}$          | [s]    | `T5LP`   | Low-pressure reheater time constant                | 8.0           |
$D_\mathrm{H}^\mathrm{LP}$ | [p.u.] | `DHLP`   | Low-pressure damping factor                        | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_1^\mathrm{HP}, T_3^\mathrm{HP}, T_4^\mathrm{HP}, T_5^\mathrm{HP}, T_1^\mathrm{LP}, T_3^\mathrm{LP}, T_4^\mathrm{LP}, T_5^\mathrm{LP}\} \\
  S^\mathrm{base} &> 0 \\
  S^\mathrm{LP}, F^\mathrm{HP}, F^\mathrm{LP} &\ge 0 \\
  R^\mathrm{HP}, R^\mathrm{LP} &> 0 \\
  P^{\max,\mathrm{HP}}, P^{\max,\mathrm{LP}} &> 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  k_\mathrm{LP} &= \begin{cases} \dfrac{S^\mathrm{base}}{S^\mathrm{LP}} & S^\mathrm{LP} > 0 \\
  1 & S^\mathrm{LP} = 0 \end{cases}
\end{aligned}
```

## Model Ports

Name      | Port   | Init    | Description
----------|--------|---------|------------------------------------------------
`bus`     | Bus    | Known   | Terminal bus voltage
`speed`   | Input  | Known   | High-pressure machine speed deviation
`speedlp` | Input  | Known   | Low-pressure machine speed deviation
`pref`    | Input  | Unknown | High-pressure power reference
`preflp`  | Input  | Unknown | Low-pressure power reference
`pmech`   | Output | Known   | High-pressure mechanical power output; required
`pmechlp` | Output | Known   | Low-pressure mechanical power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol                     | Units  | Description                          | Note
---------------------------|--------|--------------------------------------|-------------------------------------
$x_\omega^\mathrm{HP}$     | [p.u.] | High-pressure droop signal           | State 1 in Fig. 1; component base
$P_3^\mathrm{HP}$          | [p.u.] | High-pressure servo output           | State 2 in Fig. 1; component base
$P_4^\mathrm{HP}$          | [p.u.] | High-pressure steam chest power      | State 3 in Fig. 1; component base
$x_\mathrm{T}^\mathrm{HP}$ | [p.u.] | High-pressure turbine lead-lag state | State 4 in Fig. 1; component base
$x_\omega^\mathrm{LP}$     | [p.u.] | Low-pressure droop signal            | State 5 in Fig. 1; low-pressure base
$P_3^\mathrm{LP}$          | [p.u.] | Low-pressure servo output            | State 6 in Fig. 1; low-pressure base
$P_4^\mathrm{LP}$          | [p.u.] | Low-pressure steam chest power       | State 7 in Fig. 1; low-pressure base
$x_\mathrm{T}^\mathrm{LP}$ | [p.u.] | Low-pressure turbine lead-lag state  | State 8 in Fig. 1; low-pressure base

#### Algebraic

Symbol                     | Units  | Description                    | Note
---------------------------|--------|--------------------------------|-----------------------------------------
$P_\mathrm{m}^\mathrm{HP}$ | [p.u.] | High-pressure mechanical power | System base; published through `pmech`
$P_\mathrm{m}^\mathrm{LP}$ | [p.u.] | Low-pressure mechanical power  | System base; published through `pmechlp`

### External Variables

#### Differential

None.

#### Algebraic

Symbol               | Units  | Description                           | Note
---------------------|--------|---------------------------------------|-----------------------------------------------------------------
$V_r$                | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$                | [p.u.] | Terminal voltage, imaginary component | Bus input
$\omega^\mathrm{HP}$ | [p.u.] | High-pressure machine speed deviation | Signal port `speed`
$\omega^\mathrm{LP}$ | [p.u.] | Low-pressure machine speed deviation  | Signal port `speedlp`; Required when `DHHP` or `DHLP` is nonzero
$P^\mathrm{ref,HP}$  | [p.u.] | High-pressure power reference         | Signal port `pref`; system base
$P^\mathrm{ref,LP}$  | [p.u.] | Low-pressure power reference          | Signal port `preflp`; system base

## Model Equations

Functions: [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  \delta_\omega &= E_C^2(\omega^\mathrm{HP} - \omega^\mathrm{LP})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_\omega^\mathrm{HP} + \dfrac{1}{T_1^\mathrm{HP}}\left[\dfrac{\omega^\mathrm{HP}}{R^\mathrm{HP}} - x_\omega^\mathrm{HP}\right] \\
  0 &= -\dot{P}_3^\mathrm{HP} + \dfrac{1}{T_3^\mathrm{HP}}\left[\text{clamp}(k_\mathrm{base}P^\mathrm{ref,HP} - x_\omega^\mathrm{HP};\, 0, P^{\max,\mathrm{HP}}) - P_3^\mathrm{HP}\right] \\
  0 &= -\dot{P}_4^\mathrm{HP} + \dfrac{1}{T_4^\mathrm{HP}}(P_3^\mathrm{HP} - P_4^\mathrm{HP}) \\
  0 &= -\dot{x}_\mathrm{T}^\mathrm{HP} + \dfrac{1}{T_5^\mathrm{HP}}(P_4^\mathrm{HP} - x_\mathrm{T}^\mathrm{HP}) \\
  0 &= -\dot{x}_\omega^\mathrm{LP} + \dfrac{1}{T_1^\mathrm{LP}}\left[\dfrac{\omega^\mathrm{HP}}{R^\mathrm{LP}} - x_\omega^\mathrm{LP}\right] \\
  0 &= -\dot{P}_3^\mathrm{LP} + \dfrac{1}{T_3^\mathrm{LP}}\left[\text{clamp}(k_\mathrm{LP}k_\mathrm{base}P^\mathrm{ref,LP} - x_\omega^\mathrm{LP};\, 0, P^{\max,\mathrm{LP}}) - P_3^\mathrm{LP}\right] \\
  0 &= -\dot{P}_4^\mathrm{LP} + \dfrac{1}{T_4^\mathrm{LP}}(P_3^\mathrm{LP} - P_4^\mathrm{LP}) \\
  0 &= -\dot{x}_\mathrm{T}^\mathrm{LP} + \dfrac{1}{T_5^\mathrm{LP}}(P_4^\mathrm{LP} - x_\mathrm{T}^\mathrm{LP})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{base} P_\mathrm{m}^\mathrm{HP} + \text{leadlag}(P_4^\mathrm{HP}, x_\mathrm{T}^\mathrm{HP}; F^\mathrm{HP}T_5^\mathrm{HP}, T_5^\mathrm{HP}) - D_\mathrm{H}^\mathrm{HP}\delta_\omega \\
  0 &= -k_\mathrm{base} P_\mathrm{m}^\mathrm{LP} + \dfrac{1}{k_\mathrm{LP}}\left[\text{leadlag}(P_4^\mathrm{LP}, x_\mathrm{T}^\mathrm{LP}; F^\mathrm{LP}T_5^\mathrm{LP}, T_5^\mathrm{LP}) + D_\mathrm{H}^\mathrm{LP}\delta_\omega\right]
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  V_r, V_i &\leftarrow \text{terminal bus voltage} \\
  P_\mathrm{m}^\mathrm{HP} &\leftarrow \text{high-pressure mechanical power} \\
  P_\mathrm{m}^\mathrm{LP} &\leftarrow \text{low-pressure mechanical power} \\
  \omega^\mathrm{HP} &\leftarrow \text{high-pressure machine speed deviation or 0} \\
  \omega^\mathrm{LP} &\leftarrow \text{low-pressure machine speed deviation or 0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  \delta_\omega &\leftarrow E_C^2(\omega^\mathrm{HP} - \omega^\mathrm{LP}) \\
  x_\mathrm{T}^\mathrm{HP} &\leftarrow k_\mathrm{base}P_\mathrm{m}^\mathrm{HP} + D_\mathrm{H}^\mathrm{HP}\delta_\omega \\
  P_4^\mathrm{HP} &\leftarrow x_\mathrm{T}^\mathrm{HP} \\
  P_3^\mathrm{HP} &\leftarrow x_\mathrm{T}^\mathrm{HP} \\
  x_\omega^\mathrm{HP} &\leftarrow \dfrac{\omega^\mathrm{HP}}{R^\mathrm{HP}} \\
  x_\mathrm{T}^\mathrm{LP} &\leftarrow k_\mathrm{LP}k_\mathrm{base}P_\mathrm{m}^\mathrm{LP} - D_\mathrm{H}^\mathrm{LP}\delta_\omega \\
  P_4^\mathrm{LP} &\leftarrow x_\mathrm{T}^\mathrm{LP} \\
  P_3^\mathrm{LP} &\leftarrow x_\mathrm{T}^\mathrm{LP} \\
  x_\omega^\mathrm{LP} &\leftarrow \dfrac{\omega^\mathrm{HP}}{R^\mathrm{LP}}
\end{aligned}
```

Initialization rejects $x_\mathrm{T}^\mathrm{HP}$ outside $(0,
P^{\max,\mathrm{HP}})$ and $x_\mathrm{T}^\mathrm{LP}$ outside $(0,
P^{\max,\mathrm{LP}})$.

### Output Initialization

```math
\begin{aligned}
  P^\mathrm{ref,HP} &\leftarrow \dfrac{1}{k_\mathrm{base}}\left[\text{clamp}^{-1}(P_3^\mathrm{HP};\, 0, P^{\max,\mathrm{HP}}) + x_\omega^\mathrm{HP}\right] \\
  P^\mathrm{ref,LP} &\leftarrow \dfrac{1}{k_\mathrm{LP}k_\mathrm{base}}\left[\text{clamp}^{-1}(P_3^\mathrm{LP};\, 0, P^{\max,\mathrm{LP}}) + x_\omega^\mathrm{LP}\right]
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor   | Units  | Description                           | Note
----------|--------|---------------------------------------|-----------------------------------------
`pmech`   | [p.u.] | High-pressure mechanical power output | $P_\mathrm{m}^\mathrm{HP}$ (system base)
`pmechlp` | [p.u.] | Low-pressure mechanical power output  | $P_\mathrm{m}^\mathrm{LP}$ (system base)
