# TPSH

TPSH is the turbine-governor model of a ternary pumped storage hydro unit, a
turbine and a pump on one shaft with a shared penstock. The turbine gate has a
governor with temporary droop, the pump gate follows its power order.

## Notes

- The distribution coefficient and the gate velocity change with the operating
  mode and are the inputs `kd` and `velm`. `kd` is 0 when generating, 1 when
  pumping, and above 1 in hydraulic short circuit.
- The specification gives a `velm` of 0.04 p.u./s from generating to pumping,
  0.0333 p.u./s from pumping to hydraulic short circuit, and 0.0167 p.u./s from
  hydraulic short circuit to generating.
- `pref` is the power order of the whole unit. Only its magnitude counts, `kd`
  sets the direction.
- The pump flow is negative when pumping, so `Tw22` is negative. The parameter
  table of the specification exchanges the descriptions of `Tw11` and `Tw22`.
  The signs here follow its equations.
- Both power orders are converted to gate positions with the turbine equation at
  rest, which leaves an idle gate at its no-load opening. Fig. 1 omits this.
- The smooth deadband is evaluated on the system frequency base
  $f^\mathrm{sys}$.

## Block Diagram

![TPSH governor block diagram](../../../../../docs/Figures/PhasorDynamics/TPSH/diagram.png)

Figure 1: TPSH governor model. Figure courtesy of the
[WECC TPSH model specification](https://www.wecc.org/sites/default/files/documents/meeting/2025/17%20-%20TanJ%20-%20PSH%20Specification%20Approval%20Item_September%202025.pdf).

## Model Parameters

Symbol            | Units  | JSON    | Description                                                 | Typical Value | Note
------------------|--------|---------|-------------------------------------------------------------|---------------|-----------------
$T^\mathrm{rate}$ | [MW]   | `Trate` | Turbine-rating power base                                   | 100.0         |
$T_\mathrm{g}$    | [s]    | `Tg`    | Gate servo time constant                                    | 0.5           | Turbine and pump
$T_{w11}$         | [s]    | `Tw11`  | Water time constant of the turbine penstock                 | 1.17          | Positive
$T_{w12}$         | [s]    | `Tw12`  | Water time constant of the shared penstock, turbine to pump | 0.0           | Zero or negative
$T_{w22}$         | [s]    | `Tw22`  | Water time constant of the pump penstock                    | -1.17         | Negative
$T_{w21}$         | [s]    | `Tw21`  | Water time constant of the shared penstock, pump to turbine | 0.0           | Zero or positive
$A_\mathrm{t}$    | [p.u.] | `At`    | Turbine gain                                                | 1.48          |
$D_\mathrm{turb}$ | [p.u.] | `Dturb` | Turbine damping coefficient                                 | 0.3           |
$q_\mathrm{NL}$   | [p.u.] | `qNL`   | No-load flow at nominal head                                | 0.1           |
$H_\mathrm{dam}$  | [p.u.] | `H0`    | Head available at the dam                                   | 1.0           |
$R_\mathrm{perm}$ | [p.u.] | `R`     | Permanent droop                                             | 0.04          |
$R_\mathrm{temp}$ | [p.u.] | `r`     | Temporary droop                                             | 0.31          |
$T_\mathrm{f}$    | [s]    | `Tf`    | Governor error filter time constant                         | 0.05          |
$T_\mathrm{r}$    | [s]    | `Tr`    | Temporary-droop reset time constant                         | 6.88          |
$G^{\max}$        | [p.u.] | `Gmax`  | Maximum gate opening                                        | 1.0           |
$G^{\min}$        | [p.u.] | `Gmin`  | Minimum gate opening                                        | 0.0           |
$D_\omega$        | [p.u.] | `db1`   | Type 1 speed deadband threshold                             | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{g}, T_\mathrm{f}, T_\mathrm{r}\} \\
  T^\mathrm{rate} &> 0 \\
  T_{w11} &> 0 \\
  T_{w22} &< 0 \\
  T_{w12} &\le 0 \le T_{w21} \\
  T_{w11}T_{w22} - T_{w12}T_{w21} &< 0 \\
  A_\mathrm{t}, H_\mathrm{dam}, R_\mathrm{perm}, R_\mathrm{temp} &> 0 \\
  D_\mathrm{turb}, q_\mathrm{NL}, D_\omega &\ge 0 \\
  0 \le G^{\min} &< G^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{T^\mathrm{rate}} \\
  \Delta_w &= T_{w11}T_{w22} - T_{w12}T_{w21}
\end{aligned}
```

## Model Ports

Name    | Port   | Init  | Description
--------|--------|-------|----------------------------------
`speed` | Input  | Known | Machine speed deviation
`pref`  | Input  | Known | Power order of the unit
`kd`    | Input  | Known | Distribution coefficient
`velm`  | Input  | Known | Maximum gate velocity
`pmech` | Output | Known | Mechanical power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol         | Units  | Description                   | Note
---------------|--------|-------------------------------|--------------------------------------
$x_\mathrm{f}$ | [p.u.] | Governor error filter output  |
$c$            | [p.u.] | Desired turbine gate position |
$g_\mathrm{t}$ | [p.u.] | Turbine gate position         |
$g_\mathrm{p}$ | [p.u.] | Pump gate position            |
$q_\mathrm{t}$ | [p.u.] | Turbine flow                  | Component base
$q_\mathrm{p}$ | [p.u.] | Pump flow                     | Negative when pumping; component base

#### Algebraic

Symbol         | Units  | Description  | Note
---------------|--------|--------------|-----
$H_\mathrm{t}$ | [p.u.] | Turbine head |
$H_\mathrm{p}$ | [p.u.] | Pump head    |

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units    | Description              | Note
-----------------|----------|--------------------------|------------------------------------------------------------
$\omega$         | [p.u.]   | Machine speed deviation  | Signal port `speed`
$P^\mathrm{ref}$ | [p.u.]   | Power order of the unit  | Signal port `pref`; system base; $P_\mathrm{gen}$ in Fig. 1
$K_d$            | [-]      | Distribution coefficient | Signal port `kd`
$V_\mathrm{elm}$ | [p.u./s] | Maximum gate velocity    | Signal port `velm`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`deadband1`](../../../../CommonMath.md#type-i-deadband).

```math
\begin{aligned}
  \omega_\mathrm{db} &= \dfrac{1}{f^\mathrm{sys}}\text{deadband1}(f^\mathrm{sys}\omega;\, -f^\mathrm{sys}D_\omega, f^\mathrm{sys}D_\omega) \\
  G_\mathrm{t}^\mathrm{ref} &= \dfrac{1}{\sqrt{H_\mathrm{dam}}}\left(\dfrac{k_\mathrm{base}}{A_\mathrm{t}H_\mathrm{dam}}|1 - K_d|\,|P^\mathrm{ref}| + q_\mathrm{NL}\right) \\
  G_\mathrm{p}^\mathrm{ref} &= \dfrac{1}{\sqrt{H_\mathrm{dam}}}\left(\dfrac{k_\mathrm{base}}{A_\mathrm{t}H_\mathrm{dam}}K_d|P^\mathrm{ref}| + q_\mathrm{NL}\right) \\
  e_f &= R_\mathrm{perm}(G_\mathrm{t}^\mathrm{ref} - c) - \omega_\mathrm{db} \\
  f_c &= \dfrac{1}{R_\mathrm{temp}}\left[\dfrac{1}{T_\mathrm{r}}x_\mathrm{f} + \dfrac{1}{T_\mathrm{f}}(e_f - x_\mathrm{f})\right] \\
  P_\mathrm{mt} &= A_\mathrm{t}H_\mathrm{t}(q_\mathrm{t} - q_\mathrm{NL}) - D_\mathrm{turb}\omega g_\mathrm{t} \\
  P_\mathrm{mp} &= A_\mathrm{t}H_\mathrm{p}(q_\mathrm{p} + q_\mathrm{NL}) - D_\mathrm{turb}\omega g_\mathrm{p}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_\mathrm{f} + \dfrac{1}{T_\mathrm{f}}(e_f - x_\mathrm{f}) \\
  0 &= -\dot{c} + \text{antiwindup}\left(c, \text{clamp}(f_c;\, -V_\mathrm{elm}, V_\mathrm{elm});\, G^{\min}, G^{\max}\right) \\
  0 &= -\dot{g}_\mathrm{t} + \dfrac{1}{T_\mathrm{g}}(c - g_\mathrm{t}) \\
  0 &= -\dot{g}_\mathrm{p} + \text{antiwindup}\left(g_\mathrm{p}, \text{clamp}\left(\dfrac{1}{T_\mathrm{g}}(G_\mathrm{p}^\mathrm{ref} - g_\mathrm{p});\, -V_\mathrm{elm}, V_\mathrm{elm}\right);\, G^{\min}, G^{\max}\right) \\
  0 &= -\dot{q}_\mathrm{t} + \dfrac{1}{\Delta_w}\left[T_{w22}(H_\mathrm{dam} - H_\mathrm{t}) - T_{w12}(H_\mathrm{dam} - H_\mathrm{p})\right] \\
  0 &= -\dot{q}_\mathrm{p} + \dfrac{1}{\Delta_w}\left[T_{w11}(H_\mathrm{dam} - H_\mathrm{p}) - T_{w21}(H_\mathrm{dam} - H_\mathrm{t})\right]
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -q_\mathrm{t}^2 + H_\mathrm{t} g_\mathrm{t}^2 \\
  0 &= -q_\mathrm{p}^2 + H_\mathrm{p} g_\mathrm{p}^2
\end{aligned}
```

### External Equations

```math
P_\mathrm{m} = \dfrac{1}{k_\mathrm{base}}(P_\mathrm{mt} + P_\mathrm{mp})
```

## Initialization

### Initial Values

Symbol           | Units    | JSON    | Description              | Default
-----------------|----------|---------|--------------------------|--------
$P_\mathrm{m}$   | [p.u.]   | `pmech` | Mechanical power output  |
$\omega$         | [p.u.]   | `speed` | Machine speed deviation  | 0.0
$P^\mathrm{ref}$ | [p.u.]   | `pref`  | Power order of the unit  | 0.0
$K_d$            | [-]      | `kd`    | Distribution coefficient | 0.0
$V_\mathrm{elm}$ | [p.u./s] | `velm`  | Maximum gate velocity    | 0.05

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  c &\leftarrow \min\left(\max\left(G_\mathrm{t}^\mathrm{ref} - \dfrac{1}{R_\mathrm{perm}}\omega_\mathrm{db}, G^{\min}\right), G^{\max}\right) \\
  x_\mathrm{f} &\leftarrow R_\mathrm{perm}(G_\mathrm{t}^\mathrm{ref} - c) - \omega_\mathrm{db} \\
  g_\mathrm{t} &\leftarrow c \\
  g_\mathrm{p} &\leftarrow \min\left(\max\left(G_\mathrm{p}^\mathrm{ref}, G^{\min}\right), G^{\max}\right) \\
  H_\mathrm{t}, H_\mathrm{p} &\leftarrow H_\mathrm{dam} \\
  q_\mathrm{t} &\leftarrow \sqrt{H_\mathrm{dam}}\,g_\mathrm{t} \\
  q_\mathrm{p} &\leftarrow -\sqrt{H_\mathrm{dam}}\,g_\mathrm{p}
\end{aligned}
```

A gate outside its limits starts at the nearest limit.

## Monitors

Monitor       | Units  | Description                   | Note
--------------|--------|-------------------------------|---------------------------------
`pmech`       | [p.u.] | Mechanical power output       | $P_\mathrm{m}$ (system base)
`pmech_t`     | [p.u.] | Turbine mechanical power      | $P_\mathrm{mt}$ (component base)
`pmech_p`     | [p.u.] | Pump mechanical power         | $P_\mathrm{mp}$ (component base)
`desiredgate` | [p.u.] | Desired turbine gate position | $c$
`gate_t`      | [p.u.] | Turbine gate position         | $g_\mathrm{t}$
`gate_p`      | [p.u.] | Pump gate position            | $g_\mathrm{p}$
`flow_t`      | [p.u.] | Turbine flow                  | $q_\mathrm{t}$ (component base)
`flow_p`      | [p.u.] | Pump flow                     | $q_\mathrm{p}$ (component base)
`head_t`      | [p.u.] | Turbine head                  | $H_\mathrm{t}$
`head_p`      | [p.u.] | Pump head                     | $H_\mathrm{p}$
