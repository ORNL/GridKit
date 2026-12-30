# IEEEG3D

IEEEG3D is the IEEEG3 hydro speed-governor model with a speed deadband. It has a
rate-limited gate servo, permanent and transient droop, and a linear turbine
and penstock.

## Notes

- With `dbH` and `dbL` at zero the model equals IEEEG3.
- The smooth deadband is evaluated on the system frequency base
  $f^\mathrm{sys}$.
- The smooth antiwindup lets $v$ creep past its limits, so the gate integrator
  takes it through a clamp.

## Block Diagram

![IEEEG3D governor block diagram](../../../../../docs/Figures/PhasorDynamics/IEEEG3D/diagram.png)

Figure 1: IEEEG3D governor model. Figure courtesy of the
[PowerWorld IEEEG3D model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20IEEEG3_PTI%20and%20IEEEG3D.htm).

## Model Parameters

Symbol            | Units    | JSON    | Description                        | Typical Value | Note
------------------|----------|---------|------------------------------------|---------------|---------
$T^\mathrm{rate}$ | [MW]     | `Trate` | Turbine-rating power base          | 100.0         | Required
$T_G$             | [s]      | `Tg`    | Gate servo time constant           | 0.2           |
$T_P$             | [s]      | `Tp`    | Pilot servo valve time constant    | 0.04          |
$U_O$             | [p.u./s] | `Uo`    | Maximum valve opening velocity     | 0.1           |
$U_C$             | [p.u./s] | `Uc`    | Maximum valve closing velocity     | -0.1          | Negative
$P^{\max}$        | [p.u.]   | `Pmax`  | Maximum gate opening               | 1.0           |
$P^{\min}$        | [p.u.]   | `Pmin`  | Minimum gate opening               | 0.0           |
$R_\mathrm{perm}$ | [p.u.]   | `Rperm` | Permanent droop                    | 0.05          |
$R_\mathrm{temp}$ | [p.u.]   | `Rtemp` | Temporary droop                    | 0.3           |
$T_R$             | [s]      | `Tr`    | Dashpot time constant              | 5.0           |
$T_W$             | [s]      | `Tw`    | Water inertia time constant        | 1.0           |
$a_{11}$          | [p.u.]   | `A11`   | Turbine flow coefficient of head   | 0.5           |
$a_{13}$          | [p.u.]   | `A13`   | Turbine flow coefficient of gate   | 1.0           |
$a_{21}$          | [p.u.]   | `A21`   | Turbine torque coefficient of head | 1.5           |
$a_{23}$          | [p.u.]   | `A23`   | Turbine torque coefficient of gate | 1.0           |
$D_H$             | [p.u.]   | `dbH`   | Upper speed deadband               | 0.0           |
$D_L$             | [p.u.]   | `dbL`   | Lower speed deadband               | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_G, T_P, T_R, T_W\} \\
  T^\mathrm{rate} &> 0 \\
  U_C &< 0 < U_O \\
  P^{\min} &< P^{\max} \\
  a_{11}, a_{23} &> 0 \\
  D_L &\le 0 \le D_H
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{T^\mathrm{rate}} \\
  T_\mathrm{lead} &= \left(a_{11} - \dfrac{a_{13}a_{21}}{a_{23}}\right)T_W \\
  T_\mathrm{lag} &= a_{11}T_W
\end{aligned}
```

## Model Ports

Name    | Port   | Init  | Description
--------|--------|-------|----------------------------------
`speed` | Input  | Known | Machine speed deviation
`pref`  | Input  | Known | Active-power reference
`paux`  | Input  | Known | Auxiliary power input
`pmech` | Output | Known | Mechanical power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol | Units    | Description                | Note
-------|----------|----------------------------|----------------------------------
$x_T$  | [p.u.]   | Turbine and penstock state | State 1 in Fig. 1; component base
$v$    | [p.u./s] | Gate velocity              | State 2 in Fig. 1
$g$    | [p.u.]   | Gate position              | State 3 in Fig. 1; component base
$x_R$  | [p.u.]   | Transient droop state      | State 4 in Fig. 1; component base

#### Algebraic

Symbol         | Units  | Description      | Note
---------------|--------|------------------|---------------------------------------
$P_\mathrm{m}$ | [p.u.] | Mechanical power | System base; published through `pmech`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description             | Note
-----------------|--------|-------------------------|--------------------------------
$\omega$         | [p.u.] | Machine speed deviation | Signal port `speed`
$P^\mathrm{ref}$ | [p.u.] | Active-power reference  | Signal port `pref`; system base
$P^\mathrm{aux}$ | [p.u.] | Auxiliary power input   | Signal port `paux`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  \omega_\mathrm{db} &= \dfrac{1}{f^\mathrm{sys}}\text{deadband2}(f^\mathrm{sys}\omega;\, f^\mathrm{sys}D_L, f^\mathrm{sys}D_H) \\
  e &= k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - \omega_\mathrm{db} - R_\mathrm{perm}g - R_\mathrm{temp}(g - x_R)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_T + \dfrac{1}{T_\mathrm{lag}}(g - x_T) \\
  0 &= -\dot{v} + \text{antiwindup}\left(v, \dfrac{1}{T_P}\left(\dfrac{e}{T_G} - v\right);\, U_C, U_O\right) \\
  0 &= -\dot{g} + \text{antiwindup}\left(g, \text{clamp}(v;\, U_C, U_O);\, P^{\min}, P^{\max}\right) \\
  0 &= -\dot{x}_R + \dfrac{1}{T_R}(g - x_R)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{base} P_\mathrm{m} + a_{23}\,\text{leadlag}(g, x_T; T_\mathrm{lead}, T_\mathrm{lag})
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol           | Units  | JSON    | Description             | Default
-----------------|--------|---------|-------------------------|--------
$P_\mathrm{m}$   | [p.u.] | `pmech` | Mechanical power output |
$\omega$         | [p.u.] | `speed` | Machine speed deviation | 0.0
$P^\mathrm{aux}$ | [p.u.] | `paux`  | Auxiliary power input   | 0.0
$P^\mathrm{ref}$ | [p.u.] | `pref`  | Active-power reference  | 0.0

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  \omega_\mathrm{db} &\leftarrow \dfrac{1}{f^\mathrm{sys}}\text{deadband2}(f^\mathrm{sys}\omega;\, f^\mathrm{sys}D_L, f^\mathrm{sys}D_H) \\
  g &\leftarrow \dfrac{k_\mathrm{base}}{a_{23}}P_\mathrm{m} \\
  x_T &\leftarrow g \\
  x_R &\leftarrow g \\
  e &\leftarrow k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - \omega_\mathrm{db} - R_\mathrm{perm}g - R_\mathrm{temp}(g - x_R) \\
  v &\leftarrow \min\left(\max\left(\dfrac{e}{T_G}, U_C\right), U_O\right)
\end{aligned}
```

A limited state starts within its limits.

## Monitors

Monitor    | Units    | Description             | Note
-----------|----------|-------------------------|-----------------------------
`pmech`    | [p.u.]   | Mechanical power output | $P_\mathrm{m}$ (system base)
`gate`     | [p.u.]   | Gate position           | $g$ (component base)
`velocity` | [p.u./s] | Gate velocity           | $v$
