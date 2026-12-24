# WTGTRQA

WTGTRQA is the WECC wind-turbine torque controller that sets the active-power
reference of the electrical control from a speed or a power error.

## Notes

- Generator speed and speed reference are absolute per unit, not deviations.
- With `Flag` = 0 the initial speed `speedg` must equal the lookup-table speed
  at the initial power; set `W0` of WTGTA to that value.
- `Flag` = 2 is rejected.
- `sdip` = 0 freezes the torque integrator; an unattached `sdip` never freezes
  it.
- The rating `MVABase` is not inherited from the converter.

## Block Diagram

![WTGTRQA torque-control block diagram](../../../../../docs/Figures/PhasorDynamics/WTGTRQA/diagram.png)

Figure 1: WTGTRQA torque-control model. Figure courtesy of the
[PowerWorld WTGTRQA model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Pref%20Controller%20WTGTRQ_A.htm).

## Model Parameters

Symbol                   | Units     | JSON      | Description                         | Typical Value | Note
-------------------------|-----------|-----------|-------------------------------------|---------------|----------------------------------------------------
$s_T$                    | [integer] | `Flag`    | Controller input selector           | 0             | 0 = speed error, 1 = power error; `TFlag` in Fig. 1
$K_\mathrm{ip}$          | [p.u./s]  | `Kip`     | Integral gain                       | 0.6           |
$K_\mathrm{pp}$          | [p.u.]    | `Kpp`     | Proportional gain                   | 3.0           |
$T_p$                    | [s]       | `Tp`      | Power measurement lag time constant | 0.05          |
$T_{\omega\mathrm{ref}}$ | [s]       | `Twref`   | Speed reference time constant       | 60.0          |
$T_\mathrm{e}^{\max}$    | [p.u.]    | `Temax`   | Maximum torque                      | 1.2           |
$T_\mathrm{e}^{\min}$    | [p.u.]    | `Temin`   | Minimum torque                      | 0.0           |
$P_1$                    | [p.u.]    | `P1`      | Power at lookup point 1             | 0.2           |
$\omega_1$               | [p.u.]    | `Speed1`  | Speed at lookup point 1             | 0.58          | Absolute
$P_2$                    | [p.u.]    | `P2`      | Power at lookup point 2             | 0.4           |
$\omega_2$               | [p.u.]    | `Speed2`  | Speed at lookup point 2             | 0.72          | Absolute
$P_3$                    | [p.u.]    | `P3`      | Power at lookup point 3             | 0.6           |
$\omega_3$               | [p.u.]    | `Speed3`  | Speed at lookup point 3             | 0.86          | Absolute
$P_4$                    | [p.u.]    | `P4`      | Power at lookup point 4             | 0.8           |
$\omega_4$               | [p.u.]    | `Speed4`  | Speed at lookup point 4             | 1.0           | Absolute
$S^\mathrm{base}$        | [MVA]     | `MVABase` | Component power base                | 100.0         |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_p, T_{\omega\mathrm{ref}}\} \\
  S^\mathrm{base} &> 0 \\
  K_\mathrm{ip}, K_\mathrm{pp} &\ge 0 \\
  s_T &\in \{0, 1\} \\
  T_\mathrm{e}^{\min} &< T_\mathrm{e}^{\max} \\
  P_1 < P_2 &< P_3 < P_4
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}}
\end{aligned}
```

## Model Ports

Name     | Port   | Init  | Description
---------|--------|-------|---------------------------------------------
`pelec`  | Input  | Known | Electrical power; required
`speedg` | Input  | Known | Generator speed, absolute per unit; required
`pref0`  | Input  | Known | Active-power reference of the turbine
`sdip`   | Input  | Known | Voltage-dip gate
`pref`   | Output | Known | Active-power reference output; required
`wref`   | Output | Known | Speed reference output, absolute per unit

## Model Variables

### Internal Variables

#### Differential

Symbol                | Units  | Description               | Note
----------------------|--------|---------------------------|------------------------------------------------------
$\omega_\mathrm{ref}$ | [p.u.] | Speed reference           | State 1 in Fig. 1; absolute; published through `wref`
$P_\mathrm{f}$        | [p.u.] | Filtered electrical power | State 2 in Fig. 1; component base
$x_T$                 | [p.u.] | Torque integrator         | State 3 in Fig. 1; component base

#### Algebraic

Symbol           | Units  | Description            | Note
-----------------|--------|------------------------|--------------------------------------
$e$              | [p.u.] | Controller error       |
$T_\mathrm{e}$   | [p.u.] | Torque command         | Component base
$P^\mathrm{ref}$ | [p.u.] | Active-power reference | System base; published through `pref`

### External Variables

#### Differential

None.

#### Algebraic

Symbol            | Units  | Description                           | Note
------------------|--------|---------------------------------------|-------------------------------------------
$P_\mathrm{e}$    | [p.u.] | Electrical power                      | Signal port `pelec`; system base
$\omega_g$        | [p.u.] | Generator speed, absolute per unit    | Signal port `speedg`
$P_\mathrm{ref0}$ | [p.u.] | Active-power reference of the turbine | Signal port `pref0`; system base
$s_\mathrm{dip}$  | [-]    | Voltage-dip gate                      | Signal port `sdip`; 0 during a voltage dip

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`linseg`](../../../../CommonMath.md#linear-segment).

```math
\begin{aligned}
  f(P_\mathrm{f}) &= \omega_1 + \text{linseg}(P_\mathrm{f};\, P_1, P_2, \omega_2 - \omega_1) \\ &\quad + \text{linseg}(P_\mathrm{f};\, P_2, P_3, \omega_3 - \omega_2) + \text{linseg}(P_\mathrm{f};\, P_3, P_4, \omega_4 - \omega_3)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{\omega}_\mathrm{ref} + \dfrac{1}{T_{\omega\mathrm{ref}}}\left[f(P_\mathrm{f}) - \omega_\mathrm{ref}\right] \\
  0 &= -\dot{P}_\mathrm{f} + \dfrac{1}{T_p}(k_\mathrm{base}P_\mathrm{e} - P_\mathrm{f}) \\
  0 &= -\dot{x}_T + s_\mathrm{dip}\,\text{antiwindup}(x_T, K_\mathrm{ip}e;\, T_\mathrm{e}^{\min}, T_\mathrm{e}^{\max})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e + \dfrac{s_T}{\omega_g}(k_\mathrm{base}P_\mathrm{ref0} - P_\mathrm{f}) + (1 - s_T)(\omega_g - \omega_\mathrm{ref}) \\
  0 &= -T_\mathrm{e} + \text{clamp}(x_T + K_\mathrm{pp}e;\, T_\mathrm{e}^{\min}, T_\mathrm{e}^{\max}) \\
  0 &= -k_\mathrm{base} P^\mathrm{ref} + T_\mathrm{e}\omega_g
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol                | Units  | JSON     | Description                               | Default
----------------------|--------|----------|-------------------------------------------|--------
$P^\mathrm{ref}$      | [p.u.] | `pref`   | Active-power reference output             |
$\omega_\mathrm{ref}$ | [p.u.] | `wref`   | Speed reference output, absolute per unit |
$P_\mathrm{e}$        | [p.u.] | `pelec`  | Electrical power                          | 0.0
$\omega_g$            | [p.u.] | `speedg` | Generator speed, absolute per unit        | 1.0
$s_\mathrm{dip}$      | -      | `sdip`   | Voltage-dip gate                          | 1.0
$P_\mathrm{ref0}$     | [p.u.] | `pref0`  | Active-power reference of the turbine     | 0.0

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  P_\mathrm{f} &\leftarrow k_\mathrm{base}P_\mathrm{e} \\
  e &\leftarrow \dfrac{s_T}{\omega_g}(k_\mathrm{base}P_\mathrm{ref0} - P_\mathrm{f}) + (1 - s_T)(\omega_g - \omega_\mathrm{ref}) \\
  T_\mathrm{e} &\leftarrow \dfrac{k_\mathrm{base}P^\mathrm{ref}}{\omega_g} \\
  x_T &\leftarrow T_\mathrm{e} - K_\mathrm{pp}e
\end{aligned}
```

An integral at a limit starts $0.15$ beyond it, where the smooth limiter is
closed.

## Monitors

Monitor | Units  | Description                   | Note
--------|--------|-------------------------------|---------------------------------
`pref`  | [p.u.] | Active-power reference output | $P^\mathrm{ref}$ (system base)
`wref`  | [p.u.] | Speed reference               | $\omega_\mathrm{ref}$ (absolute)
`te`    | [p.u.] | Torque command                | $T_\mathrm{e}$ (component base)
