# MOTORCMP

MOTORCMP is the three-phase induction motor load of the composite load models,
a single- or double-cage motor with rotor flux dynamics, no saturation, and a
speed-dependent load torque.

## Notes

- Source: [PowerWorld MOTORCMP model
  reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Load%20Characteristic%20MOTOR_CMP.htm).
- PowerWorld publishes no diagram; the rotor equations are those of MOTORW. The
  motor power base is the initial active power divided by `Lfm`.
- The choice `Full Model` of the PowerWorld option MotorW Modeling is not
  modeled, as in MOTORW.
- `Tppo` = 0 or `Lpp` = `Lp` selects a single cage.
- `Etrq` is the exponent of the load torque, 0 for a constant torque. It is one
  less than `D` of MOTORW.
- The load torque keeps its sign, so a stalled motor under constant torque
  turns backward.
- The two undervoltage stages trip and reconnect a fraction of the motor after
  a delay and are not modeled: `Ftr1` and `Ftr2` must be 0, and `Vtr1`, `TTr1`,
  `Vrc1`, `Trc1`, `Vtr2`, `TTr2`, `Vrc2`, and `Trc2` are omitted.
- The state file gives the shunt susceptance `bsh` and the initial `speed`.
  $B_\mathrm{sh}$ supplies the difference between the initial and motor
  reactive power.

## Model Parameters

Symbol            | Units  | JSON   | Description                                                    | Typical Value | Note
------------------|--------|--------|----------------------------------------------------------------|---------------|------------------------
$L_\mathrm{fm}$   | [-]    | `Lfm`  | Ratio of initial active power to motor power base              | 0.75          |
$R_\mathrm{a}$    | [p.u.] | `Ra`   | Stator resistance                                              | 0.03          |
$L_s$             | [p.u.] | `Ls`   | Synchronous reactance                                          | 1.8           |
$L'$              | [p.u.] | `Lp`   | Transient reactance                                            | 0.19          |
$L''$             | [p.u.] | `Lpp`  | Sub-transient reactance                                        | 0.14          |
$T'_\mathrm{po}$  | [s]    | `Tpo`  | Transient rotor time constant                                  | 0.2           |
$T''_\mathrm{po}$ | [s]    | `Tppo` | Sub-transient rotor time constant                              | 0.0026        | 0 selects a single cage
$H$               | [s]    | `H`    | Inertia constant                                               | 0.5           |
$E_\mathrm{trq}$  | [-]    | `Etrq` | Load torque speed exponent                                     | 2.0           |
$F_\mathrm{tr1}$  | [-]    | `Ftr1` | Fraction of the motor tripped by the first undervoltage stage  | 0.0           | Must be 0
$F_\mathrm{tr2}$  | [-]    | `Ftr2` | Fraction of the motor tripped by the second undervoltage stage | 0.0           | Must be 0

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  R_\mathrm{a}, T''_\mathrm{po}, E_\mathrm{trq} &\ge 0 \\
  L_\mathrm{fm} &> 0 \\
  0 < L' &< L_s \\
  0 < L'' &\le L' \quad \text{if } T''_\mathrm{po} > 0 \\
  T'_\mathrm{po} &> 0 \\
  H &> 0 \\
  F_\mathrm{tr1} = F_\mathrm{tr2} &= 0
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= -\dfrac{L_\mathrm{fm}}{V_r I_r + V_i I_i}\bigg|_{t = 0} \\
  \Delta X &= L_s - L' \\
  X_\mathrm{src} &= \begin{cases} L'' & T''_\mathrm{po} > 0 \\
  L' & T''_\mathrm{po} = 0 \end{cases} \\
  T_\mathrm{k} &= \begin{cases} T''_\mathrm{po} & T''_\mathrm{po} > 0 \\
  10^{-3}\ \text{s} & T''_\mathrm{po} = 0 \end{cases} \\
  \Delta X' &= L' - X_\mathrm{src}
\end{aligned}
```

A single cage has $\Delta X' = 0$, where $E''$ equals $E'$.

## Model Ports

Name  | Port | Init  | Description
------|------|-------|---------------------
`bus` | Bus  | Known | Terminal bus voltage

## Model Variables

### Internal Variables

#### Differential

Symbol   | Units  | Description                                | Note
---------|--------|--------------------------------------------|-----
$\omega$ | [p.u.] | Speed deviation                            |
$E'_r$   | [p.u.] | Transient voltage, real component          |
$E'_i$   | [p.u.] | Transient voltage, imaginary component     |
$E''_r$  | [p.u.] | Sub-transient voltage, real component      |
$E''_i$  | [p.u.] | Sub-transient voltage, imaginary component |

#### Algebraic

Symbol             | Units  | Description                           | Note
-------------------|--------|---------------------------------------|-------------
$I_{\mathrm{m},r}$ | [p.u.] | Motor current, real component         | Machine base
$I_{\mathrm{m},i}$ | [p.u.] | Motor current, imaginary component    | Machine base
$I_r$              | [p.u.] | Terminal current, real component      | System base
$I_i$              | [p.u.] | Terminal current, imaginary component | System base

### External Variables

#### Differential

None.

#### Algebraic

Symbol | Units  | Description                           | Note
-------|--------|---------------------------------------|----------
$V_r$  | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$  | [p.u.] | Terminal voltage, imaginary component | Bus input

## Model Equations

```math
\begin{aligned}
  \omega_0 &= 2\pi f_\mathrm{base} \\
  F_r &= -\dfrac{1}{T'_\mathrm{po}}(E'_r + \Delta X I_{\mathrm{m},i}) \\
  F_i &= -\dfrac{1}{T'_\mathrm{po}}(E'_i - \Delta X I_{\mathrm{m},r}) \\
  T_\mathrm{e} &= E''_r I_{\mathrm{m},r} + E''_i I_{\mathrm{m},i} \\
  T_\mathrm{m} &= T_\mathrm{load}|1 + \omega|^{E_\mathrm{trq}}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{\omega} + \dfrac{1}{2H}(T_\mathrm{e} - T_\mathrm{m}) \\
  0 &= -\dot{E}'_r + F_r - \omega_0\omega E'_i \\
  0 &= -\dot{E}'_i + F_i + \omega_0\omega E'_r \\
  0 &= -\dot{E}''_r + F_r + \dfrac{1}{T_\mathrm{k}}(E'_r - E''_r - \Delta X' I_{\mathrm{m},i}) - \omega_0\omega E''_i \\
  0 &= -\dot{E}''_i + F_i + \dfrac{1}{T_\mathrm{k}}(E'_i - E''_i + \Delta X' I_{\mathrm{m},r}) + \omega_0\omega E''_r
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_r + E''_r + R_\mathrm{a}I_{\mathrm{m},r} - X_\mathrm{src} I_{\mathrm{m},i} \\
  0 &= -V_i + E''_i + R_\mathrm{a}I_{\mathrm{m},i} + X_\mathrm{src} I_{\mathrm{m},r} \\
  0 &= -k_\mathrm{base} I_r - I_{\mathrm{m},r} + B_\mathrm{sh}V_i \\
  0 &= -k_\mathrm{base} I_i - I_{\mathrm{m},i} - B_\mathrm{sh}V_r
\end{aligned}
```

### External Equations

```math
\begin{aligned}
  \Delta I_r^\mathrm{bus} &+= I_r \\
  \Delta I_i^\mathrm{bus} &+= I_i
\end{aligned}
```

## Initialization

### Initial Values

Symbol          | Units  | JSON         | Description                                                    | Default
----------------|--------|--------------|----------------------------------------------------------------|--------
$I_r$           | [p.u.] | `ir`         | Initial real terminal current into the bus on system base      |
$I_i$           | [p.u.] | `ii`         | Initial imaginary terminal current into the bus on system base |
                | -      | `in_service` | Initial service status                                         | `true`
$\omega$        | [p.u.] | `speed`      | Speed deviation                                                |
$B_\mathrm{sh}$ | [p.u.] | `bsh`        | Shunt susceptance on component base                            |

### Input Initialization

```math
\begin{aligned}
  V_r, V_i &\leftarrow \text{terminal bus voltage}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  \omega_0 &\leftarrow 2\pi f_\mathrm{base} \\
  a &\leftarrow \omega_0 T'_\mathrm{po}\omega \\
  I_{\mathrm{m},i} &\leftarrow -B_\mathrm{sh}V_r - k_\mathrm{base}I_i \\
  I_{\mathrm{m},r} &\leftarrow B_\mathrm{sh}V_i - k_\mathrm{base}I_r \\
  E'_i &\leftarrow \dfrac{\Delta X}{1 + a^2}(I_{\mathrm{m},r} - a I_{\mathrm{m},i}) \\
  E''_i &\leftarrow V_i - R_\mathrm{a}I_{\mathrm{m},i} - X_\mathrm{src} I_{\mathrm{m},r} \\
  E''_r &\leftarrow V_r - R_\mathrm{a}I_{\mathrm{m},r} + X_\mathrm{src} I_{\mathrm{m},i} \\
  E'_r &\leftarrow -\dfrac{\Delta X}{1 + a^2}(I_{\mathrm{m},i} + a I_{\mathrm{m},r}) \\
  T_\mathrm{e} &\leftarrow E''_r I_{\mathrm{m},r} + E''_i I_{\mathrm{m},i} \\
  T_\mathrm{load} &\leftarrow \dfrac{T_\mathrm{e}}{(1 + \omega)^{E_\mathrm{trq}}}
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|--------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | System base
`q`     | [p.u.] | Reactive power into the bus           | System base
`omega` | [p.u.] | Speed deviation                       | $\omega$
