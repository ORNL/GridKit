# MOTORW

MOTORW is a single- or double-cage induction motor load with rotor flux
dynamics, no saturation, and a speed-dependent mechanical power.

## Notes

- The rotor equations are those of the block diagram, the `PSLF` choice of the
  PowerWorld option MotorW Modeling. The choice `Full Model`, which assumes a
  leakage reactance of $0.8 L'$, is not modeled.
- `Tppo` = 0 or `Lpp` = `Lp` selects a single cage.
- `D` is the exponent of the mechanical power, so `D` = 1 is a constant torque.
  Lower values are rejected, because the torque is unbounded at standstill.
- The load torque keeps its sign, so a stalled motor under constant torque
  turns backward.
- The state file gives the motor current. The load split `Pul` and
  `ApplyToConstantPowerOnly` is not a parameter.
- Undervoltage tripping (`VT`, `TV`, `Tbkr`) is not modeled. `Acc`, `ndelt`,
  and `wdelt` tune the iteration and time step of the source program and are
  not parameters here.
- The state file gives the shunt susceptance `bsh` and the initial `speed`.
  $B_\mathrm{sh}$ supplies the difference between the initial and motor
  reactive power.

## Block Diagram

![MOTORW load block diagram](../../../../../docs/Figures/PhasorDynamics/MOTORW/diagram.png)

Figure 1: MOTORW load model. Figure courtesy of the
[PowerWorld MOTORW model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Load%20Characteristic%20MOTORW.htm).

## Model Parameters

Symbol            | Units  | JSON    | Description                       | Typical Value | Note
------------------|--------|---------|-----------------------------------|---------------|------------------------
$S^\mathrm{base}$ | [MVA]  | `Mbase` | Motor power base                  | 100.0         | Required
$L_s$             | [p.u.] | `Ls`    | Synchronous reactance             | 3.6           |
$L'$              | [p.u.] | `Lp`    | Transient reactance               | 0.17          |
$R_\mathrm{a}$    | [p.u.] | `Ra`    | Stator resistance                 | 0.0068        |
$T'_\mathrm{po}$  | [s]    | `Tpo`   | Transient rotor time constant     | 0.53          |
$H$               | [s]    | `H`     | Inertia constant                  | 0.5           |
$D$               | [-]    | `D`     | Mechanical power speed exponent   | 2.0           |
$L''$             | [p.u.] | `Lpp`   | Sub-transient reactance           | 0.17          |
$T''_\mathrm{po}$ | [s]    | `Tppo`  | Sub-transient rotor time constant | 0.0           | 0 selects a single cage

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  S^\mathrm{base} &> 0 \\
  R_\mathrm{a}, T''_\mathrm{po} &\ge 0 \\
  0 < L' &< L_s \\
  0 < L'' &\le L' \quad \text{if } T''_\mathrm{po} > 0 \\
  T'_\mathrm{po} &> 0 \\
  H &> 0 \\
  D &\ge 1
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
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
---------|--------|--------------------------------------------|------------------
$\omega$ | [p.u.] | Speed deviation                            | -SLIP in Fig. 1
$E'_r$   | [p.u.] | Transient voltage, real component          | $E'_d$ in Fig. 1
$E'_i$   | [p.u.] | Transient voltage, imaginary component     | $E'_q$ in Fig. 1
$E''_r$  | [p.u.] | Sub-transient voltage, real component      | $E''_d$ in Fig. 1
$E''_i$  | [p.u.] | Sub-transient voltage, imaginary component | $E''_q$ in Fig. 1

#### Algebraic

Symbol             | Units  | Description                           | Note
-------------------|--------|---------------------------------------|-------------------------------
$I_{\mathrm{m},r}$ | [p.u.] | Motor current, real component         | Machine base; $-i_d$ in Fig. 1
$I_{\mathrm{m},i}$ | [p.u.] | Motor current, imaginary component    | Machine base; $-i_q$ in Fig. 1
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
  T_\mathrm{m} &= T_\mathrm{load}|1 + \omega|^{D - 1}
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
  T_\mathrm{load} &\leftarrow \dfrac{T_\mathrm{e}}{(1 + \omega)^{D - 1}}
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
