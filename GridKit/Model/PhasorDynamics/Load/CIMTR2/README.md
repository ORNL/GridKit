# CIMTR2

CIMTR2 is a single- or double-cage induction motor with rotor flux dynamics,
saturation, and a speed-dependent load torque. PowerWorld lists it as a machine
that absorbs active power.

## Notes

- Source: [PowerWorld CIMTR2 model
  reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Machine%20Model%20CIMTR2.htm).
- PowerWorld publishes no diagram; the rotor equations are those of CIMTR3 and
  the load torque is that of CIM5.
- `Tpp` = 0 or `Xpp` = 0 selects a single cage.
- `D` is the load torque exponent, called load damping factor in CIM5.
- The load torque keeps its sign, so a stalled motor under constant torque
  turns backward.
- Fig. 1 of CIM5 crosses the saturation terms: $E''_i$ enters the $E'_r$ sum
  and $E''_r$ the $E'_i$ sum. The model takes them in phase with $E''$, as a
  reduced $X_\mathrm{m}$ gives.
- The state file gives the shunt susceptance `bsh` and the initial `speed`.
  $B_\mathrm{sh}$ supplies the difference between the initial and motor
  reactive power.
- CIMTR4 is this model with `SYN-TOR`, a torque used only for starting from
  standstill, which is not modeled.

## Model Parameters

Symbol            | Units  | JSON  | Description                             | Typical Value | Note
------------------|--------|-------|-----------------------------------------|---------------|------------------------
$S^\mathrm{base}$ | [MVA]  | `mva` | Component power base                    | 100.0         |
$T'$              | [s]    | `Tp`  | Transient rotor time constant           | 0.85          |
$T''$             | [s]    | `Tpp` | Sub-transient rotor time constant       | 0.0           | 0 selects a single cage
$H$               | [s]    | `H`   | Inertia constant                        | 1.0           |
$X$               | [p.u.] | `X`   | Synchronous reactance                   | 3.9           |
$X'$              | [p.u.] | `Xp`  | Transient reactance                     | 0.18          |
$X''$             | [p.u.] | `Xpp` | Sub-transient reactance                 | 0.0           | 0 selects a single cage
$X_\ell$          | [p.u.] | `Xl`  | Stator leakage reactance                | 0.1           |
$E_1$             | [p.u.] | `E1`  | First saturation voltage                | 1.0           |
$S_E(E_1)$        | [p.u.] | `SE1` | Saturation factor at the first voltage  | 0.03          |
$E_2$             | [p.u.] | `E2`  | Second saturation voltage               | 1.2           |
$S_E(E_2)$        | [p.u.] | `SE2` | Saturation factor at the second voltage | 0.18          |
$D$               | [-]    | `D`   | Load torque speed exponent              | 2.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  S^\mathrm{base} &> 0 \\
  T'', X'', X_\ell, S_E(E_1), S_E(E_2), D &\ge 0 \\
  T' &> 0 \\
  H &> 0 \\
  X_\ell < X' &< X \\
  X_\ell < X'' &\le X' \quad \text{if } T'' > 0,\ X'' > 0
\end{aligned}
```

The saturation points are disabled with $S_E(E_1) = S_E(E_2) = 0$ or satisfy

```math
\begin{aligned}
  E_1, E_2 &> 0 \\
  S_E(E_1), S_E(E_2) &\ge 0 \\
  (E_2 - E_1)(S_E(E_2) - S_E(E_1)) &> 0
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  \Delta X' &= X' - X_\ell \\
  \Delta X &= X - X' \\
  X_\mathrm{s} &= \begin{cases} X'' & T'' > 0,\ X'' > 0 \\
  X' & \text{otherwise} \end{cases} \\
  T_\mathrm{k} &= \begin{cases} T'' & T'' > 0,\ X'' > 0 \\
  10^{-3}\ \text{s} & \text{otherwise} \end{cases} \\
  c_1 &= \dfrac{X_\mathrm{s} - X_\ell}{\Delta X'} \\
  c_2 &= 1 - c_1 \\
  g &= \dfrac{c_2}{\Delta X'} \\
  C &= \sqrt{\dfrac{E_2 S_E(E_2)}{E_1 S_E(E_1)}} \\
  S_A &= \dfrac{C E_1 - E_2}{C - 1} \\
  S_B &= \dfrac{E_1 S_E(E_1)}{(E_1 - S_A)^2}
\end{aligned}
```

The second cage voltage $E_\mathrm{k}$ has no effect with a single cage, where
$c_2 = 0$.

A zero saturation value at one point places $S_A$ at that point.

## Model Ports

Name  | Port | Init  | Description
------|------|-------|---------------------
`bus` | Bus  | Known | Terminal bus voltage

## Model Variables

### Internal Variables

#### Differential

Symbol             | Units  | Description                              | Note
-------------------|--------|------------------------------------------|--------
$\omega$           | [p.u.] | Speed deviation                          | State 1
$E'_r$             | [p.u.] | Transient voltage, real component        | State 2
$E'_i$             | [p.u.] | Transient voltage, imaginary component   | State 3
$E_{\mathrm{k},r}$ | [p.u.] | Second cage voltage, real component      | State 4
$E_{\mathrm{k},i}$ | [p.u.] | Second cage voltage, imaginary component | State 5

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

Functions: [`qramp`](../../../../CommonMath.md#quadratic-ramp).

```math
\begin{aligned}
  \omega_0 &= 2\pi f_\mathrm{base} \\
  E''_r &= c_1 E'_r + c_2 E_{\mathrm{k},r} \\
  E''_i &= c_1 E'_i + c_2 E_{\mathrm{k},i} \\
  E'' &= \sqrt{(E''_r)^2 + (E''_i)^2} \\
  k_\mathrm{sat} &= \dfrac{S_B}{E''}\,\text{qramp}(E'' - S_A) \\
  e_r &= E'_r - E_{\mathrm{k},r} - \Delta X' I_{\mathrm{m},i} \\
  e_i &= E'_i - E_{\mathrm{k},i} + \Delta X' I_{\mathrm{m},r} \\
  T_\mathrm{e} &= E''_r I_{\mathrm{m},r} + E''_i I_{\mathrm{m},i} \\
  T_\mathrm{m} &= T_\mathrm{load}|1 + \omega|^D
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{\omega} + \dfrac{1}{2H}(T_\mathrm{e} - T_\mathrm{m}) \\
  0 &= -\dot{E}'_r - \dfrac{1}{T'}\left[E'_r + \Delta X(I_{\mathrm{m},i} + g e_r) + k_\mathrm{sat}E''_r\right] - \omega_0\omega E'_i \\
  0 &= -\dot{E}'_i - \dfrac{1}{T'}\left[E'_i - \Delta X(I_{\mathrm{m},r} - g e_i) + k_\mathrm{sat}E''_i\right] + \omega_0\omega E'_r \\
  0 &= -\dot{E}_{\mathrm{k},r} + \dfrac{1}{T_\mathrm{k}}e_r - \omega_0\omega E_{\mathrm{k},i} \\
  0 &= -\dot{E}_{\mathrm{k},i} + \dfrac{1}{T_\mathrm{k}}e_i + \omega_0\omega E_{\mathrm{k},r}
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_r + E''_r - X_\mathrm{s} I_{\mathrm{m},i} \\
  0 &= -V_i + E''_i + X_\mathrm{s} I_{\mathrm{m},r} \\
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
  a &\leftarrow \omega_0 T_\mathrm{k}\omega \\
  I_{\mathrm{m},r} &\leftarrow B_\mathrm{sh}V_i - k_\mathrm{base}I_r \\
  E''_i &\leftarrow V_i - X_\mathrm{s} I_{\mathrm{m},r} \\
  n_i &\leftarrow E''_i + c_1\Delta X' I_{\mathrm{m},r} \\
  I_{\mathrm{m},i} &\leftarrow -B_\mathrm{sh}V_r - k_\mathrm{base}I_i \\
  E''_r &\leftarrow V_r + X_\mathrm{s} I_{\mathrm{m},i} \\
  n_r &\leftarrow E''_r - c_1\Delta X' I_{\mathrm{m},i} \\
  E_{\mathrm{k},i} &\leftarrow \dfrac{n_i + c_1 a n_r}{1 + c_1^2 a^2} \\
  E_{\mathrm{k},r} &\leftarrow \dfrac{n_r - c_1 a n_i}{1 + c_1^2 a^2} \\
  E'_i &\leftarrow E_{\mathrm{k},i} - a E_{\mathrm{k},r} - \Delta X' I_{\mathrm{m},r} \\
  E'_r &\leftarrow E_{\mathrm{k},r} + a E_{\mathrm{k},i} + \Delta X' I_{\mathrm{m},i} \\
  T_\mathrm{e} &\leftarrow E''_r I_{\mathrm{m},r} + E''_i I_{\mathrm{m},i} \\
  T_\mathrm{load} &\leftarrow \dfrac{T_\mathrm{e}}{(1 + \omega)^{D}}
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
