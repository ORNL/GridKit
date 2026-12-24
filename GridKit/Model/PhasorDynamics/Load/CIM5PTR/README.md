# CIM5PTR

CIM5PTR is the PowerWorld model CIM5_PTR, the CIM5 motor without saturation,
with an internal voltage that follows the bus frequency and a connected
fraction that follows the terminal voltage.

## Notes

- A single-cage motor uses $R_2 = X_2 = 0$.
- The machine equations stay those of one motor. The connected fraction scales
  only the terminal current.
- The load torque keeps its sign, so a stalled motor under constant torque
  turns backward.
- Slip is measured from the nominal frequency.
- The progressive block has one curve for tripping and reconnecting: `V1on` =
  `V1off`, `V2on` = `V2off`, and `Frecon` = 1. Other values need the lowest
  fraction seen during the simulation and are rejected.
- The time constant $T_\mathrm{used}$ switches between disconnection and
  reconnection through the [logistic
  function](../../../../CommonMath.md#logistic-function) $\sigma$.
- Motor starting (`Tnom`) is not modeled.
- The state file gives the shunt susceptance `bsh` and the initial `speed`.
  $B_\mathrm{sh}$ supplies the difference between the initial and motor
  reactive power.

## Block Diagram

![CIM5PTR load block diagram](../../../../../docs/Figures/PhasorDynamics/CIM5PTR/diagram.png)

Figure 1: CIM5PTR load model. Figure courtesy of the
[PowerWorld CIM5PTR model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Load%20Characteristic%20CIM5_PTR.htm).

## Model Parameters

Symbol             | Units  | JSON     | Description                                                        | Typical Value | Note
-------------------|--------|----------|--------------------------------------------------------------------|---------------|----------------------------------------------------------------
$L_\mathrm{F}$     | [-]    | `LF`     | Ratio of initial active power to motor power base                  | 0.8           |
$S^\mathrm{base}$  | [MVA]  | `MBase`  | Motor power base                                                   | 0.0           | Zero selects the initial active power divided by $L_\mathrm{F}$
$R_\mathrm{a}$     | [p.u.] | `Ra`     | Stator resistance                                                  | 0.013         |
$X_\mathrm{a}$     | [p.u.] | `Xa`     | Stator leakage reactance                                           | 0.067         |
$X_\mathrm{m}$     | [p.u.] | `Xm`     | Magnetizing reactance                                              | 3.8           |
$R_1$              | [p.u.] | `R1`     | First cage resistance                                              | 0.009         |
$X_1$              | [p.u.] | `X1`     | First cage reactance                                               | 0.17          |
$R_2$              | [p.u.] | `R2`     | Second cage resistance                                             | 0.0           |
$X_2$              | [p.u.] | `X2`     | Second cage reactance                                              | 0.0           |
$H$                | [s]    | `H`      | Inertia constant                                                   | 0.7           |
$E_\mathrm{trq}$   | [-]    | `Etrq`   | Load torque speed exponent                                         | 2.0           |
$T_\mathrm{v}$     | [s]    | `Tv`     | Voltage measurement time constant                                  | 0.02          |
$V_\mathrm{1off}$  | [p.u.] | `V1off`  | Voltage below which motors start to disconnect                     | 0.7           |
$V_\mathrm{2off}$  | [p.u.] | `V2off`  | Voltage below which all motors are disconnected                    | 0.5           |
$V_\mathrm{1on}$   | [p.u.] | `V1on`   | Voltage above which all motors are reconnected                     | 0.7           | Must equal $V_\mathrm{1off}$
$V_\mathrm{2on}$   | [p.u.] | `V2on`   | Voltage above which motors start to reconnect                      | 0.5           | Must equal $V_\mathrm{2off}$
$F_\mathrm{recon}$ | [-]    | `Frecon` | Fraction of the disconnected motors that reconnects                | 1.0           | Must be 1
$T_\mathrm{delay}$ | [s]    | `Tdelay` | Disconnection time constant                                        | 0.1           |
$V_\mathrm{td}$    | [p.u.] | `Vtd`    | Voltage below which the disconnection time constant decreases to 0 | 0.3           |
$T_\mathrm{recon}$ | [s]    | `Trecon` | Reconnection time constant                                         | 0.5           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{v}, T_\mathrm{delay}, T_\mathrm{recon}\} \\
  S^\mathrm{base}, R_\mathrm{a}, R_2, X_2, E_\mathrm{trq}, V_\mathrm{2off}, V_\mathrm{td} &\ge 0 \\
  X_\mathrm{a}, X_\mathrm{m}, X_1, R_1 &> 0 \\
  R_2, X_2 &> 0 \text{ unless both are zero} \\
  H &> 0 \\
  L_\mathrm{F} &> 0 \text{ when } S^\mathrm{base} = 0 \\
  V_\mathrm{2off} &< V_\mathrm{1off} \\
  V_\mathrm{1on} &= V_\mathrm{1off} \\ V_\mathrm{2on} &= V_\mathrm{2off} \\
  F_\mathrm{recon} &= 1
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  T_\epsilon &= 10^{-3}\ \text{s} \\
  V_\mathrm{w} &= \max(V_\mathrm{td}, 10^{-3}) \\
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  \Delta X' &= \dfrac{X_\mathrm{m}X_1}{X_\mathrm{m} + X_1} \\
  \Delta X'' &= \dfrac{\Delta X' X_2}{\Delta X' + X_2} \\
  \Delta X &= X_\mathrm{m} - \Delta X' \\
  X'' &= X_\mathrm{a} + \Delta X'' \\
  \tau_1 &= \dfrac{X_1 + X_\mathrm{m}}{R_1} \\
  \tau_2 &= \dfrac{X_2 + \Delta X'}{R_2} \\
  c_1 &= \dfrac{\Delta X''}{\Delta X'} \\
  c_2 &= 1 - c_1 \\
  g &= \dfrac{c_2}{\Delta X'}
\end{aligned}
```

A single-cage rotor uses $\Delta X'' = \Delta X'$ and $\tau_2 = 1$.

## Model Ports

Name   | Port  | Init  | Description
-------|-------|-------|---------------------------------
`bus`  | Bus   | Known | Terminal bus voltage
`freq` | Input | Known | Bus frequency, absolute per unit

## Model Variables

### Internal Variables

#### Differential

Symbol             | Units  | Description                              | Note
-------------------|--------|------------------------------------------|------------------------------------------------
$\omega$           | [p.u.] | Speed deviation                          | State 1
$E'_r$             | [p.u.] | Transient voltage, real component        | State 2
$E'_i$             | [p.u.] | Transient voltage, imaginary component   | State 3
$E_{\mathrm{k},r}$ | [p.u.] | Second cage voltage, real component      | State 4
$E_{\mathrm{k},i}$ | [p.u.] | Second cage voltage, imaginary component | State 5
$V_\mathrm{m}$     | [p.u.] | Measured terminal voltage                | $V_{input}$ after the measurement lag in Fig. 1
$\phi$             | [p.u.] | Connected fraction of the motors         | $Frac$ in Fig. 1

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
-------|--------|---------------------------------------|-------------------
$V_r$  | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$  | [p.u.] | Terminal voltage, imaginary component | Bus input
$f$    | [p.u.] | Bus frequency, absolute per unit      | Signal port `freq`

## Model Equations

Functions: [`linseg`](../../../../CommonMath.md#linear-segment).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  \omega_0 &= 2\pi f_\mathrm{base} \\
  E''_r &= c_1 E'_r + c_2 E_{\mathrm{k},r} \\
  E''_i &= c_1 E'_i + c_2 E_{\mathrm{k},i} \\
  e_r &= E'_r - E_{\mathrm{k},r} - \Delta X' I_{\mathrm{m},i} \\
  e_i &= E'_i - E_{\mathrm{k},i} + \Delta X' I_{\mathrm{m},r} \\
  T_\mathrm{e} &= E''_r I_{\mathrm{m},r} + E''_i I_{\mathrm{m},i} \\
  T_\mathrm{m} &= T_\mathrm{load}|1 + \omega|^{E_\mathrm{trq}} \\
  \Delta\phi &= \text{linseg}(V_\mathrm{m};\, V_\mathrm{2off}, V_\mathrm{1off}, 1) - \phi \\
  T_\mathrm{trip} &= T_\epsilon + (T_\mathrm{delay} - T_\epsilon)\,\text{linseg}(V_\mathrm{m};\, 0, V_\mathrm{w}, 1) \\
  T_\mathrm{used} &= T_\mathrm{trip} + (T_\mathrm{recon} - T_\mathrm{trip})\,\sigma(\Delta\phi)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{\omega} + \dfrac{1}{2H}(T_\mathrm{e} - T_\mathrm{m}) \\
  0 &= -\dot{E}'_r - \dfrac{\omega_0}{\tau_1}\left[E'_r + \Delta X(I_{\mathrm{m},i} + g e_r)\right] - \omega_0\omega E'_i \\
  0 &= -\dot{E}'_i - \dfrac{\omega_0}{\tau_1}\left[E'_i - \Delta X(I_{\mathrm{m},r} - g e_i)\right] + \omega_0\omega E'_r \\
  0 &= -\dot{E}_{\mathrm{k},r} + \dfrac{\omega_0}{\tau_2}e_r - \omega_0\omega E_{\mathrm{k},i} \\
  0 &= -\dot{E}_{\mathrm{k},i} + \dfrac{\omega_0}{\tau_2}e_i + \omega_0\omega E_{\mathrm{k},r} \\
  0 &= -\dot{V}_\mathrm{m} + \dfrac{1}{T_\mathrm{v}}(E_C - V_\mathrm{m}) \\
  0 &= -\dot{\phi} + \dfrac{\Delta\phi}{T_\mathrm{used}}
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_r + f E''_r + R_\mathrm{a}I_{\mathrm{m},r} - X'' I_{\mathrm{m},i} \\
  0 &= -V_i + f E''_i + R_\mathrm{a}I_{\mathrm{m},i} + X'' I_{\mathrm{m},r} \\
  0 &= -k_\mathrm{base} I_r - \phi(I_{\mathrm{m},r} - B_\mathrm{sh}V_i) \\
  0 &= -k_\mathrm{base} I_i - \phi(I_{\mathrm{m},i} + B_\mathrm{sh}V_r)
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
$f$             | [p.u.] | `freq`       | Bus frequency, absolute per unit                               | 1.0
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
  V_\mathrm{m} &\leftarrow E_C \\
  \phi &\leftarrow \text{linseg}(V_\mathrm{m};\, V_\mathrm{2off}, V_\mathrm{1off}, 1) \\
  a &\leftarrow \tau_2\omega \\
  I_{\mathrm{m},i} &\leftarrow -B_\mathrm{sh}V_r - \dfrac{k_\mathrm{base}}{\phi}I_i \\
  I_{\mathrm{m},r} &\leftarrow B_\mathrm{sh}V_i - \dfrac{k_\mathrm{base}}{\phi}I_r \\
  E''_i &\leftarrow \dfrac{1}{f}(V_i - R_\mathrm{a}I_{\mathrm{m},i} - X'' I_{\mathrm{m},r}) \\
  n_i &\leftarrow E''_i + c_1\Delta X' I_{\mathrm{m},r} \\
  E''_r &\leftarrow \dfrac{1}{f}(V_r - R_\mathrm{a}I_{\mathrm{m},r} + X'' I_{\mathrm{m},i}) \\
  n_r &\leftarrow E''_r - c_1\Delta X' I_{\mathrm{m},i} \\
  E_{\mathrm{k},i} &\leftarrow \dfrac{n_i + c_1 a n_r}{1 + c_1^2 a^2} \\
  E_{\mathrm{k},r} &\leftarrow \dfrac{n_r - c_1 a n_i}{1 + c_1^2 a^2} \\
  E'_i &\leftarrow E_{\mathrm{k},i} - a E_{\mathrm{k},r} - \Delta X' I_{\mathrm{m},r} \\
  E'_r &\leftarrow E_{\mathrm{k},r} + a E_{\mathrm{k},i} + \Delta X' I_{\mathrm{m},i} \\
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
`frac`  | [-]    | Connected fraction of the motors      | $\phi$
