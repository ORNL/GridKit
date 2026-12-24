# INDMOT3PA

INDMOT3PA is the PowerWorld model INDMOT3P_A, a single- or double-cage
three-phase induction motor load with rotor flux dynamics, no saturation, and
an internal voltage that can follow the bus frequency.

## Notes

- A single-cage motor uses $R_2 = X_2 = 0$.
- The load torque keeps its sign, so a stalled motor under constant torque
  turns backward.
- `freq` acts only with `Flag` above 0. Slip is measured from the nominal
  frequency, as in the PowerWorld document.
- The two undervoltage stages trip and reconnect a fraction of the motor after
  a delay and are not modeled: `Ftr1` and `Ftr2` must be 0, and `Vtr1`, `Ttr1`,
  `Vrc1`, `Trc1`, `Vtr2`, `Ttr2`, `Vrc2`, and `Trc2` are omitted.
- Motor starting (`Tnom`) is not modeled.
- The state file gives the shunt susceptance `bsh` and the initial `speed`.
  $B_\mathrm{sh}$ supplies the difference between the initial and motor
  reactive power.

## Block Diagram

![INDMOT3PA load block diagram](../../../../../docs/Figures/PhasorDynamics/INDMOT3PA/diagram.png)

Figure 1: INDMOT3PA load model. Figure courtesy of the
[PowerWorld INDMOT3PA model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Load%20Characteristic%20INDMOT3P_A.htm).

## Model Parameters

Symbol           | Units     | JSON   | Description                                                    | Typical Value | Note
-----------------|-----------|--------|----------------------------------------------------------------|---------------|---------------------------------------------------------
$s_\mathrm{f}$   | [integer] | `Flag` | Bus frequency flag                                             | 1             | Above 0 scales the internal voltage by the bus frequency
$L_\mathrm{fm}$  | [-]       | `Lfm`  | Ratio of initial active power to motor power base              | 0.8           |
$R_\mathrm{s}$   | [p.u.]    | `Rs`   | Stator resistance                                              | 0.013         |
$X_\mathrm{s}$   | [p.u.]    | `Xs`   | Stator leakage reactance                                       | 0.067         |
$X_\mathrm{m}$   | [p.u.]    | `Xm`   | Magnetizing reactance                                          | 3.8           |
$R_1$            | [p.u.]    | `R1`   | First cage resistance                                          | 0.009         |
$X_1$            | [p.u.]    | `X1`   | First cage reactance                                           | 0.17          |
$R_2$            | [p.u.]    | `R2`   | Second cage resistance                                         | 0.0           |
$X_2$            | [p.u.]    | `X2`   | Second cage reactance                                          | 0.0           |
$H$              | [s]       | `H`    | Inertia constant                                               | 0.7           |
$E_\mathrm{trq}$ | [-]       | `Etrq` | Load torque speed exponent                                     | 2.0           |
$F_\mathrm{tr1}$ | [-]       | `Ftr1` | Fraction of the motor tripped by the first undervoltage stage  | 0.0           | Must be 0
$F_\mathrm{tr2}$ | [-]       | `Ftr2` | Fraction of the motor tripped by the second undervoltage stage | 0.0           | Must be 0

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  R_\mathrm{s}, R_2, X_2, E_\mathrm{trq} &\ge 0 \\
  X_\mathrm{s}, X_\mathrm{m}, X_1, R_1 &> 0 \\
  R_2, X_2 &> 0 \text{ unless both are zero} \\
  H &> 0 \\
  L_\mathrm{fm} &> 0 \\
  F_\mathrm{tr1} = F_\mathrm{tr2} &= 0
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
  m_\mathrm{f} &= \begin{cases} 1 & s_\mathrm{f} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  S^\mathrm{base} &= -\dfrac{S^\mathrm{sys}}{L_\mathrm{fm}}(V_r I_r + V_i I_i) \text{ at the initial point} \\
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  \Delta X' &= \dfrac{X_\mathrm{m}X_1}{X_\mathrm{m} + X_1} \\
  \Delta X'' &= \dfrac{\Delta X' X_2}{\Delta X' + X_2} \\
  \Delta X &= X_\mathrm{m} - \Delta X' \\
  X'' &= X_\mathrm{s} + \Delta X'' \\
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
-------------------|--------|------------------------------------------|------------------
$\omega$           | [p.u.] | Speed deviation                          | State 1 in Fig. 1
$E'_r$             | [p.u.] | Transient voltage, real component        | State 2 in Fig. 1
$E'_i$             | [p.u.] | Transient voltage, imaginary component   | State 3 in Fig. 1
$E_{\mathrm{k},r}$ | [p.u.] | Second cage voltage, real component      | State 4 in Fig. 1
$E_{\mathrm{k},i}$ | [p.u.] | Second cage voltage, imaginary component | State 5 in Fig. 1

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

```math
\begin{aligned}
  \omega_0 &= 2\pi f_\mathrm{base} \\
  E''_r &= c_1 E'_r + c_2 E_{\mathrm{k},r} \\
  E''_i &= c_1 E'_i + c_2 E_{\mathrm{k},i} \\
  e_r &= E'_r - E_{\mathrm{k},r} - \Delta X' I_{\mathrm{m},i} \\
  e_i &= E'_i - E_{\mathrm{k},i} + \Delta X' I_{\mathrm{m},r} \\
  T_\mathrm{e} &= E''_r I_{\mathrm{m},r} + E''_i I_{\mathrm{m},i} \\
  T_\mathrm{m} &= T_\mathrm{load}|1 + \omega|^{E_\mathrm{trq}} \\
  k_\mathrm{f} &= 1 + m_\mathrm{f}(f - 1)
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
  0 &= -\dot{E}_{\mathrm{k},i} + \dfrac{\omega_0}{\tau_2}e_i + \omega_0\omega E_{\mathrm{k},r}
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_r + k_\mathrm{f} E''_r + R_\mathrm{s}I_{\mathrm{m},r} - X'' I_{\mathrm{m},i} \\
  0 &= -V_i + k_\mathrm{f} E''_i + R_\mathrm{s}I_{\mathrm{m},i} + X'' I_{\mathrm{m},r} \\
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
  a &\leftarrow \tau_2\omega \\
  k_\mathrm{f} &\leftarrow 1 + m_\mathrm{f}(f - 1) \\
  I_{\mathrm{m},i} &\leftarrow -B_\mathrm{sh}V_r - k_\mathrm{base}I_i \\
  I_{\mathrm{m},r} &\leftarrow B_\mathrm{sh}V_i - k_\mathrm{base}I_r \\
  E''_i &\leftarrow \dfrac{1}{k_\mathrm{f}}(V_i - R_\mathrm{s}I_{\mathrm{m},i} - X'' I_{\mathrm{m},r}) \\
  n_i &\leftarrow E''_i + c_1\Delta X' I_{\mathrm{m},r} \\
  E''_r &\leftarrow \dfrac{1}{k_\mathrm{f}}(V_r - R_\mathrm{s}I_{\mathrm{m},r} + X'' I_{\mathrm{m},i}) \\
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
