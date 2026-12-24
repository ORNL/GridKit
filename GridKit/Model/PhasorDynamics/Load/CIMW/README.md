# CIMW

CIMW is a single- or double-cage induction motor load with rotor flux dynamics,
saturation, and a polynomial load torque that is normalized at the initial
speed.

## Notes

- Source: [PowerWorld CIMW model
  reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Load%20Characteristic%20CIMW.htm).
- PowerWorld publishes no diagram; the machine is that of CIM5.
- A single-cage motor uses $R_2 = X_2 = 0$.
- A type 2 double-cage rotor is replaced by its exact parallel equivalent, not
  the approximate conversion in the PowerWorld documentation.
- Fig. 1 of CIM5 crosses the saturation terms: $E''_i$ enters the $E'_r$ sum
  and $E''_r$ the $E'_i$ sum. The model takes them in phase with $E''$, as a
  reduced $X_\mathrm{m}$ gives.
- The state file gives the shunt susceptance `bsh` and the initial `speed`.
  $B_\mathrm{sh}$ supplies the difference between the initial and motor
  reactive power.
- The load torque keeps its sign, so a stalled motor under constant torque
  turns backward.
- PowerWorld lists no parameters; they are those of CIM6 without `C0`, which is
  set so that the load torque polynomial is 1 at the initial speed.
- Undervoltage tripping (`Vi`, `Ti`, `Tb`) is not modeled.

## Model Parameters

Symbol            | Units     | JSON    | Description                                       | Typical Value | Note
------------------|-----------|---------|---------------------------------------------------|---------------|--------------------------------------------------------------
$T$               | [integer] | `IT`    | Rotor circuit type, 1 or 2                        | 1             |
$R_\mathrm{a}$    | [p.u.]    | `Ra`    | Stator resistance                                 | 0.013         |
$X_\mathrm{a}$    | [p.u.]    | `Xa`    | Stator leakage reactance                          | 0.067         |
$X_\mathrm{m}$    | [p.u.]    | `Xm`    | Magnetizing reactance                             | 3.8           |
$R_1$             | [p.u.]    | `R1`    | First cage resistance                             | 0.009         |
$X_1$             | [p.u.]    | `X1`    | First cage reactance                              | 0.17          |
$R_2$             | [p.u.]    | `R2`    | Second cage resistance                            | 0.0           |
$X_2$             | [p.u.]    | `X2`    | Second cage reactance                             | 0.0           |
$E_1$             | [p.u.]    | `E1`    | First saturation voltage                          | 1.0           |
$S_E(E_1)$        | [p.u.]    | `SE1`   | Saturation factor at the first voltage            | 0.0           |
$E_2$             | [p.u.]    | `E2`    | Second saturation voltage                         | 1.2           |
$S_E(E_2)$        | [p.u.]    | `SE2`   | Saturation factor at the second voltage           | 0.0           |
$S^\mathrm{base}$ | [MVA]     | `Mbase` | Motor power base                                  | 0.0           | Zero selects $P_\mathrm{mult}$ times the initial active power
$P_\mathrm{mult}$ | [-]       | `Pmult` | Ratio of motor power base to initial active power | 1.25          |
$H$               | [s]       | `H`     | Inertia constant                                  | 0.7           |
$A$               | [-]       | `A`     | Quadratic load torque coefficient                 | 0.5           |
$B$               | [-]       | `B`     | Linear load torque coefficient                    | 0.2           |
$D$               | [-]       | `D`     | Exponential load torque coefficient               | 0.0           |
$E$               | [-]       | `E`     | Load torque speed exponent                        | 2.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  R_\mathrm{a}, R_2, X_2, S_E(E_1), S_E(E_2), S^\mathrm{base}, E &\ge 0 \\
  T &\in \{1, 2\} \\
  X_\mathrm{a}, X_\mathrm{m}, X_1, R_1 &> 0 \\
  R_2, X_2 &> 0 \text{ unless both are zero} \\
  P_\mathrm{mult} &> 0 \text{ when } S^\mathrm{base} = 0 \\
  H &> 0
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
  r &= \sqrt{(X_1 R_1 + X_1 R_2 + R_1 X_2)^2 - 4 X_1 X_2 R_1 R_2} \\
  \lambda_{1,2} &= \dfrac{X_1 R_1 + X_1 R_2 + R_1 X_2 \mp r}{2 X_1 X_2} \\
  \bar{X}_1 &= \dfrac{r}{R_1 + R_2 - \lambda_1 X_2} \\
  \bar{X}_2 &= \dfrac{r}{\lambda_2 X_2 - R_1 - R_2} \\
  \bar{R}_1 &= \lambda_1 \bar{X}_1 \\
  \bar{R}_2 &= \lambda_2 \bar{X}_2 \\
  \Delta X' &= \dfrac{X_\mathrm{m}\bar{X}_1}{X_\mathrm{m} + \bar{X}_1} \\
  \Delta X'' &= \dfrac{\Delta X' \bar{X}_2}{\Delta X' + \bar{X}_2} \\
  \Delta X &= X_\mathrm{m} - \Delta X' \\
  X'' &= X_\mathrm{a} + \Delta X'' \\
  \tau_1 &= \dfrac{\bar{X}_1 + X_\mathrm{m}}{\bar{R}_1} \\
  \tau_2 &= \dfrac{\bar{X}_2 + \Delta X'}{\bar{R}_2} \\
  c_1 &= \dfrac{\Delta X''}{\Delta X'} \\
  c_2 &= 1 - c_1 \\
  g &= \dfrac{c_2}{\Delta X'} \\
  C &= \sqrt{\dfrac{E_2 S_E(E_2)}{E_1 S_E(E_1)}} \\
  S_A &= \dfrac{C E_1 - E_2}{C - 1} \\
  S_B &= \dfrac{E_1 S_E(E_1)}{(E_1 - S_A)^2}
\end{aligned}
```

Type 1 and single-cage rotors use $\bar{X}_k = X_k$ and $\bar{R}_k = R_k$. A
single-cage rotor uses $\Delta X'' = \Delta X'$ and $\tau_2 = 1$.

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
  T_\mathrm{m} &= T_\mathrm{load}\left[A(1 + \omega)^2 + B(1 + \omega) + C_0 + D|1 + \omega|^E\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{\omega} + \dfrac{1}{2H}(T_\mathrm{e} - T_\mathrm{m}) \\
  0 &= -\dot{E}'_r - \dfrac{\omega_0}{\tau_1}\left[E'_r + \Delta X(I_{\mathrm{m},i} + g e_r) + k_\mathrm{sat}E''_r\right] - \omega_0\omega E'_i \\
  0 &= -\dot{E}'_i - \dfrac{\omega_0}{\tau_1}\left[E'_i - \Delta X(I_{\mathrm{m},r} - g e_i) + k_\mathrm{sat}E''_i\right] + \omega_0\omega E'_r \\
  0 &= -\dot{E}_{\mathrm{k},r} + \dfrac{\omega_0}{\tau_2}e_r - \omega_0\omega E_{\mathrm{k},i} \\
  0 &= -\dot{E}_{\mathrm{k},i} + \dfrac{\omega_0}{\tau_2}e_i + \omega_0\omega E_{\mathrm{k},r}
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_r + E''_r + R_\mathrm{a}I_{\mathrm{m},r} - X'' I_{\mathrm{m},i} \\
  0 &= -V_i + E''_i + R_\mathrm{a}I_{\mathrm{m},i} + X'' I_{\mathrm{m},r} \\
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
  a &\leftarrow \tau_2\omega \\
  I_{\mathrm{m},i} &\leftarrow -B_\mathrm{sh}V_r - k_\mathrm{base}I_i \\
  I_{\mathrm{m},r} &\leftarrow B_\mathrm{sh}V_i - k_\mathrm{base}I_r \\
  E''_i &\leftarrow V_i - R_\mathrm{a}I_{\mathrm{m},i} - X'' I_{\mathrm{m},r} \\
  n_i &\leftarrow E''_i + c_1\Delta X' I_{\mathrm{m},r} \\
  E''_r &\leftarrow V_r - R_\mathrm{a}I_{\mathrm{m},r} + X'' I_{\mathrm{m},i} \\
  n_r &\leftarrow E''_r - c_1\Delta X' I_{\mathrm{m},i} \\
  E_{\mathrm{k},i} &\leftarrow \dfrac{n_i + c_1 a n_r}{1 + c_1^2 a^2} \\
  E_{\mathrm{k},r} &\leftarrow \dfrac{n_r - c_1 a n_i}{1 + c_1^2 a^2} \\
  E'_i &\leftarrow E_{\mathrm{k},i} - a E_{\mathrm{k},r} - \Delta X' I_{\mathrm{m},r} \\
  E'_r &\leftarrow E_{\mathrm{k},r} + a E_{\mathrm{k},i} + \Delta X' I_{\mathrm{m},i} \\
  C_0 &\leftarrow 1 - A(1 + \omega)^2 - B(1 + \omega) - D(1 + \omega)^E \\
  T_\mathrm{e} &\leftarrow E''_r I_{\mathrm{m},r} + E''_i I_{\mathrm{m},i} \\
  T_\mathrm{load} &\leftarrow T_\mathrm{e}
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
