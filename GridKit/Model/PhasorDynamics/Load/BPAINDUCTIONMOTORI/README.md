# BPAINDUCTIONMOTORI

BPAINDUCTIONMOTORI is the PowerWorld model BPA INDUCTION MOTOR I, an induction
motor load with a steady-state equivalent circuit and one state, the speed.

## Notes

- PowerWorld lists no parameters and no swing equation. The parameters are
  those of Fig. 1 with a power base, and $E_\mathrm{MWS}$ is the stored energy
  at synchronous speed.
- The model follows the steady-state circuit of Fig. 1, without rotor flux
  transients.
- The constant part of the load torque keeps its sign, so a stalled motor can
  turn backward.
- $T_\mathrm{load}$ and $C$ are the $T_O$ and $C$ of Fig. 1. The load torque
  polynomial is 1 at the initial speed.
- The diagram prints $\omega = 1 - \omega$; the model uses the speed $1 +
  \omega = 1 - s$.
- The state file gives the shunt susceptance `bsh` and the initial `speed`.
  $B_\mathrm{sh}$ supplies the difference between the initial and motor
  reactive power.

## Block Diagram

![BPAINDUCTIONMOTORI load block diagram](../../../../../docs/Figures/PhasorDynamics/BPAINDUCTIONMOTORI/diagram.png)

Figure 1: BPAINDUCTIONMOTORI load model. Figure courtesy of the
[PowerWorld BPAINDUCTIONMOTORI model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Load%20Characteristic%20BPA%20INDUCTION%20MOTOR%20I.htm).

## Model Parameters

Symbol            | Units  | JSON   | Description                        | Typical Value | Note
------------------|--------|--------|------------------------------------|---------------|-----
$S^\mathrm{base}$ | [MVA]  | `mva`  | Component power base               | 100.0         |
$R_\mathrm{s}$    | [p.u.] | `Rs`   | Stator resistance                  | 0.013         |
$X_\mathrm{s}$    | [p.u.] | `Xs`   | Stator leakage reactance           | 0.067         |
$X_\mathrm{m}$    | [p.u.] | `Xm`   | Magnetizing reactance              | 3.8           |
$R_\mathrm{r}$    | [p.u.] | `Rr`   | Rotor resistance                   | 0.009         |
$X_\mathrm{r}$    | [p.u.] | `Xr`   | Rotor leakage reactance            | 0.17          |
$E_\mathrm{MWS}$  | [MW s] | `Emws` | Stored energy at synchronous speed | 70.0          |
$A$               | [-]    | `A`    | Quadratic load torque coefficient  | 1.0           |
$B$               | [-]    | `B`    | Linear load torque coefficient     | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  S^\mathrm{base} &> 0 \\
  R_\mathrm{s} &\ge 0 \\
  X_\mathrm{s}, X_\mathrm{m}, X_\mathrm{r}, R_\mathrm{r} &> 0 \\
  E_\mathrm{MWS} &> 0
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  H &= \dfrac{E_\mathrm{MWS}}{S^\mathrm{base}}
\end{aligned}
```

## Model Ports

Name  | Port | Init  | Description
------|------|-------|---------------------
`bus` | Bus  | Known | Terminal bus voltage

## Model Variables

### Internal Variables

#### Differential

Symbol   | Units  | Description     | Note
---------|--------|-----------------|-----
$\omega$ | [p.u.] | Speed deviation |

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
  E_r &= V_r - R_\mathrm{s}I_{\mathrm{m},r} + X_\mathrm{s}I_{\mathrm{m},i} \\
  E_i &= V_i - R_\mathrm{s}I_{\mathrm{m},i} - X_\mathrm{s}I_{\mathrm{m},r} \\
  I_{\mathrm{r},r} &= I_{\mathrm{m},r} - \dfrac{E_i}{X_\mathrm{m}} \\
  I_{\mathrm{r},i} &= I_{\mathrm{m},i} + \dfrac{E_r}{X_\mathrm{m}} \\
  T_\mathrm{e} &= E_r I_{\mathrm{r},r} + E_i I_{\mathrm{r},i} \\
  T_\mathrm{m} &= T_\mathrm{load}\left[A(1 + \omega)^2 + B(1 + \omega) + C\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{\omega} + \dfrac{1}{2H}(T_\mathrm{e} - T_\mathrm{m})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= \omega E_r + R_\mathrm{r}I_{\mathrm{r},r} + \omega X_\mathrm{r}I_{\mathrm{r},i} \\
  0 &= \omega E_i + R_\mathrm{r}I_{\mathrm{r},i} - \omega X_\mathrm{r}I_{\mathrm{r},r} \\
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
  I_{\mathrm{m},i} &\leftarrow -B_\mathrm{sh}V_r - k_\mathrm{base}I_i \\
  I_{\mathrm{m},r} &\leftarrow B_\mathrm{sh}V_i - k_\mathrm{base}I_r \\
  C &\leftarrow 1 - A(1 + \omega)^2 - B(1 + \omega) \\
  E_i &\leftarrow V_i - R_\mathrm{s}I_{\mathrm{m},i} - X_\mathrm{s}I_{\mathrm{m},r} \\
  E_r &\leftarrow V_r - R_\mathrm{s}I_{\mathrm{m},r} + X_\mathrm{s}I_{\mathrm{m},i} \\
  I_{\mathrm{r},i} &\leftarrow I_{\mathrm{m},i} + \dfrac{E_r}{X_\mathrm{m}} \\
  I_{\mathrm{r},r} &\leftarrow I_{\mathrm{m},r} - \dfrac{E_i}{X_\mathrm{m}} \\
  T_\mathrm{e} &\leftarrow E_r I_{\mathrm{r},r} + E_i I_{\mathrm{r},i} \\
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
