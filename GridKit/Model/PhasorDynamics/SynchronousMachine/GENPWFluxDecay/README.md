# GENPWFluxDecay

GENPWFluxDecay is a third-order synchronous machine model with field flux decay
on the direct axis, no rotor winding on the quadrature axis, and saturation of
the transient flux.

## Notes

- Source: [PowerWorld GENPWFluxDecay model
  reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Machine%20Model%20GENPWFluxDecay.htm).
- PowerWorld documents only the parameters; the equations are the standard
  flux-decay model with the saturation of GENSAL.
- $D$ represents the damping of the amortisseur windings.

## Model Parameters

Symbol            | Units     | JSON                       | Description                                      | Typical Value | Note
------------------|-----------|----------------------------|--------------------------------------------------|---------------|------------------------------------------------------
$H$               | [s]       | `H`                        | Rotor inertia constant                           | 3.0           |
$D$               | [p.u.]    | `D`                        | Damping coefficient                              | 2.0           |
$R_\mathrm{a}$    | [p.u.]    | `Ra`                       | Stator resistance                                | 0.0           |
$T'_{d0}$         | [s]       | `Tdop`                     | Open circuit direct axis transient time constant | 7.0           |
$X_d$             | [p.u.]    | `Xd`                       | Direct axis synchronous reactance                | 1.8           |
$X'_{d}$          | [p.u.]    | `Xdp`                      | Direct axis transient reactance                  | 0.3           |
$X_q$             | [p.u.]    | `Xq`                       | Quadrature axis synchronous reactance            | 1.7           |
$S_{10}$          | [p.u.]    | `S10`                      | Saturation factor at 1.0 pu flux                 | 0.0           |
$S_{12}$          | [p.u.]    | `S12`                      | Saturation factor at 1.2 pu flux                 | 0.0           |
$s_\mathrm{ign}$  | [boolean] | `IgnoreStatorVoltageSpeed` | Speed-effect flag                                | `false`       | true: the stator voltage does not depend on the speed
$S^\mathrm{base}$ | [MVA]     | `mva`                      | Machine power base                               | 100.0         |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T'_{d0}\} \\
  S^\mathrm{base} &> 0 \\
  R_\mathrm{a}, S_{10}, S_{12} &\ge 0 \\
  s_\mathrm{ign} &\in \{0, 1\} \\
  H &> 0 \\
  0 < X'_d &\le X_d \\
  0 &< X_q \\
  S_{10} &< S_{12} \text{ unless both are zero}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  S_A &= \dfrac{1.2\sqrt{S_{10}/S_{12}} - 1}{\sqrt{S_{10}/S_{12}} - 1} \\
  S_B &= \dfrac{S_{12}}{(1.2 - S_A)^2} \\
  k_\omega &= 1 - s_\mathrm{ign}
\end{aligned}
```

## Model Ports

Name    | Port   | Init  | Description
--------|--------|-------|-------------------------------------
`bus`   | Bus    | Known | Terminal bus voltage
`pmech` | Input  | Known | Mechanical power input
`efd`   | Input  | Known | Field-voltage input
`speed` | Output | Known | Machine speed deviation
`ifd`   | Output | Known | Machine field current
`pelec` | Output | Known | Electrical power output
`ir`    | Output | Known | Terminal-current real component
`ii`    | Output | Known | Terminal-current imaginary component

## Model Variables

### Internal Variables

#### Differential

Symbol   | Units  | Description                       | Note
---------|--------|-----------------------------------|--------------------------
$\delta$ | [rad]  | Rotor angle                       |
$\omega$ | [p.u.] | Speed deviation                   | Published through `speed`
$E'_q$   | [p.u.] | Quadrature axis transient voltage |

#### Algebraic

Symbol           | Units  | Description                           | Note
-----------------|--------|---------------------------------------|------------------------------------------------------------------------------------------------
$k_\mathrm{sat}$ | [p.u.] | Saturation coefficient                |
$T_\mathrm{e}$   | [p.u.] | Electrical torque                     | Machine base
$I_d$            | [p.u.] | Direct axis terminal current          | Machine base
$I_q$            | [p.u.] | Quadrature axis terminal current      | Machine base
$I_r$            | [p.u.] | Terminal current, real component      | System base; published through `ir`
$I_i$            | [p.u.] | Terminal current, imaginary component | System base; published through `ii`
$I_\mathrm{fd}$  | [p.u.] | Field current                         | $L_\mathrm{ad}I_\mathrm{fd}$, equal to $E_\mathrm{fd}$ at steady state; published through `ifd`
$P_\mathrm{e}$   | [p.u.] | Terminal electrical power             | System base; published through `pelec`

### External Variables

#### Differential

None.

#### Algebraic

Symbol          | Units  | Description                           | Note
----------------|--------|---------------------------------------|---------------------------------
$V_r$           | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$           | [p.u.] | Terminal voltage, imaginary component | Bus input
$P_\mathrm{m}$  | [p.u.] | Mechanical power input                | Signal port `pmech`; system base
$E_\mathrm{fd}$ | [p.u.] | Field-voltage input                   | Signal port `efd`

## Model Equations

Functions: [`qramp`](../../../../CommonMath.md#quadratic-ramp).

```math
\begin{aligned}
  V_d^\mathrm{t} &= V_r\sin\delta - V_i\cos\delta \\
  V_q^\mathrm{t} &= V_r\cos\delta + V_i\sin\delta
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{\delta} + 2\pi f_\mathrm{base}\,\omega \\
  0 &= -\dot{\omega} + \dfrac{1}{2H}\left(\dfrac{k_\mathrm{base}P_\mathrm{m} - D\omega}{1 + \omega} - T_\mathrm{e}\right) \\
  0 &= -\dot{E}'_q + \dfrac{1}{T'_{d0}}(E_\mathrm{fd} - I_\mathrm{fd})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{sat} + S_B\,\text{qramp}(E'_q - S_A) \\
  0 &= -T_\mathrm{e} + (E'_q - X'_d I_d)I_q + X_q I_q I_d \\
  0 &= -I_d + k_\mathrm{base}(I_r\sin\delta - I_i\cos\delta) \\
  0 &= -I_q + k_\mathrm{base}(I_r\cos\delta + I_i\sin\delta) \\
  0 &= -V_d^\mathrm{t} - R_\mathrm{a} I_d + X_q I_q \\
  0 &= -V_q^\mathrm{t} + (1 + k_\omega\omega)E'_q - R_\mathrm{a} I_q - X'_d I_d \\
  0 &= -I_\mathrm{fd} + (1 + k_\mathrm{sat})E'_q + (X_d - X'_d)I_d \\
  0 &= -P_\mathrm{e} + V_r I_r + V_i I_i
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
$\omega$        | [p.u.] | `speed`      | Machine speed deviation                                        |
$I_\mathrm{fd}$ | [p.u.] | `ifd`        | Machine field current                                          |
$P_\mathrm{e}$  | [p.u.] | `pelec`      | Electrical power output                                        |
$P_\mathrm{m}$  | [p.u.] | `pmech`      | Mechanical power input                                         | 0.0
$E_\mathrm{fd}$ | [p.u.] | `efd`        | Field-voltage input                                            | 0.0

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
  I^\mathrm{m} &\leftarrow k_\mathrm{base}(I_r + \mathrm{j}I_i) \\
  \delta &\leftarrow \arg\left(V_r + \mathrm{j}V_i + (R_\mathrm{a} + \mathrm{j}X_q)I^\mathrm{m}\right) \\
  I_d &\leftarrow k_\mathrm{base}(I_r\sin\delta - I_i\cos\delta) \\
  I_q &\leftarrow k_\mathrm{base}(I_r\cos\delta + I_i\sin\delta) \\
  V_q^\mathrm{t} &\leftarrow V_r\cos\delta + V_i\sin\delta \\
  E'_q &\leftarrow V_q^\mathrm{t} + R_\mathrm{a}I_q + X'_d I_d \\
  k_\mathrm{sat} &\leftarrow S_B\,\text{qramp}(E'_q - S_A) \\
  T_\mathrm{e} &\leftarrow (E'_q - X'_d I_d)I_q + X_q I_q I_d
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|-----------------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | $P_\mathrm{e}$ (system base)
`q`     | [p.u.] | Reactive power into the bus           | System base
`delta` | [rad]  | Rotor angle                           | $\delta$
`omega` | [p.u.] | Speed deviation                       | $\omega$
`ifd`   | [p.u.] | Field current                         | $I_\mathrm{fd}$
