# **Classical Generator Model (GENCLS)**

GENCLS is the 2nd order synchronous machine model: a constant transient EMF
behind the transient reactance. See the
[General Synchronous Machine Model](../README.md) for general synchronous
machine information.

## Notes

- No field dynamics: the `efd` input is the EMF behind $X'_d$ and is held
  constant when unconnected.
- No saliency and no saturation.

## Model Parameters

Symbol            | Units  | JSON  | Description                     | Typical Value | Note
------------------|--------|-------|---------------------------------|---------------|---------------
$S^\mathrm{base}$ | [MVA]  | `mva` | GENCLS component power base     | 100.0         |
$H$               | [s]    | `H`   | Rotor inertia                   | 3.0           |
$D$               | [p.u.] | `D`   | Damping coefficient             | 0.0           |
$R_\mathrm{a}$    | [p.u.] | `Ra`  | Armature resistance             | 0.0           | Component base
$X'_d$            | [p.u.] | `Xdp` | Direct-axis transient reactance | 0.2           | Component base

### Parameter Validation

None.

### Model Derived Parameters

```math
\begin{aligned}
  G
    &= \dfrac{R_\mathrm{a}}{R_\mathrm{a}^2+(X'_d)^2} \\
  B
    &= -\dfrac{X'_d}{R_\mathrm{a}^2+(X'_d)^2} \\
  k_\mathrm{base}
    &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}}
\end{aligned}
```

Multiplying by $k_\mathrm{base}$ converts system base to component base.
$S^\mathrm{sys}$ and $S^\mathrm{base}$ are stored in VA; $f^\mathrm{sys}$ is
the system frequency base in Hz.

## Model Ports

Name    | Port   | Description
--------|--------|-----------------------------------------------------------
`bus`   | Bus    | Terminal bus voltage
`pmech` | Input  | Optional mechanical power input, constant when unconnected
`efd`   | Input  | Optional field voltage input, constant when unconnected
`speed` | Output | Machine speed deviation
`pelec` | Output | Optional electrical power output on system base
`ir`    | Output | Optional real terminal current on system base
`ii`    | Output | Optional imaginary terminal current on system base

## Model Variables

### Internal Variables

#### Differential

Symbol   | Units  | Description     | Note
---------|--------|-----------------|---------------------------------------
$\delta$ | [rad]  | Rotor angle     |
$\omega$ | [p.u.] | Speed deviation | Exported through `speed` when assigned

#### Algebraic

Symbol         | Units  | Description       | Note
---------------|--------|-------------------|---------------
$T_\mathrm{e}$ | [p.u.] | Electrical torque | Component base

### External Variables

#### Differential

None.

#### Algebraic

Symbol          | Units  | Description                           | Note
----------------|--------|---------------------------------------|-------------------------------------------
$V_\mathrm{r}$  | [p.u.] | Terminal voltage, real component      | Bus input
$V_\mathrm{i}$  | [p.u.] | Terminal voltage, imaginary component | Bus input
$P_\mathrm{m}$  | [p.u.] | Mechanical power                      | Optional signal port `pmech`; system base
$E_\mathrm{fd}$ | [p.u.] | Field voltage                         | Optional signal port `efd`; component base

## Model Equations

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot\delta + 2\pi f^\mathrm{sys}\omega \\
  0 &= -\dot\omega + \dfrac{1}{2H}\left(\dfrac{k_\mathrm{base}P_\mathrm{m}-D\omega}{1+\omega}-T_\mathrm{e}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -T_\mathrm{e} + GE_\mathrm{fd}^2 - E_\mathrm{fd}[(GV_\mathrm{r}-BV_\mathrm{i})\cos(\delta)+(BV_\mathrm{r}+GV_\mathrm{i})\sin(\delta)]
\end{aligned}
```

### External Equations

```math
\begin{aligned}
 I_\mathrm{r} &= E_\mathrm{fd}(G\cos(\delta)-B\sin(\delta)) - GV_\mathrm{r} + BV_\mathrm{i} \\
 I_\mathrm{i} &= E_\mathrm{fd}(B\cos(\delta)+G\sin(\delta)) - BV_\mathrm{r} - GV_\mathrm{i} \\
  \Delta I^\mathrm{bus}_\mathrm{r} &\mathrel{+}= \dfrac{I_\mathrm{r}}{k_\mathrm{base}} \\
  \Delta I^\mathrm{bus}_\mathrm{i} &\mathrel{+}= \dfrac{I_\mathrm{i}}{k_\mathrm{base}} \\
  P_\mathrm{e} &= \dfrac{1}{k_\mathrm{base}}(V_\mathrm{r}I_\mathrm{r} + V_\mathrm{i}I_\mathrm{i})
\end{aligned}
```

## Initialization

### Initial Values

Symbol          | Units     | JSON         | Description                           | Default
----------------|-----------|--------------|---------------------------------------|--------
$I_\mathrm{r}$  | [p.u.]    | `ir`         | Real current into the bus             | 0.0
$I_\mathrm{i}$  | [p.u.]    | `ii`         | Imaginary current into the bus        | 0.0
—               | [boolean] | `in_service` | Service status                        | `true`
$P_\mathrm{m}$  | [p.u.]    | `pmech`      | Mechanical power                      |
$E_\mathrm{fd}$ | [p.u.]    | `efd`        | Internal transient EMF (machine base) |
$\omega$        | [p.u.]    | `speed`      | Machine speed deviation               | 0.0
$P_\mathrm{e}$  | [p.u.]    | `pelec`      | Electrical power output               |

### Input Initialization

```math
\begin{aligned}
  V_\mathrm{r}, V_\mathrm{i}
    &\leftarrow \text{terminal-bus voltage} \\
  \text{ir}, \text{ii}
    &\leftarrow \text{state terminal current on system base} \\
  P_\mathrm{m}
    &\leftarrow \text{state mechanical power on system base} \\
  E_\mathrm{fd}
    &\leftarrow \text{state field voltage}
\end{aligned}
```

### Internal Initialization

All internal derivatives are initialized to zero.

```math
\begin{aligned}
  I_\mathrm{r}
    &\leftarrow k_\mathrm{base}\,\text{ir} \\
  I_\mathrm{i}
    &\leftarrow k_\mathrm{base}\,\text{ii} \\
  \delta
    &\leftarrow \text{arg}[V_\mathrm{r}+jV_\mathrm{i}+(R_\mathrm{a}+jX'_d)(I_\mathrm{r}+jI_\mathrm{i})] \\
  \omega
    &\leftarrow 0 \\
  T_\mathrm{e}
    &\leftarrow V_\mathrm{r}I_\mathrm{r}+V_\mathrm{i}I_\mathrm{i}+R_\mathrm{a}(I_\mathrm{r}^2+I_\mathrm{i}^2)
\end{aligned}
```

### Output Initialization

The machine computes its initial electrical power from the
[external equations](#external-equations).

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|-----------------------------------------------------------------
`ir`    | [p.u.] | Terminal current, real component      | System base; oriented leaving the machine
`ii`    | [p.u.] | Terminal current, imaginary component | System base; oriented leaving the machine
`p`     | [p.u.] | Active power                          | System base; $V_\mathrm{r}I_\mathrm{r}+V_\mathrm{i}I_\mathrm{i}$
`q`     | [p.u.] | Reactive power                        | System base; $V_\mathrm{i}I_\mathrm{r}-V_\mathrm{r}I_\mathrm{i}$
`delta` | [rad]  | Rotor angle                           |
`omega` | [p.u.] | Speed deviation                       | $\omega=0$ at synchronous speed
`speed` | [p.u.] | Per-unit machine speed                | $1+\omega$
