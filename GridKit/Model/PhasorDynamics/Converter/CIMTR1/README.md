# CIMTR1

CIMTR1 is a single- or double-cage induction generator with stator resistance,
rotor flux dynamics, saturation, and its own swing equation.

## Notes

- Source: [PowerWorld CIMTR1 model
  reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Machine%20Model%20CIMTR1.htm).
- PowerWorld publishes no diagram; the equations are those of CIMTR3 with the
  stator resistance `Ra`.
- `Tpp` = 0 or `Xpp` = 0 selects a single cage.
- Fig. 1 of CIM5 crosses the saturation terms: $E''_i$ enters the $E'_r$ sum
  and $E''_r$ the $E'_i$ sum. The model takes them in phase with $E''$, as a
  reduced $X_\mathrm{m}$ gives.
- The state file gives the shunt susceptance `bsh`. $B_\mathrm{sh}$ supplies
  the difference between the initial and machine reactive power.
- `Switch` must be 0; PowerWorld does not document other values.

## Model Parameters

Symbol            | Units     | JSON     | Description                             | Typical Value | Note
------------------|-----------|----------|-----------------------------------------|---------------|------------------------
$S^\mathrm{base}$ | [MVA]     | `mva`    | Component power base                    | 100.0         |
$T'$              | [s]       | `Tp`     | Transient rotor time constant           | 0.85          |
$T''$             | [s]       | `Tpp`    | Sub-transient rotor time constant       | 0.0           | 0 selects a single cage
$H$               | [s]       | `H`      | Inertia constant                        | 3.5           |
$X$               | [p.u.]    | `X`      | Synchronous reactance                   | 3.9           |
$X'$              | [p.u.]    | `Xp`     | Transient reactance                     | 0.18          |
$X''$             | [p.u.]    | `Xpp`    | Sub-transient reactance                 | 0.0           | 0 selects a single cage
$X_\ell$          | [p.u.]    | `Xl`     | Stator leakage reactance                | 0.1           |
$E_1$             | [p.u.]    | `E1`     | First saturation voltage                | 1.0           |
$S_E(E_1)$        | [p.u.]    | `SE1`    | Saturation factor at the first voltage  | 0.03          |
$E_2$             | [p.u.]    | `E2`     | Second saturation voltage               | 1.2           |
$S_E(E_2)$        | [p.u.]    | `SE2`    | Saturation factor at the second voltage | 0.18          |
$s$               | [integer] | `Switch` | Switch                                  | 0             | Must be 0
$R_\mathrm{a}$    | [p.u.]    | `Ra`     | Stator resistance                       | 0.01          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  S^\mathrm{base} &> 0 \\
  T'', X'', X_\ell, S_E(E_1), S_E(E_2), R_\mathrm{a} &\ge 0 \\
  T' &> 0 \\
  H &> 0 \\
  X_\ell < X' &< X \\
  X_\ell < X'' &\le X' \quad \text{if } T'' > 0,\ X'' > 0 \\
  s &= 0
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
  G &= \dfrac{R_\mathrm{a}}{R_\mathrm{a}^2 + X_\mathrm{s}^2} \\
  B &= -\dfrac{X_\mathrm{s}}{R_\mathrm{a}^2 + X_\mathrm{s}^2} \\
  C &= \sqrt{\dfrac{E_2 S_E(E_2)}{E_1 S_E(E_1)}} \\
  S_A &= \dfrac{C E_1 - E_2}{C - 1} \\
  S_B &= \dfrac{E_1 S_E(E_1)}{(E_1 - S_A)^2}
\end{aligned}
```

The second cage voltage $E_\mathrm{k}$ has no effect with a single cage, where
$c_2 = 0$.

A zero saturation value at one point places $S_A$ at that point.

## Model Ports

Name      | Port   | Init  | Description
----------|--------|-------|--------------------------------------
`bus`     | Bus    | Known | Terminal bus voltage
`pmech`   | Input  | Known | Mechanical power
`speed`   | Output | Known | Machine speed deviation
`ir`      | Output | Known | Terminal current, real component
`ii`      | Output | Known | Terminal current, imaginary component
`pbranch` | Output | Known | Active power into the bus
`qbranch` | Output | Known | Reactive power into the bus

## Model Variables

### Internal Variables

#### Differential

Symbol             | Units  | Description                              | Note
-------------------|--------|------------------------------------------|-----------------------------------
$E'_r$             | [p.u.] | Transient voltage, real component        | State 1
$E'_i$             | [p.u.] | Transient voltage, imaginary component   | State 2
$E_{\mathrm{k},r}$ | [p.u.] | Second cage voltage, real component      | State 3
$E_{\mathrm{k},i}$ | [p.u.] | Second cage voltage, imaginary component | State 4
$\omega$           | [p.u.] | Speed deviation                          | State 5; published through `speed`

#### Algebraic

Symbol          | Units  | Description                           | Note
----------------|--------|---------------------------------------|-----------------------------------------
$I_r$           | [p.u.] | Terminal current, real component      | System base; published through `ir`
$I_i$           | [p.u.] | Terminal current, imaginary component | System base; published through `ii`
$P^\mathrm{br}$ | [p.u.] | Active power into the bus             | System base; published through `pbranch`
$Q^\mathrm{br}$ | [p.u.] | Reactive power into the bus           | System base; published through `qbranch`

### External Variables

#### Differential

None.

#### Algebraic

Symbol         | Units  | Description                           | Note
---------------|--------|---------------------------------------|---------------------------------
$V_r$          | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$          | [p.u.] | Terminal voltage, imaginary component | Bus input
$P_\mathrm{m}$ | [p.u.] | Mechanical power                      | Signal port `pmech`; system base

## Model Equations

Functions: [`qramp`](../../../../CommonMath.md#quadratic-ramp).

```math
\begin{aligned}
  \omega_0 &= 2\pi f_\mathrm{base} \\
  E''_r &= c_1 E'_r + c_2 E_{\mathrm{k},r} \\
  E''_i &= c_1 E'_i + c_2 E_{\mathrm{k},i} \\
  I_{\mathrm{g},r} &= G(E''_r - V_r) - B(E''_i - V_i) \\
  I_{\mathrm{g},i} &= B(E''_r - V_r) + G(E''_i - V_i) \\
  E'' &= \sqrt{(E''_r)^2 + (E''_i)^2} \\
  k_\mathrm{sat} &= \dfrac{S_B}{E''}\,\text{qramp}(E'' - S_A) \\
  e_r &= E'_r - E_{\mathrm{k},r} + \Delta X' I_{\mathrm{g},i} \\
  e_i &= E'_i - E_{\mathrm{k},i} - \Delta X' I_{\mathrm{g},r} \\
  T_\mathrm{e} &= E''_r I_{\mathrm{g},r} + E''_i I_{\mathrm{g},i}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{E}'_r - \dfrac{1}{T'}\left[E'_r - \Delta X(I_{\mathrm{g},i} - g e_r) + k_\mathrm{sat}E''_r\right] - \omega_0\omega E'_i \\
  0 &= -\dot{E}'_i - \dfrac{1}{T'}\left[E'_i + \Delta X(I_{\mathrm{g},r} + g e_i) + k_\mathrm{sat}E''_i\right] + \omega_0\omega E'_r \\
  0 &= -\dot{E}_{\mathrm{k},r} + \dfrac{1}{T_\mathrm{k}}e_r - \omega_0\omega E_{\mathrm{k},i} \\
  0 &= -\dot{E}_{\mathrm{k},i} + \dfrac{1}{T_\mathrm{k}}e_i + \omega_0\omega E_{\mathrm{k},r} \\
  0 &= -\dot{\omega} + \dfrac{1}{2H}\left(\dfrac{k_\mathrm{base}P_\mathrm{m}}{1 + \omega} - T_\mathrm{e}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{base} I_r + I_{\mathrm{g},r} + B_\mathrm{sh}V_i \\
  0 &= -k_\mathrm{base} I_i + I_{\mathrm{g},i} - B_\mathrm{sh}V_r \\
  0 &= -P^\mathrm{br} + V_r I_r + V_i I_i \\
  0 &= -Q^\mathrm{br} + V_i I_r - V_r I_i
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
$P^\mathrm{br}$ | [p.u.] | `pbranch`    | Active power into the bus                                      |
$Q^\mathrm{br}$ | [p.u.] | `qbranch`    | Reactive power into the bus                                    |
$P_\mathrm{m}$  | [p.u.] | `pmech`      | Mechanical power                                               | 0.0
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
  E''_i &\leftarrow V_i + R_\mathrm{a}I_{\mathrm{g},i} + X_\mathrm{s} I_{\mathrm{g},r} \\
  n_i &\leftarrow E''_i - c_1\Delta X' I_{\mathrm{g},r} \\
  E''_r &\leftarrow V_r + R_\mathrm{a}I_{\mathrm{g},r} - X_\mathrm{s} I_{\mathrm{g},i} \\
  n_r &\leftarrow E''_r + c_1\Delta X' I_{\mathrm{g},i} \\
  E_{\mathrm{k},i} &\leftarrow \dfrac{n_i + c_1 a n_r}{1 + c_1^2 a^2} \\
  E_{\mathrm{k},r} &\leftarrow \dfrac{n_r - c_1 a n_i}{1 + c_1^2 a^2} \\
  E'_i &\leftarrow E_{\mathrm{k},i} - a E_{\mathrm{k},r} + \Delta X' I_{\mathrm{g},r} \\
  E'_r &\leftarrow E_{\mathrm{k},r} + a E_{\mathrm{k},i} - \Delta X' I_{\mathrm{g},i}
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|------------------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | $P^\mathrm{br}$ (system base)
`q`     | [p.u.] | Reactive power into the bus           | $Q^\mathrm{br}$ (system base)
`speed` | [p.u.] | Speed deviation                       | $\omega$
