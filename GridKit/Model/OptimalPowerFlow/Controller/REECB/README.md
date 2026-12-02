# REECB

Steady state of the PhasorDynamics
[REECB](../../../PhasorDynamics/Controller/REECB/README.md) inside its voltage
band with no reactive-current injection: the references that the current
commands of its converter require.

## Model Parameters

Symbol            | Units     | Data     | Description                                      | Typical Value | Note
------------------|-----------|----------|--------------------------------------------------|---------------|---------------
$S^\mathrm{base}$ | [MVA]     | `mva`    | REECB component power base                       | 100.0         | Default 0
$s_\mathrm{pf}$   | [boolean] | `PfFlag` | Power-factor control selector                    | `false`       | Default false
$s_V$             | [boolean] | `VFlag`  | Voltage-reference selector under $s_Q$           | `false`       | Default false
$s_Q$             | [boolean] | `QFlag`  | Reactive-path selector                           | `false`       | Default false
$V_\mathrm{dip}$  | [p.u.]    | `Vdip`   | Low-voltage threshold for the voltage-band gate  | 0.85          | Default 0.85
$V_\mathrm{up}$   | [p.u.]    | `Vup`    | High-voltage threshold for the voltage-band gate | 1.15          | Default 1.15
$Q^{\max}$        | [p.u.]    | `Qmax`   | Maximum reactive-power control output            | 0.436         | Default 0.436
$Q^{\min}$        | [p.u.]    | `Qmin`   | Minimum reactive-power control output            | -0.436        | Default -0.436
$V^{\max}$        | [p.u.]    | `Vmax`   | Maximum voltage-control output                   | 1.1           | Default 1.1
$V^{\min}$        | [p.u.]    | `Vmin`   | Minimum voltage-control output                   | 0.9           | Default 0.9
$P^{\max}$        | [p.u.]    | `Pmax`   | Maximum active-power order                       | 1             | Default 1
$P^{\min}$        | [p.u.]    | `Pmin`   | Minimum active-power order                       | 0             | Default 0
$I^{\max}$        | [p.u.]    | `Imax`   | Maximum converter current                        | 1.3           | Default 1.3

The reference of the reactive-current injection is the solved terminal voltage,
so `Vref0` is not a parameter.

### Parameter Validation

- $S^\mathrm{base} > 0$
- $V_\mathrm{dip} < V_\mathrm{up}$
- $Q^{\min} \le Q^{\max}$
- $V^{\min} \le V^{\max}$
- $P^{\min} \le P^{\max}$
- $I^{\max} > 0$

### Model Derived Parameters

```math
\begin{aligned}
s_\mathrm{pf}^\mathrm{off} &= 1 - s_\mathrm{pf} \\
s_Q^\mathrm{off} &= 1 - s_Q \\
s_Q^\mathrm{PI} &= s_Q s_V \\
s_V^\mathrm{ref} &= s_Q (1 - s_V) \\
s_Q^\mathrm{ref} &= 1 - s_V^\mathrm{ref} \\
k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}}
\end{aligned}
```

## Model Ports

Name    | Port   | Description
--------|--------|---------------------------------------------
`bus`   | Bus    | Terminal bus
`ipcmd` | Signal | Active-current command of the converter
`iqcmd` | Signal | Reactive-current command of the converter
`pe`    | Signal | Active-power feedback
`qgen`  | Signal | Reactive-power feedback
`qext`  | Signal | Volt/VAr reference, given

## Model Variables

### Internal Variables

Symbol              | Units  | Description                  | Note
--------------------|--------|------------------------------|-------------------------------------------------
$V_T$               | [p.u.] | Terminal voltage magnitude   |
$P^\mathrm{ref}$    | [p.u.] | Active-power reference       | Component base
$Q^\mathrm{ext}$    | [p.u.] | Volt/VAr reference           | System base; a voltage in direct-voltage mode
$\phi^\mathrm{ref}$ | [rad]  | Power-factor angle reference |

### External Variables

Symbol             | Units  | Description              | Note
-------------------|--------|--------------------------|------------------------------------
$V_\mathrm{r}$     | [p.u.] | Real voltage             | Owned by the bus
$V_\mathrm{i}$     | [p.u.] | Imaginary voltage        | Owned by the bus
$I_p^\mathrm{cmd}$ | [p.u.] | Active-current command   | System base; owned by the converter
$I_q^\mathrm{cmd}$ | [p.u.] | Reactive-current command | System base; owned by the converter
$P_\mathrm{e}$     | [p.u.] | Active-power feedback    | System base; owned by the converter
$Q^\mathrm{gen}$   | [p.u.] | Reactive-power feedback  | System base; owned by the converter

## Model Equations

### Objective

None.

### Internal Constraints

With the reactive power that the selected reactive path holds,

```math
\begin{aligned}
Q^\mathrm{target} &= s_Q^\mathrm{off} k_\mathrm{base} V_T I_q^\mathrm{cmd} + s_Q^\mathrm{PI} k_\mathrm{base} Q^\mathrm{gen}
\end{aligned}
```

#### Equality

```math
\begin{aligned}
0 &= -V_T^2 + V_\mathrm{r}^2 + V_\mathrm{i}^2 \\
0 &= -P^\mathrm{ref} + k_\mathrm{base} V_T I_p^\mathrm{cmd} \\
0 &= -Q^\mathrm{ext} + s_V^\mathrm{ref} V_T + \dfrac{1}{k_\mathrm{base}} s_Q^\mathrm{ref} s_\mathrm{pf}^\mathrm{off} Q^\mathrm{target} \\
0 &= -s_\mathrm{pf}^\mathrm{off} \phi^\mathrm{ref} + s_\mathrm{pf} \left(-Q^\mathrm{target} + k_\mathrm{base} P_\mathrm{e} \tan(\phi^\mathrm{ref})\right)
\end{aligned}
```

#### Inequality

Both current priorities hold the commands inside the same circle:

```math
\begin{aligned}
k_\mathrm{base}^2 \left((I_p^\mathrm{cmd})^2 + (I_q^\mathrm{cmd})^2\right) &\le (I^{\max})^2 \\
\max(V_\mathrm{dip}, 0.01) &\le V_T \le V_\mathrm{up} \\
\max(P^{\min}, 0) &\le P^\mathrm{ref} \le P^{\max} \\
-\dfrac{1}{2} \pi &\le \phi^\mathrm{ref} \le \dfrac{1}{2} \pi
\end{aligned}
```

With $s_Q$:

```math
\begin{aligned}
V^{\min} &\le V_T \le V^{\max}
\end{aligned}
```

With $s_Q$ and $s_V$:

```math
\begin{aligned}
Q^{\min} &\le k_\mathrm{base} Q^\mathrm{gen} \le Q^{\max}
\end{aligned}
```

### External Constraints

None.

## Initialization

```math
\begin{aligned}
V_T &\leftarrow 1 \\
P^\mathrm{ref} &\leftarrow 0 \\
Q^\mathrm{ext} &\leftarrow 0 \\
\phi^\mathrm{ref} &\leftarrow 0
\end{aligned}
```
