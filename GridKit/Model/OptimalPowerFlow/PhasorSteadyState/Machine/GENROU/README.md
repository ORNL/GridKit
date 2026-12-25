# GENROU

Steady state of the PhasorDynamics [GENROU](../../../../PhasorDynamics/SynchronousMachine/GENROU/README.md).

## Model Parameters

Symbol            | Units  | Data         | Description                             | Note
------------------|--------|--------------|-----------------------------------------|-----
$R_\mathrm{a}$    | [p.u.] | `Ra`         | Winding resistance                      |
$X_d$             | [p.u.] | `Xd`         | Direct axis synchronous reactance       |
$X''_d$           | [p.u.] | `Xdpp`       | Direct axis sub-transient reactance     |
$X_q$             | [p.u.] | `Xq`         | Quadrature axis synchronous reactance   |
$X''_q$           | [p.u.] | `Xqpp`       | Quadrature axis sub-transient reactance |
$X_\ell$          | [p.u.] | `Xl`         | Stator leakage reactance                |
$S_{10}$          | [p.u.] | `S10`        | Saturation factor at 1.0 p.u. flux      |
$S_{12}$          | [p.u.] | `S12`        | Saturation factor at 1.2 p.u. flux      |
$S^\mathrm{base}$ | [MVA]  | `mva`        | Machine power base                      |
$u$               | [-]    | `in_service` | Service status                          | State entry

### Parameter Validation

- $S^\mathrm{base} > 0$
- $X_d \ne X_\ell$
- $X''_d = X''_q$
- $S_{10} = S_{12} = 0$ or $0 \le S_{10} < S_{12}$

### Model Derived Parameters

$S_A$, $S_B$, and $X_{qd}$ as in the PhasorDynamics model. The system base is
$S^\mathrm{sys}$.

## Model Ports

Name    | Port   | Description
--------|--------|------------------------------------
`bus`   | Bus    | Terminal bus
`pmech` | Input  | Mechanical power on the system base
`efd`   | Input  | Field voltage
`speed` | Output | Speed deviation, zero at rest

## Model Variables

### Internal Variables

Symbol           | Units  | Description                       | Note
-----------------|--------|-----------------------------------|--------
$\omega$         | [p.u.] | Speed deviation                   | `speed`
$P$              | [p.u.] | Active power on the system base   |
$Q$              | [p.u.] | Reactive power on the system base |
$k_\mathrm{sat}$ | [-]    | Saturation                        |

### External Variables

Symbol                         | Units  | Description                         | Note
-------------------------------|--------|-------------------------------------|--------
$V_\mathrm{r}$, $V_\mathrm{i}$ | [p.u.] | Bus voltage                         | `bus`
$P_\mathrm{m}$                 | [p.u.] | Mechanical power on the system base | `pmech`
$E_\mathrm{fd}$                | [p.u.] | Field voltage                       | `efd`

## Model Equations

Smooth function: [$q$](../../../../../CommonMath.md#quadratic-ramp).

With $|V| = \sqrt{V_\mathrm{r}^2 + V_\mathrm{i}^2}$, the current into the bus on
the machine base, in the frame of the terminal voltage, is

```math
\begin{aligned}
I_\mathrm{r} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \dfrac{u P}{|V|} \\
I_\mathrm{i} &= -\dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \dfrac{u Q}{|V|}
\end{aligned}
```

The sub-transient flux $\psi''$ and the phasor $E$ on the quadrature axis are

```math
\begin{aligned}
\psi''_\mathrm{r} &= |V| + R_\mathrm{a} I_\mathrm{r} - X''_q I_\mathrm{i} \\
\psi''_\mathrm{i} &= R_\mathrm{a} I_\mathrm{i} + X''_q I_\mathrm{r} \\
k'_\mathrm{sat} &= 1 + X_{qd} k_\mathrm{sat} \\
X_{\mathrm{sat},\delta} &= k'_\mathrm{sat} X''_d + X_q - X''_q \\
E_\mathrm{r} &= k'_\mathrm{sat} (|V| + R_\mathrm{a} I_\mathrm{r}) - X_{\mathrm{sat},\delta} I_\mathrm{i} \\
E_\mathrm{i} &= k'_\mathrm{sat} R_\mathrm{a} I_\mathrm{i} + X_{\mathrm{sat},\delta} I_\mathrm{r}
\end{aligned}
```

With $|E| = \sqrt{E_\mathrm{r}^2 + E_\mathrm{i}^2}$, the direct axis flux and
current are

```math
\begin{aligned}
\psi''_d &= \dfrac{1}{|E|} (\psi''_\mathrm{r} E_\mathrm{r} + \psi''_\mathrm{i} E_\mathrm{i}) \\
I_d &= \dfrac{1}{|E|} (I_\mathrm{r} E_\mathrm{i} - I_\mathrm{i} E_\mathrm{r})
\end{aligned}
```

The rotor angle is the angle of $E$, so it is not a variable.

### Objective

```math
\begin{aligned}
f &\mathrel{+}= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \dfrac{P^2 + Q^2}{|V|^2}
\end{aligned}
```

The objective selects the dispatch.

### Internal Constraints

#### Equality

```math
\begin{aligned}
0 &= -\omega \\
0 &= -P_\mathrm{m} + u P + \dfrac{S^\mathrm{base}}{S^\mathrm{sys}} R_\mathrm{a} (I_\mathrm{r}^2 + I_\mathrm{i}^2) \\
0 &= -E_\mathrm{fd} + (1 + k_\mathrm{sat}) \psi''_d + (X_d - X''_d) I_d \\
0 &= -k_\mathrm{sat} + S_B \, q\left(\sqrt{(\psi''_\mathrm{r})^2 + (\psi''_\mathrm{i})^2} - S_A\right)
\end{aligned}
```

Out of service:

```math
\begin{aligned}
0 &= P \\
0 &= Q
\end{aligned}
```

#### Inequality

None.

### External Constraints

Power injection terms that enter the power balance of the bus:

```math
\begin{aligned}
\Delta P^\mathrm{bus} &\mathrel{+}= u P \\
\Delta Q^\mathrm{bus} &\mathrel{+}= u Q
\end{aligned}
```

## Initialization

None.
