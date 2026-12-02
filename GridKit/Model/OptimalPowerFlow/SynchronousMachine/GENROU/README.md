# GENROU

Steady state of the PhasorDynamics
[GENROU](../../../PhasorDynamics/SynchronousMachine/GENROU/README.md): the
mechanical power and field voltage that its terminal current requires.

## Model Parameters

Symbol            | Units  | Data         | Description                             | Typical Value | Note
------------------|--------|--------------|-----------------------------------------|---------------|-----
$R_\mathrm{a}$    | [p.u.] | `Ra`         | Winding resistance                      | 0             | Default 0
$X_d$             | [p.u.] | `Xd`         | Direct axis synchronous reactance       | 2.1           | Default 2.1
$X''_{d}$         | [p.u.] | `Xdpp`       | Direct axis sub-transient reactance     | 0.18          | Default 0.18
$X_q$             | [p.u.] | `Xq`         | Quadrature axis synchronous reactance   | 0.5           | Default 0.5
$X''_{q}$         | [p.u.] | `Xqpp`       | Quadrature axis sub-transient reactance | 0.18          | Default 0.18
$X_{\ell}$        | [p.u.] | `Xl`         | Stator leakage reactance                | 0.15          | Default 0.15
$S_{10}$          | [p.u.] | `S10`        | Saturation factor at 1.0 pu flux        | 0             | Default 0
$S_{12}$          | [p.u.] | `S12`        | Saturation factor at 1.2 pu flux        | 0             | Default 0
$S^\mathrm{base}$ | [MVA]  | `mva`        | Machine power base                      | 100           | Default 100
$u$               | [-]    | `in_service` | Service status                          |               | State value; default true

Reactances and the resistance are on the machine base.

### Parameter Validation

- $S^\mathrm{base} > 0$

### Model Derived Parameters

```math
\begin{aligned}
S_A &= \min\left(\dfrac{1.2\sqrt{S_{10}/S_{12}} + 1}{\sqrt{S_{10}/S_{12}} + 1},
                 \dfrac{1.2\sqrt{S_{10}/S_{12}} - 1}{\sqrt{S_{10}/S_{12}} - 1}\right) \\
S_B &= \dfrac{S_{12}}{(S_A - 1.2)^2} \\
X_{qd} &= \dfrac{X_q - X_\ell}{X_d - X_\ell}
\end{aligned}
```

When $S_{12} = 0$, $S_A = S_B = 0$. The system gives $S^\mathrm{sys}$.

## Model Ports

Name    | Port   | Description
--------|--------|------------------------
`bus`   | Bus    | Port bus
`pmech` | Signal | Mechanical power, given
`efd`   | Signal | Field voltage, given

## Model Variables

### Internal Variables

Symbol           | Units  | Description                    | Note
-----------------|--------|--------------------------------|-------------
$I_\mathrm{r}$   | [p.u.] | Real current into the bus      | Machine base
$I_\mathrm{i}$   | [p.u.] | Imaginary current into the bus | Machine base
$P_\mathrm{m}$   | [p.u.] | Mechanical power               | System base
$E_\mathrm{fd}$  | [p.u.] | Field voltage                  | Machine base
$k_\mathrm{sat}$ | [p.u.] | Saturation coefficient         |

### External Variables

Symbol         | Units  | Description       | Note
---------------|--------|-------------------|-----------------
$V_\mathrm{r}$ | [p.u.] | Real voltage      | Owned by the bus
$V_\mathrm{i}$ | [p.u.] | Imaginary voltage | Owned by the bus

## Model Equations

Smooth functions: [`qramp`](../../../../CommonMath.md#quadratic-ramp).

```math
\begin{aligned}
\psi_\mathrm{r} &= V_\mathrm{r} + R_\mathrm{a} I_\mathrm{r} - X''_q I_\mathrm{i} \\
\psi_\mathrm{i} &= V_\mathrm{i} + R_\mathrm{a} I_\mathrm{i} + X''_q I_\mathrm{r} \\
k_q &= 1 + X_{qd} k_\mathrm{sat} \\
X_E &= k_q X''_d + X_q - X''_q \\
E_\mathrm{r} &= k_q (V_\mathrm{r} + R_\mathrm{a} I_\mathrm{r}) - X_E I_\mathrm{i} \\
E_\mathrm{i} &= k_q (V_\mathrm{i} + R_\mathrm{a} I_\mathrm{i}) + X_E I_\mathrm{r} \\
E &= \sqrt{E_\mathrm{r}^2 + E_\mathrm{i}^2} \\
I_d &= \dfrac{1}{E} (I_\mathrm{r} E_\mathrm{i} - I_\mathrm{i} E_\mathrm{r}) \\
\psi''_d &= \dfrac{1}{E} (\psi_\mathrm{r} E_\mathrm{r} + \psi_\mathrm{i} E_\mathrm{i})
\end{aligned}
```

### Objective

```math
\begin{aligned}
f &\mathrel{+}= u \dfrac{S^\mathrm{base}}{S^\mathrm{sys}} (I_\mathrm{r}^2 + I_\mathrm{i}^2)
\end{aligned}
```

### Internal Constraints

#### Equality

```math
\begin{aligned}
0 &= -P_\mathrm{m} + \dfrac{S^\mathrm{base}}{S^\mathrm{sys}} (V_\mathrm{r} I_\mathrm{r} + V_\mathrm{i} I_\mathrm{i} + R_\mathrm{a} (I_\mathrm{r}^2 + I_\mathrm{i}^2)) \\
0 &= -E_\mathrm{fd} + (1 + k_\mathrm{sat}) \psi''_d + (X_d - X''_d) I_d \\
0 &= -k_\mathrm{sat} + S_B \text{qramp}\left(\sqrt{\psi_\mathrm{r}^2 + \psi_\mathrm{i}^2} - S_A\right)
\end{aligned}
```

Out of service:

```math
\begin{aligned}
0 &= I_\mathrm{r} \\
0 &= I_\mathrm{i}
\end{aligned}
```

#### Inequality

```math
\begin{aligned}
I_\mathrm{r}^2 + I_\mathrm{i}^2 &\le 1
\end{aligned}
```

### External Constraints

Power into the bus, added to its balance:

```math
\begin{aligned}
\Delta P^\mathrm{bus} &\mathrel{+}= \dfrac{S^\mathrm{base}}{S^\mathrm{sys}} (V_\mathrm{r} I_\mathrm{r} + V_\mathrm{i} I_\mathrm{i}) \\
\Delta Q^\mathrm{bus} &\mathrel{+}= \dfrac{S^\mathrm{base}}{S^\mathrm{sys}} (V_\mathrm{i} I_\mathrm{r} - V_\mathrm{r} I_\mathrm{i})
\end{aligned}
```

## Initialization

```math
\begin{aligned}
I_\mathrm{r} &\leftarrow 0 \\
I_\mathrm{i} &\leftarrow 0 \\
P_\mathrm{m} &\leftarrow 0 \\
E_\mathrm{fd} &\leftarrow 1 \\
k_\mathrm{sat} &\leftarrow 0
\end{aligned}
```
