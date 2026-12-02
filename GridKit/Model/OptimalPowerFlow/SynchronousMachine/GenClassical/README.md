# GenClassical

Steady state of the PhasorDynamics
[GenClassical](../../../PhasorDynamics/SynchronousMachine/GenClassical/README.md): the
mechanical power and field voltage that its terminal current requires.

## Model Parameters

Symbol            | Units  | Data         | Description                     | Typical Value | Note
------------------|--------|--------------|---------------------------------|---------------|-----
$R_\mathrm{a}$    | [p.u.] | `Ra`         | Armature resistance             | 0.0           | Default 0
$X'_d$            | [p.u.] | `Xdp`        | Direct-axis transient reactance | 0.2           | Default 0.2
$S^\mathrm{base}$ | [MVA]  | `mva`        | GENCLS component power base     | 100.0         | Default 100
$u$               | [-]    | `in_service` | Service status                  |               | State value; default true

The reactance and the resistance are on the machine base.

### Parameter Validation

- $S^\mathrm{base} > 0$

### Model Derived Parameters

None.

## Model Ports

Name    | Port   | Description
--------|--------|------------------------
`bus`   | Bus    | Port bus
`pmech` | Signal | Mechanical power, given
`efd`   | Signal | Field voltage, given

## Model Variables

### Internal Variables

Symbol          | Units  | Description                    | Note
----------------|--------|--------------------------------|-------------
$I_\mathrm{r}$  | [p.u.] | Real current into the bus      | Machine base
$I_\mathrm{i}$  | [p.u.] | Imaginary current into the bus | Machine base
$P_\mathrm{m}$  | [p.u.] | Mechanical power               | System base
$E_\mathrm{fd}$ | [p.u.] | Field voltage                  | Machine base

### External Variables

Symbol         | Units  | Description       | Note
---------------|--------|-------------------|-----------------
$V_\mathrm{r}$ | [p.u.] | Real voltage      | Owned by the bus
$V_\mathrm{i}$ | [p.u.] | Imaginary voltage | Owned by the bus

## Model Equations

```math
\begin{aligned}
E_\mathrm{r} &= V_\mathrm{r} + R_\mathrm{a} I_\mathrm{r} - X'_d I_\mathrm{i} \\
E_\mathrm{i} &= V_\mathrm{i} + R_\mathrm{a} I_\mathrm{i} + X'_d I_\mathrm{r}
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
0 &= -E_\mathrm{fd} + \sqrt{E_\mathrm{r}^2 + E_\mathrm{i}^2}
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
E_\mathrm{fd} &\leftarrow 1
\end{aligned}
```
