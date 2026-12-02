# REPCA

Steady state of the PhasorDynamics
[REPCA](../../../PhasorDynamics/Controller/REPCA/README.md) at the frequency
reference: the references that the branch power and regulated voltage require.

## Model Parameters

Symbol            | Units     | Data        | Description                            | Typical Value | Note
------------------|-----------|-------------|----------------------------------------|---------------|-------------
$S^\mathrm{base}$ | [MVA]     | `mva`       | REPCA component power base             | 100.0         | Default 100
$s_\mathrm{comp}$ | [boolean] | `VcompFlag` | Voltage-compensation selector          | `true`        | Default true
$s_\mathrm{ref}$  | [boolean] | `RefFlag`   | Reactive-loop reference selector       | `true`        | Default true
$R_c$             | [p.u.]    | `Rc`        | Line-drop compensation resistance      | 0             | Default 0
$X_c$             | [p.u.]    | `Xc`        | Line-drop compensation reactance       | 0             | Default 0
$K_c$             | [p.u.]    | `Kc`        | Reactive-current compensation gain     | 1             | Default 1
$D_\mathrm{bd1}$  | [p.u.]    | `dbdlow`    | Lower reactive-loop deadband threshold | 0             | Default 0
$D_\mathrm{bd2}$  | [p.u.]    | `dbdupper`  | Upper reactive-loop deadband threshold | 0             | Default 0
$Q^{\max}$        | [p.u.]    | `Qmax`      | Maximum reactive-power command         | 1             | Default 1
$Q^{\min}$        | [p.u.]    | `Qmin`      | Minimum reactive-power command         | -1            | Default -1
$P^{\max}$        | [p.u.]    | `Pmax`      | Maximum active-power command           | 2             | Default 2
$P^{\min}$        | [p.u.]    | `Pmin`      | Minimum active-power command           | 0             | Default 0

### Parameter Validation

- $S^\mathrm{base} > 0$
- $D_\mathrm{bd1} \le 0 \le D_\mathrm{bd2}$
- $Q^{\min} \le Q^{\max}$
- $P^{\min} \le P^{\max}$

### Model Derived Parameters

The reactive loop holds its error at the middle of its deadband, as REPCA
initializes it:

```math
\begin{aligned}
s_\mathrm{comp}^\mathrm{off} &= 1 - s_\mathrm{comp} \\
s_\mathrm{ref}^\mathrm{off} &= 1 - s_\mathrm{ref} \\
e_\mathrm{RQ} &= \dfrac{1}{2} (D_\mathrm{bd1} + D_\mathrm{bd2}) \\
k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}}
\end{aligned}
```

## Model Ports

Name   | Port   | Description
-------|--------|---------------------------------------------
`bus`  | Bus    | Regulated bus
`ir`   | Signal | Branch real current
`ii`   | Signal | Branch imaginary current
`p`    | Signal | Branch active power
`q`    | Signal | Branch reactive power
`qext` | Signal | Volt/VAr reference of the electrical control

## Model Variables

### Internal Variables

Symbol                          | Units  | Description                  | Note
--------------------------------|--------|------------------------------|---------------
$V^\mathrm{ref}$                | [p.u.] | Voltage-control reference    |
$Q^\mathrm{ref}$                | [p.u.] | Reactive-power reference     | Component base
$P_\mathrm{plant}^\mathrm{ref}$ | [p.u.] | Plant active-power reference | Component base

### External Variables

Symbol           | Units  | Description              | Note
-----------------|--------|--------------------------|---------------------------------------------
$V_\mathrm{r}$   | [p.u.] | Real voltage             | Owned by the bus
$V_\mathrm{i}$   | [p.u.] | Imaginary voltage        | Owned by the bus
$I_\mathrm{r}$   | [p.u.] | Branch real current      | System base; owned by the converter
$I_\mathrm{i}$   | [p.u.] | Branch imaginary current | System base; owned by the converter
$P$              | [p.u.] | Branch active power      | System base; owned by the converter
$Q$              | [p.u.] | Branch reactive power    | System base; owned by the converter
$Q^\mathrm{ext}$ | [p.u.] | Reactive-power command   | System base; owned by the electrical control

## Model Equations

### Objective

None.

### Internal Constraints

With the line-drop compensated and the reactive-droop compensated voltage,

```math
\begin{aligned}
V^\mathrm{ldc} &= \sqrt{(V_\mathrm{r} - R_c k_\mathrm{base} I_\mathrm{r} + X_c k_\mathrm{base} I_\mathrm{i})^2 + (V_\mathrm{i} - R_c k_\mathrm{base} I_\mathrm{i} - X_c k_\mathrm{base} I_\mathrm{r})^2} \\
V^\mathrm{droop} &= \sqrt{V_\mathrm{r}^2 + V_\mathrm{i}^2} + K_c k_\mathrm{base} Q
\end{aligned}
```

#### Equality

```math
\begin{aligned}
0 &= -V^\mathrm{ref} + s_\mathrm{comp} V^\mathrm{ldc} + s_\mathrm{comp}^\mathrm{off} V^\mathrm{droop} + s_\mathrm{ref} e_\mathrm{RQ} \\
0 &= -Q^\mathrm{ref} + k_\mathrm{base} Q + s_\mathrm{ref}^\mathrm{off} e_\mathrm{RQ} \\
0 &= -P_\mathrm{plant}^\mathrm{ref} + k_\mathrm{base} P
\end{aligned}
```

#### Inequality

At steady state the active-power command is the branch active power:

```math
\begin{aligned}
Q^{\min} &\le k_\mathrm{base} Q^\mathrm{ext} \le Q^{\max} \\
P^{\min} &\le P_\mathrm{plant}^\mathrm{ref} \le P^{\max}
\end{aligned}
```

### External Constraints

None.

## Initialization

```math
\begin{aligned}
V^\mathrm{ref} &\leftarrow 1 \\
Q^\mathrm{ref} &\leftarrow 0 \\
P_\mathrm{plant}^\mathrm{ref} &\leftarrow 0
\end{aligned}
```
