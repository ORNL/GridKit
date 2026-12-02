# REGCA

Steady state of the PhasorDynamics
[REGCA](../../../PhasorDynamics/Converter/REGCA/README.md) with no current
management acting: the current commands that its terminal current requires.

## Model Parameters

Symbol                 | Units    | Data         | Description                    | Typical Value | Note
-----------------------|----------|--------------|--------------------------------|---------------|--------------
$S^\mathrm{base}$      | [MVA]    | `mva`        | REGCA component power base     | 100.0         | Default 0
$s_L$                  | [binary] | `sL`         | LVPL switch                    | 1             | Default false
$I_{L1}$               | [p.u.]   | `IL1`        | LVPL upper-current ceiling     | 1.1           | Default 0
$V_{L1}$               | [p.u.]   | `VL1`        | LVPL upper breakpoint voltage  | 0.9           | Default 0
$V_{A1}$               | [p.u.]   | `VA1`        | LVACM upper breakpoint voltage | 0.9           | Default 0
$V_\mathrm{hv}^{\max}$ | [p.u.]   | `Vhvmax`     | Terminal-voltage ceiling       | 1.2           | Default 0
$u$                    | [-]      | `in_service` | Service status                 |               | State value; default true

### Parameter Validation

- $S^\mathrm{base} > 0$
- $I_{L1} \ge 0$
- $0 \le V_{A1} < V_\mathrm{hv}^{\max}$

### Model Derived Parameters

None.

## Model Ports

Name      | Port   | Description
----------|--------|--------------------------------
`bus`     | Bus    | Port bus
`ipcmd`   | Signal | Active-current command, given
`iqcmd`   | Signal | Reactive-current command, given
`pbranch` | Signal | Branch active power, given
`qbranch` | Signal | Branch reactive power, given
`ir`      | Signal | Branch real current, given
`ii`      | Signal | Branch imaginary current, given

## Model Variables

### Internal Variables

Symbol                       | Units  | Description                    | Note
-----------------------------|--------|--------------------------------|---------------
$I_\mathrm{r}$               | [p.u.] | Real current into the bus      | Component base
$I_\mathrm{i}$               | [p.u.] | Imaginary current into the bus | Component base
$V_T$                        | [p.u.] | Terminal voltage magnitude     |
$P^\mathrm{br}$              | [p.u.] | Branch active power            | System base
$Q^\mathrm{br}$              | [p.u.] | Branch reactive power          | System base
$I_p^\mathrm{cmd}$           | [p.u.] | Active-current command         | System base
$I_q^\mathrm{cmd}$           | [p.u.] | Reactive-current command       | System base
$I_\mathrm{r}^\mathrm{br}$   | [p.u.] | Branch real current            | System base
$I_\mathrm{i}^\mathrm{br}$   | [p.u.] | Branch imaginary current       | System base

### External Variables

Symbol         | Units  | Description       | Note
---------------|--------|-------------------|-----------------
$V_\mathrm{r}$ | [p.u.] | Real voltage      | Owned by the bus
$V_\mathrm{i}$ | [p.u.] | Imaginary voltage | Owned by the bus

## Model Equations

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
0 &= -V_T^2 + V_\mathrm{r}^2 + V_\mathrm{i}^2 \\
0 &= -P^\mathrm{br} + \dfrac{S^\mathrm{base}}{S^\mathrm{sys}} (V_\mathrm{r} I_\mathrm{r} + V_\mathrm{i} I_\mathrm{i}) \\
0 &= -Q^\mathrm{br} + \dfrac{S^\mathrm{base}}{S^\mathrm{sys}} (V_\mathrm{i} I_\mathrm{r} - V_\mathrm{r} I_\mathrm{i}) \\
0 &= -V_T I_p^\mathrm{cmd} + P^\mathrm{br} \\
0 &= -V_T I_q^\mathrm{cmd} + Q^\mathrm{br} \\
0 &= -I_\mathrm{r}^\mathrm{br} + \dfrac{S^\mathrm{base}}{S^\mathrm{sys}} I_\mathrm{r} \\
0 &= -I_\mathrm{i}^\mathrm{br} + \dfrac{S^\mathrm{base}}{S^\mathrm{sys}} I_\mathrm{i}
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
I_\mathrm{r}^2 + I_\mathrm{i}^2 &\le 1 \\
0 &\le V_T
\end{aligned}
```

In service:

```math
\begin{aligned}
V_{A1} &\le V_T \le V_\mathrm{hv}^{\max}
\end{aligned}
```

In service with $s_L$:

```math
\begin{aligned}
V_{L1} &\le V_T \\
I_p^\mathrm{cmd} &\le \dfrac{S^\mathrm{base}}{S^\mathrm{sys}} I_{L1}
\end{aligned}
```

### External Constraints

Power into the bus, added to its balance:

```math
\begin{aligned}
\Delta P^\mathrm{bus} &\mathrel{+}= P^\mathrm{br} \\
\Delta Q^\mathrm{bus} &\mathrel{+}= Q^\mathrm{br}
\end{aligned}
```

## Initialization

```math
\begin{aligned}
I_\mathrm{r} &\leftarrow 0 \\
I_\mathrm{i} &\leftarrow 0 \\
V_T &\leftarrow 1 \\
P^\mathrm{br}, Q^\mathrm{br} &\leftarrow 0 \\
I_p^\mathrm{cmd}, I_q^\mathrm{cmd} &\leftarrow 0 \\
I_\mathrm{r}^\mathrm{br}, I_\mathrm{i}^\mathrm{br} &\leftarrow 0
\end{aligned}
```
