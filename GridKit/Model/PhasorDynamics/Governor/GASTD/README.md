# GASTD

GASTD is the GASTPTI gas turbine-governor model with a speed deadband. A
low-value gate selects between the speed-droop fuel demand and the
exhaust-temperature limit.

## Notes

- With `dbH` and `dbL` at zero the model equals GASTPTI.
- The smooth deadband is evaluated on the system frequency base
  $f^\mathrm{sys}$. It also acts on the turbine damping `Dturb`, as in Fig. 1.
- PowerWorld caps its load reference at $A_T$ during transient simulation;
  GridKit does not.
- Unlike PowerWorld, GridKit rejects rather than swaps reversed $V^{\min}$ and
  $V^{\max}$ values.

## Block Diagram

![GASTD governor block diagram](../../../../../docs/Figures/PhasorDynamics/GASTD/diagram.png)

Figure 1: GASTD governor model. Figure courtesy of the
[PowerWorld GASTD model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20GAST_PTI%20and%20GASTD.htm).

## Model Parameters

Symbol            | Units  | JSON    | Description                       | Typical Value | Note
------------------|--------|---------|-----------------------------------|---------------|---------------
$R$               | [p.u.] | `R`     | Permanent droop                   | 0.05          |
$T_1$             | [s]    | `T1`    | Fuel-valve time constant          | 0.4           |
$T_2$             | [s]    | `T2`    | Fuel-flow time constant           | 0.1           |
$T_3$             | [s]    | `T3`    | Exhaust-temperature time constant | 3.0           |
$A_T$             | [p.u.] | `At`    | Ambient-temperature load limit    | 1.0           | Component base
$K_T$             | [p.u.] | `Kt`    | Exhaust-temperature feedback gain | 2.0           |
$V^{\max}$        | [p.u.] | `Vmax`  | Upper valve response limit        | 1.0           | Component base
$V^{\min}$        | [p.u.] | `Vmin`  | Lower valve response limit        | 0.0           | Component base
$D^\mathrm{turb}$ | [p.u.] | `Dturb` | Turbine damping coefficient       | 0.0           |
$D_H$             | [p.u.] | `dbH`   | Upper speed deadband              | 0.0           |
$D_L$             | [p.u.] | `dbL`   | Lower speed deadband              | 0.0           |
$T^\mathrm{rate}$ | [MW]   | `Trate` | Turbine-rating power base         | 100.0         | Required

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_1, T_2, T_3\} \\
  T^\mathrm{rate} &> 0 \\
  A_T, K_T, D^\mathrm{turb} &\ge 0 \\
  R &> 0 \\
  V^{\min} &\le V^{\max} \\
  D_L &\le 0 \le D_H
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{T^\mathrm{rate}} \\
  s_V &= \begin{cases} 1 & V^{\min} < V^{\max} \\
  0 & \text{otherwise} \end{cases}
\end{aligned}
```

## Model Ports

Name    | Port   | Init    | Description
--------|--------|---------|----------------------------------
`speed` | Input  | Known   | Machine speed deviation
`pref`  | Input  | Unknown | Active-power reference
`pmech` | Output | Known   | Mechanical power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description               | Note
-------|--------|---------------------------|----------------------------------
$x_V$  | [p.u.] | Fuel-valve state          | State 1 in Fig. 1; component base
$x_F$  | [p.u.] | Fuel-flow state           | State 2 in Fig. 1; component base
$x_T$  | [p.u.] | Exhaust-temperature state | State 3 in Fig. 1; component base

#### Algebraic

Symbol         | Units  | Description                   | Note
---------------|--------|-------------------------------|---------------------------------------
$V_D$          | [p.u.] | Speed/load fuel demand        | Component base
$V_T$          | [p.u.] | Temperature-limit fuel demand | Component base
$V$            | [p.u.] | Low-value gate output         | Component base
$P_\mathrm{m}$ | [p.u.] | Mechanical power              | System base; published through `pmech`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description             | Note
-----------------|--------|-------------------------|--------------------------------
$\omega$         | [p.u.] | Machine speed deviation | Signal port `speed`
$P^\mathrm{ref}$ | [p.u.] | Active-power reference  | Signal port `pref`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`min`](../../../../CommonMath.md#minimum).

```math
\begin{aligned}
  \omega_\mathrm{db} &= \dfrac{1}{f^\mathrm{sys}}\text{deadband2}(f^\mathrm{sys}\omega;\, f^\mathrm{sys}D_L, f^\mathrm{sys}D_H)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_V + \dfrac{s_V}{T_1}\,\text{antiwindup}(x_V, V - x_V;\, V^{\min}, V^{\max}) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_2}(x_V - x_F) \\
  0 &= -\dot{x}_T + \dfrac{1}{T_3}(x_F - x_T)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -\omega_\mathrm{db} + R(k_\mathrm{base}P^\mathrm{ref} - V_D) \\
  0 &= -V_T + A_T + K_T(A_T - x_T) \\
  0 &= -V + \text{min}(V_D, V_T) \\
  0 &= -k_\mathrm{base} P_\mathrm{m} + x_F - D^\mathrm{turb}\omega_\mathrm{db}
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  P_\mathrm{m} &\leftarrow \text{mechanical power} \\
  \omega &\leftarrow \text{machine speed deviation or 0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  \omega_\mathrm{db} &\leftarrow \dfrac{1}{f^\mathrm{sys}}\text{deadband2}(f^\mathrm{sys}\omega;\, f^\mathrm{sys}D_L, f^\mathrm{sys}D_H) \\
  x_F &\leftarrow k_\mathrm{base}P_\mathrm{m} + D^\mathrm{turb}\omega_\mathrm{db} \\
  x_V, x_T &\leftarrow x_F \\
  V_T &\leftarrow A_T + K_T(A_T - x_T) \\
  V_D &\leftarrow \begin{cases} V_T - \text{ramp}^{-1}(V_T - x_F) & s_V = 1 \\ x_F & s_V = 0 \end{cases} \\
  V &\leftarrow \text{min}(V_D, V_T)
\end{aligned}
```

Initialization rejects $x_F$ outside $[V^{\min}, V^{\max}]$ and, with $s_V =
1$, $x_F \ge V_T$.

### Output Initialization

```math
\begin{aligned}
  P^\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}\left(V_D + \dfrac{1}{R}\omega_\mathrm{db}\right)
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor  | Units  | Description                   | Note
---------|--------|-------------------------------|-----------------------------
`pmech`  | [p.u.] | Mechanical power output       | $P_\mathrm{m}$ (system base)
`xvalve` | [p.u.] | Fuel-valve state              | $x_V$ (component base)
`xflow`  | [p.u.] | Fuel-flow state               | $x_F$ (component base)
`xtemp`  | [p.u.] | Exhaust-temperature state     | $x_T$ (component base)
`vload`  | [p.u.] | Speed/load fuel demand        | $V_D$ (component base)
`vtemp`  | [p.u.] | Temperature-limit fuel demand | $V_T$ (component base)
