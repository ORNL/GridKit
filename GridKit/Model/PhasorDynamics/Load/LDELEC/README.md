# LDELEC

LDELEC is a constant-power electronic load that decreases linearly to zero
between two voltages.

## Notes

- Source: [PowerWorld LDELEC model
  reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Load%20Characteristic%20LDELEC.htm).
- `Frcel` must be 1: the whole load returns when the voltage recovers. Partial
  recovery needs the memory of the lowest voltage and is not modeled.
- The network sees an admittance that follows the power through a 1 ms lag, so
  a solution exists at any voltage.
- With a nonzero `pfel` the shunt susceptance $B_\mathrm{sh}$ supplies the
  difference between the initial reactive power and that of the electronic
  load.

## Model Parameters

Symbol            | Units  | JSON    | Description                                                  | Typical Value | Note
------------------|--------|---------|--------------------------------------------------------------|---------------|---------------------------------------------------------------
$V_{d1}$          | [p.u.] | `Vd1`   | Voltage below which the load decreases                       | 0.7           |
$V_{d2}$          | [p.u.] | `Vd2`   | Voltage below which the load is zero                         | 0.5           |
$F_\mathrm{rcel}$ | [-]    | `Frcel` | Fraction of the load that restarts when the voltage recovers | 1.0           | Must be 1
$p_\mathrm{fel}$  | [-]    | `pfel`  | Power factor                                                 | 0.0           | 0 uses the initial reactive power; negative for a leading load

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  0 < V_{d2} &< V_{d1} \\
  F_\mathrm{rcel} &= 1 \\
  |p_\mathrm{fel}| &\le 1
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
  T_G &= 10^{-3}
\end{aligned}
```

## Model Ports

Name  | Port | Init  | Description
------|------|-------|---------------------
`bus` | Bus  | Known | Terminal bus voltage

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description      | Note
-------|--------|------------------|------------
$G$    | [p.u.] | Load conductance | System base

#### Algebraic

Symbol | Units  | Description                           | Note
-------|--------|---------------------------------------|------------
$I_r$  | [p.u.] | Terminal current, real component      | System base
$I_i$  | [p.u.] | Terminal current, imaginary component | System base

### External Variables

#### Differential

None.

#### Algebraic

Symbol | Units  | Description                           | Note
-------|--------|---------------------------------------|----------
$V_r$  | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$  | [p.u.] | Terminal voltage, imaginary component | Bus input

## Model Equations

Functions: [`linseg`](../../../../CommonMath.md#linear-segment).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  F_\mathrm{vl} &= \text{linseg}(E_C;\, V_{d2}, V_{d1}, 1) \\
  B &= k_Q G + B_\mathrm{sh}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{G} + \dfrac{1}{T_G}\left(\dfrac{F_\mathrm{vl} P_\mathrm{el0}}{E_C^2} - G\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -I_r - G V_r - B V_i \\
  0 &= -I_i - G V_i + B V_r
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

Symbol | Units  | JSON         | Description                                                    | Default
-------|--------|--------------|----------------------------------------------------------------|--------
$I_r$  | [p.u.] | `ir`         | Initial real terminal current into the bus on system base      |
$I_i$  | [p.u.] | `ii`         | Initial imaginary terminal current into the bus on system base |
       | -      | `in_service` | Initial service status                                         | `true`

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
  P &\leftarrow -(V_r I_r + V_i I_i) \\
  Q &\leftarrow -(V_i I_r - V_r I_i) \\
  k_Q &\leftarrow \begin{cases} Q / P & p_\mathrm{fel} = 0 \\ \sqrt{1 - p_\mathrm{fel}^2} / p_\mathrm{fel} & \text{otherwise} \end{cases} \\
  B_\mathrm{sh} &\leftarrow \dfrac{1}{E_C^2}(Q - k_Q P) \\
  P_\mathrm{el0} &\leftarrow \dfrac{P}{F_\mathrm{vl}} \\
  F_\mathrm{vl} &\leftarrow \text{linseg}(E_C;\, V_{d2}, V_{d1}, 1) \\
  G &\leftarrow \dfrac{F_\mathrm{vl} P_\mathrm{el0}}{E_C^2}
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|--------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | System base
`q`     | [p.u.] | Reactive power into the bus           | System base
