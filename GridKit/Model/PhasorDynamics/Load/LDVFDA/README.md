# LDVFDA

LDVFDA is an aggregate load of variable-frequency drives with constant power, a
voltage washout on each of active and reactive power, and a smooth low-voltage
cut-out.

## Notes

- `Vrfrac` must be 1: the whole load returns when the voltage recovers. Partial
  recovery needs the memory of the lowest voltage and is not modeled.
- The timers `Tv0` and `Tv1` are not modeled. A voltage that stays below $V_0$
  does not trip the load for the rest of the simulation.
- The network sees an admittance that follows the power through a 1 ms lag.
  Below $V_0$ the admittance is that at $V_0$, times the cut-out multiplier, so
  a solution exists at any voltage.
- The initial operating point sets the power base. With a nonzero `Pfinit` the
  shunt susceptance $B_\mathrm{sh}$ supplies the rest of the initial reactive
  power.

## Block Diagram

![LDVFDA load block diagram](../../../../../docs/Figures/PhasorDynamics/LDVFDA/diagram.png)

Figure 1: LDVFDA load model. Figure courtesy of the
[PowerWorld LDVFDA model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Load%20Characteristic%20LDVFD_A.htm).

## Model Parameters

Symbol             | Units  | JSON     | Description                                            | Typical Value | Note
-------------------|--------|----------|--------------------------------------------------------|---------------|----------------------------------
$K_1$              | [s]    | `K1`     | Active-power washout gain                              | 0.05          |
$T_1$              | [s]    | `T1`     | Active-power washout time constant                     | 0.1           |
$K_2$              | [s]    | `K2`     | Reactive-power washout gain                            | 0.05          |
$T_2$              | [s]    | `T2`     | Reactive-power washout time constant                   | 0.1           |
$P^{\max}$         | [-]    | `Pmax`   | Maximum active power, multiple of the initial value    | 1.2           |
$Q^{\max}$         | [-]    | `Qmax`   | Maximum reactive power, multiple of the initial value  | 1.2           |
$V_0$              | [p.u.] | `V0`     | Voltage below which the load is zero                   | 0.5           |
$V_1$              | [p.u.] | `V1`     | Voltage below which the load decreases                 | 0.7           |
$V_\mathrm{rfrac}$ | [-]    | `Vrfrac` | Fraction of the load that recovers after a voltage dip | 1.0           | Must be 1
$T_v$              | [s]    | `Tv`     | Cut-out lag time constant                              | 0.02          |
$p_\mathrm{f}$     | [-]    | `Pfinit` | Initial power factor                                   | 0.0           | 0 uses the initial reactive power

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_1, T_2, T_v\} \\
  p_\mathrm{f} &\ge 0 \\
  P^{\max}, Q^{\max} &> 1 \\
  0 < V_0 &< V_1 \\
  V_\mathrm{rfrac} &= 1 \\
  p_\mathrm{f} &\le 1
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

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

Symbol | Units  | Description                  | Note
-------|--------|------------------------------|----------------------------------------
$x_P$  | [p.u.] | Active-power washout state   | State 1 in Fig. 1
$x_Q$  | [p.u.] | Reactive-power washout state | State 2 in Fig. 1
$m$    | [-]    | Cut-out multiplier           | State 3 in Fig. 1
$G$    | [p.u.] | Load conductance             | Component base
$B$    | [p.u.] | Load susceptance             | Component base; positive when inductive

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

Functions: [`clamp`](../../../../CommonMath.md#clamp), [`linseg`](../../../../CommonMath.md#linear-segment), [`max`](../../../../CommonMath.md#maximum).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  P &= m\,\text{clamp}\left(\dfrac{K_1}{T_1}(E_C - x_P) + P_\mathrm{ref};\, 0, P^\mathrm{hi}\right) \\
  Q &= m\,\text{clamp}\left(\dfrac{K_2}{T_2}(E_C - x_Q) + Q_\mathrm{ref};\, 0, Q^\mathrm{hi}\right) \\
  V_G &= \text{max}(E_C, V_0) \\
  B_\mathrm{t} &= B + B_\mathrm{sh}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_P + \dfrac{1}{T_1}(E_C - x_P) \\
  0 &= -\dot{x}_Q + \dfrac{1}{T_2}(E_C - x_Q) \\
  0 &= -\dot{m} + \dfrac{1}{T_v}\left[\text{linseg}(E_C;\, V_0, V_1, 1) - m\right] \\
  0 &= -\dot{G} + \dfrac{1}{T_G}\left(\dfrac{P}{V_G^2} - G\right) \\
  0 &= -\dot{B} + \dfrac{1}{T_G}\left(\dfrac{Q}{V_G^2} - B\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{base} I_r - G V_r - B_\mathrm{t} V_i \\
  0 &= -k_\mathrm{base} I_i - G V_i + B_\mathrm{t} V_r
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
  P_\mathrm{init} &\leftarrow -(V_r I_r + V_i I_i) \\
  Q_\mathrm{tot} &\leftarrow -(V_i I_r - V_r I_i) \\
  Q_\mathrm{init} &\leftarrow \begin{cases} Q_\mathrm{tot} & p_\mathrm{f} = 0 \\ P_\mathrm{init}\sqrt{1 - p_\mathrm{f}^2} / p_\mathrm{f} & \text{otherwise} \end{cases} \\
  k_\mathrm{base} &\leftarrow \dfrac{1}{\sqrt{P_\mathrm{init}^2 + Q_\mathrm{init}^2}} \\
  x_P &\leftarrow E_C \\
  x_Q &\leftarrow E_C \\
  m &\leftarrow \text{linseg}(E_C;\, V_0, V_1, 1) \\
  P^\mathrm{hi} &\leftarrow P^{\max} k_\mathrm{base} P_\mathrm{init} \\
  P_\mathrm{ref} &\leftarrow \dfrac{k_\mathrm{base}}{M} P_\mathrm{init} \\
  P &\leftarrow m\,\text{clamp}\left(\dfrac{K_1}{T_1}(E_C - x_P) + P_\mathrm{ref};\, 0, P^\mathrm{hi}\right) \\
  V_G &\leftarrow \text{max}(E_C, V_0) \\
  G &\leftarrow \dfrac{P}{V_G^2} \\
  Q^\mathrm{hi} &\leftarrow Q^{\max} k_\mathrm{base} Q_\mathrm{init} \\
  Q_\mathrm{ref} &\leftarrow \dfrac{k_\mathrm{base}}{M} Q_\mathrm{init} \\
  Q &\leftarrow m\,\text{clamp}\left(\dfrac{K_2}{T_2}(E_C - x_Q) + Q_\mathrm{ref};\, 0, Q^\mathrm{hi}\right) \\
  B &\leftarrow \dfrac{Q}{V_G^2} \\
  B_\mathrm{sh} &\leftarrow \dfrac{k_\mathrm{base}}{E_C^2}(Q_\mathrm{tot} - Q_\mathrm{init})
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|--------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | System base
`q`     | [p.u.] | Reactive power into the bus           | System base
`mult`  | [-]    | Cut-out multiplier                    | $m$
