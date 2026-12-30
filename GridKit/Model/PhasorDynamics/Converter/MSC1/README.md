# MSC1

MSC1 is a mechanically switched capacitor. Two voltage stages switch it in at
low voltage and out at high voltage. A lockout time delays its return.

## Notes

- PSS/E names the model SWSHNT.
- One device is one block of the switched shunt. PowerWorld moves the whole
  shunt by one step at a time.
- The lockout is the discharge time of the capacitor. A capacitor that is out
  initially is discharged.
- An active lower limit is below 1 p.u. and an active upper limit above.

## Block Diagram

![MSC1 switched shunt block diagram](../../../../../docs/Figures/PhasorDynamics/MSC1/diagram.png)

Figure 1: MSC1 switched shunt model. Figure courtesy of the
[WECC static var system model specification](https://www.wecc.org/sites/default/files/documents/meeting/2024/WECC-Static-Var-System-Modeling-Aug-2011.pdf).

## Model Parameters

Symbol           | Units  | JSON    | Description                                    | Typical Value | Note
-----------------|--------|---------|------------------------------------------------|---------------|-----------------------------
$Q_\mathrm{nom}$ | [Mvar] | `Qnom`  | Reactive power into the bus at nominal voltage | 50.0          | Power-flow data
$T_1$            | [s]    | `Tin1`  | Time below the lower limit 1 to switch in      | 30.0          |
$V_1$            | [p.u.] | `Vmin1` | Lower voltage limit 1                          | 0.95          | 0 disables the switching in
$T_3$            | [s]    | `Tout1` | Time above the upper limit 1 to switch out     | 30.0          |
$V_3$            | [p.u.] | `Vmax1` | Upper voltage limit 1                          | 1.05          | 0 disables the switching out
$T_2$            | [s]    | `Tin2`  | Time below the lower limit 2 to switch in      | 1.0           |
$V_2$            | [p.u.] | `Vmin2` | Lower voltage limit 2                          | 0.9           | 0 disables the switching in
$T_4$            | [s]    | `Tout2` | Time above the upper limit 2 to switch out     | 1.0           |
$V_4$            | [p.u.] | `Vmax2` | Upper voltage limit 2                          | 1.1           | 0 disables the switching out
$T_5$            | [s]    | `Tlck`  | Lockout time after switching out               | 300.0         |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_1, T_2, T_3, T_4, T_5\} \\
  Q_\mathrm{nom} &> 0 \\
  0 &\le V_1, V_2 < 1 \\
  V_3 &= 0 \text{ or } V_3 > 1 \\
  V_4 &= 0 \text{ or } V_4 > 1
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  B &= \dfrac{1}{S^\mathrm{sys}}Q_\mathrm{nom} \\
  m_k &= \begin{cases} 1 & V_k > 0 \\
  0 & \text{otherwise} \end{cases} \quad k = 1, \dots, 4 \\
  T_r &= 5 \times 10^{-3} \\
  T_s &= 5 \times 10^{-3}
\end{aligned}
```

## Model Ports

Name      | Port   | Init  | Description
----------|--------|-------|--------------------------------------
`bus`     | Bus    | Known | Terminal bus voltage
`ir`      | Output | Known | Terminal current, real component
`ii`      | Output | Known | Terminal current, imaginary component
`qbranch` | Output | Known | Reactive power into the bus

## Model Variables

### Internal Variables

#### Differential

Symbol | Units | Description        | Note
-------|-------|--------------------|------------------------------------
$x_k$  | [-]   | Normalized timer k | k = 1, ..., 5; $x_5$ is the lockout
$s$    | [-]   | Connected state    |

#### Algebraic

Symbol          | Units  | Description                           | Note
----------------|--------|---------------------------------------|-----------------------------------------
$I_r$           | [p.u.] | Terminal current, real component      | System base; published through `ir`
$I_i$           | [p.u.] | Terminal current, imaginary component | System base; published through `ii`
$Q^\mathrm{br}$ | [p.u.] | Reactive power into the bus           | System base; published through `qbranch`

### External Variables

#### Differential

None.

#### Algebraic

Symbol | Units  | Description                           | Note
-------|--------|---------------------------------------|----------
$V_r$  | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$  | [p.u.] | Terminal voltage, imaginary component | Bus input

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`latch`](../../../../CommonMath.md#latch), [`sigmoid`](../../../../CommonMath.md#logistic-function).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  d_k &= \dfrac{1}{V_k^2 - 1}(E_C^2 - V_k^2) \quad k = 1, \dots, 4 \\
  p_k &= m_k\,\sigma(d_k) \quad k = 1, \dots, 4 \\
  p_5 &= \sigma\left(\tfrac{3}{4} - s\right) \\
  f_k &= \dfrac{p_k}{T_k} - \dfrac{1}{T_r}(1 - p_k)x_k \quad k = 1, \dots, 5 \\
  a &= \left\{1 - \left[1 - \sigma(x_1 - 1)\right]\left[1 - \sigma(x_2 - 1)\right]\right\}\sigma(x_5 - 1) \\
  b &= 1 - \left[1 - \sigma(x_3 - 1)\right]\left[1 - \sigma(x_4 - 1)\right] \\
  B_s &= B\,\sigma\left(s - \tfrac{1}{2}\right)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_k + \text{antiwindup}(x_k, f_k;\, 0, 1) \quad k = 1, \dots, 5 \\
  0 &= -\dot{s} + \dfrac{1}{T_s}\text{latch}(s, a, b)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -I_r + V_i B_s \\
  0 &= -I_i - V_r B_s \\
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
$Q^\mathrm{br}$ | [p.u.] | `qbranch`    | Reactive power into the bus                                    |
$s$             | [-]    | `connected`  | Connected state, 0 or 1                                        |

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
  x_k &\leftarrow 0 \quad k = 1, \dots, 4 \\
  x_5 &\leftarrow 1.1(1 - s)
\end{aligned}
```

### Initialization Validation

```math
\begin{aligned}
  s &\in \{0, 1\} \\
  Q^\mathrm{br} &= s B E_C^2
\end{aligned}
```

## Monitors

Monitor     | Units  | Description                           | Note
------------|--------|---------------------------------------|------------------------------
`ir`        | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`        | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`         | [p.u.] | Active power into the bus             | System base
`q`         | [p.u.] | Reactive power into the bus           | $Q^\mathrm{br}$ (system base)
`connected` | [-]    | Connected state                       | $s$
