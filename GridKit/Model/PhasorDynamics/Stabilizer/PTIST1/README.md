# PTIST1

PTIST1 is the PTI microprocessor-based stabilizer. It estimates the speed from
the terminal voltage and current, forms the accelerating power, and moves the
tap of a transformer in the voltage measurement of the exciter.

## Notes

- The angle difference $\delta_1$ is taken in the frame of the lagged angle, so
  it has no jump when the angle passes $\pi$.
- The sampling intervals $\Delta T_f$, $\Delta T_p$, and $\Delta T_c$ are lags,
  as in Fig. 1.
- The tap deviation $\text{tap}$ is defined in [Appendix
  A](#appendix-a-tap-selection).

## Block Diagram

![PTIST1 stabilizer block diagram](../../../../../docs/Figures/PhasorDynamics/PTIST1/diagram.png)

Figure 1: PTIST1 stabilizer model. Figure courtesy of the
[PowerWorld PTIST1 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Stabilizer%20PTIST1.htm).

## Model Parameters

Symbol            | Units  | JSON      | Description                                         | Typical Value | Note
------------------|--------|-----------|-----------------------------------------------------|---------------|--------------------
$S^\mathrm{mach}$ | [MVA]  | `mva`     | Machine power base                                  | 100.0         |
$\Delta T_f$      | [s]    | `DeltaTf` | Speed estimate time constant                        | 0.025         |
$\Delta T_p$      | [s]    | `DeltaTp` | Power measurement time constant                     | 0.0125        |
$\Delta T_c$      | [s]    | `DeltaTc` | Angle derivative time constant                      | 0.025         |
$X_q$             | [p.u.] | `Xq`      | Reactance behind which the rotor angle is estimated | 0.5           | On the machine base
$M$               | [s]    | `M`       | Speed derivative gain, twice the inertia constant   | 7.0           |
$T_P$             | [s]    | `Tp`      | Power lag time constant                             | 0.2           |
$T_F$             | [s]    | `Tf`      | Speed derivative time constant                      | 0.2           |
$K$               | [p.u.] | `K`       | Stabilizer gain                                     | 0.5           |
$T_1$             | [s]    | `T1`      | First lead-lag numerator time constant              | 0.1           |
$T_2$             | [s]    | `T2`      | First lead-lag denominator time constant            | 0.3           |
$T_3$             | [s]    | `T3`      | Second lead-lag numerator time constant             | 0.0           |
$T_4$             | [s]    | `T4`      | Second lead-lag denominator time constant           | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{\Delta T_f, \Delta T_p, \Delta T_c, T_P, T_F, T_2, T_4\} \\
  S^\mathrm{mach} &> 0 \\
  T_1, T_3 &\ge 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{mach}}
\end{aligned}
```

## Model Ports

Name     | Port   | Init  | Description
---------|--------|-------|--------------------------------------------------------
`bus`    | Bus    | Known | Terminal bus voltage
`ir`     | Input  | Known | Machine terminal current, real component; required
`ii`     | Input  | Known | Machine terminal current, imaginary component; required
`pelec`  | Input  | Known | Machine electrical power; required
`output` | Output | Known | Stabilizer signal

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description                   | Note
-------|--------|-------------------------------|---------------
$x_1$  | [rad]  | Lagged internal voltage angle |
$x_2$  | [p.u.] | Estimated speed deviation     |
$x_3$  | [p.u.] | Speed derivative state        |
$x_4$  | [p.u.] | Measured electrical power     | Component base
$x_5$  | [p.u.] | Lagged electrical power       | Component base
$x_6$  | [p.u.] | First lead-lag state          |
$x_7$  | [p.u.] | Second lead-lag state         |

#### Algebraic

Symbol          | Units  | Description       | Note
----------------|--------|-------------------|---------------------------
$y$             | [p.u.] | Controller output |
$V_\mathrm{ss}$ | [p.u.] | Stabilizer signal | Published through `output`

### External Variables

#### Differential

None.

#### Algebraic

Symbol         | Units  | Description                                   | Note
---------------|--------|-----------------------------------------------|---------------------------------
$V_r$          | [p.u.] | Terminal voltage, real component              | Bus input
$V_i$          | [p.u.] | Terminal voltage, imaginary component         | Bus input
$I_r$          | [p.u.] | Machine terminal current, real component      | Signal port `ir`; system base
$I_i$          | [p.u.] | Machine terminal current, imaginary component | Signal port `ii`; system base
$P_\mathrm{e}$ | [p.u.] | Machine electrical power                      | Signal port `pelec`; system base

## Model Equations

Functions: [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  \omega_0 &= 2\pi f^\mathrm{sys} \\
  E_r &= V_r - X_q k_\mathrm{base} I_i \\
  E_i &= V_i + X_q k_\mathrm{base} I_r \\
  e_s &= E_i \cos x_1 - E_r \sin x_1 \\
  e_c &= E_r \cos x_1 + E_i \sin x_1 \\
  \delta_1 &= 2\arctan\left(\dfrac{e_s}{\sqrt{e_s^2 + e_c^2 + 10^{-12}} + e_c}\right) \\
  P_\mathrm{a} &= \dfrac{M}{T_F}(x_2 - x_3) + x_5 - x_4 \\
  v_6 &= \text{leadlag}(K P_\mathrm{a}, x_6; T_1, T_2) \\
  v_7 &= \text{leadlag}(v_6, x_7; T_3, T_4)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_1 + \dfrac{1}{\Delta T_c} \delta_1 \\
  0 &= -\dot{x}_2 + \dfrac{1}{\Delta T_f}\left(\dfrac{1}{\omega_0 \Delta T_c} \delta_1 - x_2\right) \\
  0 &= -\dot{x}_3 + \dfrac{1}{T_F}(x_2 - x_3) \\
  0 &= -\dot{x}_4 + \dfrac{1}{\Delta T_p}(k_\mathrm{base} P_\mathrm{e} - x_4) \\
  0 &= -\dot{x}_5 + \dfrac{1}{T_P}(x_4 - x_5) \\
  0 &= -\dot{x}_6 + \dfrac{1}{T_2}(K P_\mathrm{a} - x_6) \\
  0 &= -\dot{x}_7 + \dfrac{1}{T_4}(v_6 - x_7)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -y + v_7 \\
  0 &= -V_\mathrm{ss} + E_C\,\text{tap}(y)
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol          | Units  | JSON     | Description                                   | Default
----------------|--------|----------|-----------------------------------------------|--------
$V_\mathrm{ss}$ | [p.u.] | `output` | Stabilizer signal                             |
$I_r$           | [p.u.] | `ir`     | Machine terminal current, real component      | 0.0
$I_i$           | [p.u.] | `ii`     | Machine terminal current, imaginary component | 0.0
$P_\mathrm{e}$  | [p.u.] | `pelec`  | Machine electrical power                      | 0.0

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
  x_4 &\leftarrow k_\mathrm{base} P_\mathrm{e} \\
  x_5 &\leftarrow x_4 \\
  E_i &\leftarrow V_i + X_q k_\mathrm{base} I_r \\
  E_r &\leftarrow V_r - X_q k_\mathrm{base} I_i \\
  x_1 &\leftarrow \text{atan2}(E_i, E_r) \\
  e_c &\leftarrow E_r \cos x_1 + E_i \sin x_1 \\
  e_s &\leftarrow E_i \cos x_1 - E_r \sin x_1 \\
  \delta_1 &\leftarrow 2\arctan\left(\dfrac{e_s}{\sqrt{e_s^2 + e_c^2 + 10^{-12}} + e_c}\right) \\
  \omega_0 &\leftarrow 2\pi f^\mathrm{sys} \\
  x_2 &\leftarrow \dfrac{1}{\omega_0 \Delta T_c} \delta_1 \\
  x_3 &\leftarrow x_2 \\
  P_\mathrm{a} &\leftarrow 0 \\
  x_6 &\leftarrow 0 \\
  v_6 &\leftarrow 0 \\
  x_7 &\leftarrow 0 \\
  v_7 &\leftarrow 0 \\
  y &\leftarrow 0
\end{aligned}
```

## Monitors

Monitor | Units  | Description               | Note
--------|--------|---------------------------|----------------
`vss`   | [p.u.] | Stabilizer signal         | $V_\mathrm{ss}$
`yc`    | [p.u.] | Controller output         | $y$
`speed` | [p.u.] | Estimated speed deviation | $x_2$

## Appendix A: Tap Selection

The function $\text{tap}(y)$ is one minus the tap of the selection table in Fig. 1:

```math
\begin{aligned}
  \text{tap}(y) &= \sum_{k=1}^{6} h_k\left[\text{above}(y;\, y_k) - \text{above}(-y;\, y_k)\right] \\
  y_1, \dots, y_6 &= 0.002, 0.005, 0.01, 0.02, 0.04, 0.1 \\
  h_1, \dots, h_6 &= 0.002, 0.003, 0.005, 0.01, 0.02, 0.06
\end{aligned}
```

The smooth [`above`](../../../../CommonMath.md#above) is about 0.02 wide, so
the steps near zero blend into a curve and the steps at 0.04 and 0.1 stay
distinct.
