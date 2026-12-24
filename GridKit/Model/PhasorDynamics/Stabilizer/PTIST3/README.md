# PTIST3

PTIST3 is the PTI microprocessor-based stabilizer. It forms the accelerating
power as PTIST1 does, filters it through lead-lag blocks and two second-order
filters, and acts through a transformer tap or an analog signal.

## Notes

- Fig. 1 starts from the speed deviation. The speed estimate behind $X_{qp}$
  and the lags $\Delta T_f$, $\Delta T_p$, and $\Delta T_c$ are those of
  PTIST1, whose parameters are the same.
- The averaging and limit functions count samples and are not modeled. `NAV`
  must be one and `NCL` must be zero, and `NCR`, `Athres`, and `Lthres` are
  omitted.
- $P_{\min}$ does not appear in Fig. 1. The output is zero below it. Zero
  disables the condition.
- A filter with a zero $s^2$ denominator coefficient is of first order, and one
  with both dynamic coefficients zero is a gain.
- The tap deviation $\text{tap}$ is defined in [Appendix
  A](#appendix-a-tap-selection).

## Block Diagram

![PTIST3 stabilizer block diagram](../../../../../docs/Figures/PhasorDynamics/PTIST3/diagram.png)

Figure 1: PTIST3 stabilizer model. Figure courtesy of the
[PowerWorld PTIST3 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Stabilizer%20PTIST3.htm).

## Model Parameters

Symbol            | Units     | JSON      | Description                                                  | Typical Value | Note
------------------|-----------|-----------|--------------------------------------------------------------|---------------|----------------------
$S^\mathrm{mach}$ | [MVA]     | `mva`     | Machine power base                                           | 100.0         |
$I_\mathrm{SW}$   | [integer] | `ISW`     | Output switch                                                | 0             | 0: digital; 1: analog
$N_\mathrm{AV}$   | [integer] | `NAV`     | Number of control outputs to average                         | 1             | Must be one
$N_\mathrm{CL}$   | [integer] | `NCL`     | Number of counts at the limit before the limit function acts | 0             | Must be zero
$\Delta T_f$      | [s]       | `DeltaTf` | Speed estimate time constant                                 | 0.025         |
$\Delta T_p$      | [s]       | `DeltaTp` | Power measurement time constant                              | 0.0125        |
$\Delta T_c$      | [s]       | `DeltaTc` | Angle derivative time constant                               | 0.025         |
$X_{qp}$          | [p.u.]    | `Xqp`     | Reactance behind which the rotor angle is estimated          | 0.5           | On the machine base
$M$               | [s]       | `M`       | Speed derivative gain, twice the inertia constant            | 7.0           |
$T_P$             | [s]       | `Tp`      | Power lag time constant                                      | 0.2           |
$T_F$             | [s]       | `Tf`      | Speed derivative time constant                               | 0.2           |
$K$               | [p.u.]    | `K`       | Stabilizer gain                                              | 0.5           |
$T_1$             | [s]       | `T1`      | First lead-lag numerator time constant                       | 0.1           |
$T_2$             | [s]       | `T2`      | First lead-lag denominator time constant                     | 0.3           |
$T_3$             | [s]       | `T3`      | Second lead-lag numerator time constant                      | 0.0           |
$T_4$             | [s]       | `T4`      | Second lead-lag denominator time constant                    | 0.0           |
$T_5$             | [s]       | `T5`      | Third lead-lag numerator time constant                       | 0.0           |
$T_6$             | [s]       | `T6`      | Third lead-lag denominator time constant                     | 0.0           |
$A_0$             | [p.u.]    | `A0`      | First filter numerator coefficient                           | 1.0           |
$A_1$             | [s]       | `A1`      | First filter numerator coefficient                           | 0.0           |
$A_2$             | [s^2]     | `A2`      | First filter numerator coefficient                           | 0.0           |
$B_0$             | [p.u.]    | `B0`      | First filter denominator coefficient                         | 1.0           |
$B_1$             | [s]       | `B1`      | First filter denominator coefficient                         | 0.0           |
$B_2$             | [s^2]     | `B2`      | First filter denominator coefficient                         | 0.0           |
$A_3$             | [p.u.]    | `A3`      | Second filter numerator coefficient                          | 1.0           |
$A_4$             | [s]       | `A4`      | Second filter numerator coefficient                          | 0.0           |
$A_5$             | [s^2]     | `A5`      | Second filter numerator coefficient                          | 0.0           |
$B_3$             | [p.u.]    | `B3`      | Second filter denominator coefficient                        | 1.0           |
$B_4$             | [s]       | `B4`      | Second filter denominator coefficient                        | 0.0           |
$B_5$             | [s^2]     | `B5`      | Second filter denominator coefficient                        | 0.0           |
$D_L$             | [p.u.]    | `DL`      | Digital output limit                                         | 0.1           |
$A_L$             | [p.u.]    | `AL`      | Analog output limit                                          | 0.1           |
$P_{\min}$        | [p.u.]    | `Pmin`    | Minimum electrical power                                     | 0.0           | On the machine base

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{\Delta T_f, \Delta T_p, \Delta T_c, T_P, T_F, T_2, T_4, T_6\} \\
  S^\mathrm{mach} &> 0 \\
  T_1, T_3, T_5, B_0, B_1, B_2, B_3, B_4, B_5, P_{\min} &\ge 0 \\
  I_\mathrm{SW} &\in \{0, 1\} \\
  N_\mathrm{AV} &= 1 \\
  N_\mathrm{CL} &= 0 \\
  B_{3k-3} &> 0, \; k = 1, 2 \\
  B_{3k-2} &> 0 \quad \text{if } B_{3k-1} > 0, \; k = 1, 2 \\
  A_{3k-1} &= 0 \quad \text{if } B_{3k-1} = 0, \; k = 1, 2 \\
  A_{3k-2} &= 0 \quad \text{if } B_{3k-2} = B_{3k-1} = 0, \; k = 1, 2 \\
  D_L, A_L &> 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{mach}} \\
  s_A &= \begin{cases} 1 & I_\mathrm{SW} = 1 \\
  0 & I_\mathrm{SW} = 0 \end{cases} \\
  s_P &= \begin{cases} 1 & P_{\min} > 0 \\
  0 & P_{\min} = 0 \end{cases} \\
  s_{k2} &= \begin{cases} 1 & B_{3k-1} > 0 \\
  0 & B_{3k-1} = 0 \end{cases} \quad k = 1, 2 \\
  s_{k0} &= \begin{cases} 1 & B_{3k-2} = B_{3k-1} = 0 \\
  0 & \text{otherwise} \end{cases} \quad k = 1, 2 \\
  r_{k2} &= \begin{cases} \dfrac{1}{B_{3k-1}} & B_{3k-1} > 0 \\
  0 & B_{3k-1} = 0 \end{cases} \quad k = 1, 2 \\
  r_{k1} &= \begin{cases} \dfrac{1}{B_{3k-2}} & B_{3k-1} = 0, \; B_{3k-2} > 0 \\
  0 & \text{otherwise} \end{cases} \quad k = 1, 2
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

Symbol   | Units    | Description                   | Note
---------|----------|-------------------------------|-----------------
$x_1$    | [rad]    | Lagged internal voltage angle |
$x_2$    | [p.u.]   | Estimated speed deviation     |
$x_3$    | [p.u.]   | Speed derivative state        |
$x_4$    | [p.u.]   | Measured electrical power     | Component base
$x_5$    | [p.u.]   | Lagged electrical power       | Component base
$x_6$    | [p.u.]   | First lead-lag state          |
$x_7$    | [p.u.]   | Second lead-lag state         |
$x_8$    | [p.u.]   | Third lead-lag state          |
$x_9$    | [p.u./s] | First filter internal state   | Rate of $x_{10}$
$x_{10}$ | [p.u.]   | First filter output state     |
$x_{11}$ | [p.u./s] | Second filter internal state  | Rate of $x_{12}$
$x_{12}$ | [p.u.]   | Second filter output state    |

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

Functions: [`above`](../../../../CommonMath.md#above), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  \omega_0 &= 2\pi f^\mathrm{sys} \\
  E_r &= V_r - X_{qp} k_\mathrm{base} I_i \\
  E_i &= V_i + X_{qp} k_\mathrm{base} I_r \\
  e_s &= E_i \cos x_1 - E_r \sin x_1 \\
  e_c &= E_r \cos x_1 + E_i \sin x_1 \\
  \delta_1 &= 2\arctan\left(\dfrac{e_s}{\sqrt{e_s^2 + e_c^2 + 10^{-12}} + e_c}\right) \\
  P_\mathrm{a} &= \dfrac{M}{T_F}(x_2 - x_3) + x_5 - x_4 \\
  v_6 &= \text{leadlag}(K P_\mathrm{a}, x_6; T_1, T_2) \\
  v_7 &= \text{leadlag}(v_6, x_7; T_3, T_4) \\
  v_8 &= \text{leadlag}(v_7, x_8; T_5, T_6) \\
  \delta_{10} &= s_{12} x_9 + r_{11}(v_8 - B_0 x_{10}) \\
  \delta_{9} &= r_{12}(v_8 - B_0 x_{10} - B_1 x_9) \\
  v_9 &= A_0\left[x_{10} + s_{10}\left(\dfrac{1}{B_0} v_8 - x_{10}\right)\right] + A_1 \delta_{10} + A_2 \delta_{9} \\
  \delta_{12} &= s_{22} x_{11} + r_{21}(v_9 - B_3 x_{12}) \\
  \delta_{11} &= r_{22}(v_9 - B_3 x_{12} - B_4 x_{11}) \\
  v_{10} &= A_3\left[x_{12} + s_{20}\left(\dfrac{1}{B_3} v_9 - x_{12}\right)\right] + A_4 \delta_{12} + A_5 \delta_{11} \\
  V_D &= E_C\,\text{tap}\left[\text{clamp}(y;\, -D_L, D_L)\right] \\
  V_A &= \text{clamp}(y;\, -A_L, A_L) \\
  g_P &= 1 + s_P\left[\text{above}(x_4;\, P_{\min}) - 1\right]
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
  0 &= -\dot{x}_7 + \dfrac{1}{T_4}(v_6 - x_7) \\
  0 &= -\dot{x}_8 + \dfrac{1}{T_6}(v_7 - x_8) \\
  0 &= -\dot{x}_9 + \delta_{9} \\
  0 &= -\dot{x}_{10} + \delta_{10} \\
  0 &= -\dot{x}_{11} + \delta_{11} \\
  0 &= -\dot{x}_{12} + \delta_{12}
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -y + v_{10} \\
  0 &= -V_\mathrm{ss} + g_P\left[V_D + s_A(V_A - V_D)\right]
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
  E_i &\leftarrow V_i + X_{qp} k_\mathrm{base} I_r \\
  E_r &\leftarrow V_r - X_{qp} k_\mathrm{base} I_i \\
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
  x_8 &\leftarrow 0 \\
  x_9 &\leftarrow 0 \\
  x_{10} &\leftarrow 0 \\
  x_{11} &\leftarrow 0 \\
  x_{12} &\leftarrow 0 \\
  v_8 &\leftarrow 0 \\
  \delta_{10} &\leftarrow 0 \\
  \delta_{9} &\leftarrow 0 \\
  v_9 &\leftarrow 0 \\
  \delta_{11} &\leftarrow 0 \\
  \delta_{12} &\leftarrow 0 \\
  v_{10} &\leftarrow 0 \\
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
