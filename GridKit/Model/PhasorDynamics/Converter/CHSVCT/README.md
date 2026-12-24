# CHSVCT

CHSVCT is a static var system with an integral voltage regulator, a voltage
stabilization function on the measured voltage, and a supplemental modulation
function driven by a branch current.

## Notes

- The device injects reactive current only. A positive susceptance supplies
  reactive power to the bus.
- `mva` is $\mathrm{SVCBase}$ in Fig. 1. PowerWorld replaces a zero `Bfmax`,
  `Bfmin`, `Bmax` or `Bmin` by the rating of the power flow shunt over
  $\mathrm{SVCBase}$. The model takes every value as given.
- The slope term is subtracted from the voltage, as in Fig. 1: a positive `Xc`
  raises the regulated voltage with the capacitive output, and a negative `Xc`
  gives a droop.
- `Td1` and `Td3` are delays in second-order Pade form, as in Fig. 1.
- The voltage clamp sets the regulator limits to 0 below `V1`. Its hysteresis
  and release delay are not modeled: `V2` must equal `V1` and `Td2` must be 0.
  The clamp is off with `V1` = 0.
- The regulated voltage is the terminal voltage. `ismf` is the current of the
  monitored branch and acts only with `Switch` = 1.

## Block Diagram

![CHSVCT converter block diagram](../../../../../docs/Figures/PhasorDynamics/CHSVCT/diagram.png)

Figure 1: CHSVCT converter model. Figure courtesy of the
[PowerWorld CHSVCT model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Switched%20Shunt%20CHSVCT.htm).

## Model Parameters

Symbol            | Units     | JSON     | Description                                       | Typical Value | Note
------------------|-----------|----------|---------------------------------------------------|---------------|-----------------
$S^\mathrm{base}$ | [MVA]     | `mva`    | Component power base                              | 100.0         |
$s_M$             | [boolean] | `Switch` | Supplemental modulation flag                      | `false`       |
$X_C$             | [p.u.]    | `Xc`     | Slope                                             | 0.0           | System base
$V_1$             | [p.u.]    | `V1`     | Voltage clamp initiation voltage                  | 0.0           |
$V_2$             | [p.u.]    | `V2`     | Voltage clamp release voltage                     | 0.0           | Must equal $V_1$
$T_\mathrm{d2}$   | [s]       | `Td2`    | Voltage clamp release delay                       | 0.0           | Must be 0
$T_1$             | [s]       | `T1`     | First voltage stabilization lead time constant    | 0.0           |
$T_2$             | [s]       | `T2`     | First voltage stabilization lag time constant     | 0.02          |
$T_3$             | [s]       | `T3`     | Second voltage stabilization lead time constant   | 0.05          |
$T_4$             | [s]       | `T4`     | Second voltage stabilization lag time constant    | 0.05          |
$K$               | [p.u./s]  | `K`      | Voltage regulator integral gain                   | 50.0          |
$B_f^{\max}$      | [p.u.]    | `Bfmax`  | Maximum regulator output                          | 1.0           |
$B_f^{\min}$      | [p.u.]    | `Bfmin`  | Minimum regulator output                          | -0.5          |
$T_\mathrm{d1}$   | [s]       | `Td1`    | Firing delay                                      | 0.01          |
$B^{\max}$        | [p.u.]    | `Bmax`   | Maximum susceptance                               | 1.0           |
$B^{\min}$        | [p.u.]    | `Bmin`   | Minimum susceptance                               | -0.5          |
$K_M$             | [s]       | `Km`     | Supplemental modulation derivative gain           | 0.1           |
$T_w$             | [s]       | `Tw`     | Supplemental modulation derivative time constant  | 1.0           |
$T_\mathrm{d3}$   | [s]       | `Td3`    | Supplemental modulation measurement delay         | 0.01          |
$T_\mathrm{m1}$   | [s]       | `Tm1`    | First supplemental modulation lead time constant  | 0.1           |
$T_\mathrm{m2}$   | [s]       | `Tm2`    | First supplemental modulation lag time constant   | 0.1           |
$T_\mathrm{m3}$   | [s]       | `Tm3`    | Second supplemental modulation lead time constant | 0.1           |
$T_\mathrm{m4}$   | [s]       | `Tm4`    | Second supplemental modulation lag time constant  | 0.1           |
$V_s^{\max}$      | [p.u.]    | `Vsmax`  | Maximum supplemental modulation output            | 0.1           |
$V_s^{\min}$      | [p.u.]    | `Vsmin`  | Minimum supplemental modulation output            | -0.1          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_2, T_4, T_\mathrm{d1}, T_w, T_\mathrm{d3}, T_\mathrm{m2}, T_\mathrm{m4}\} \\
  S^\mathrm{base} &> 0 \\
  V_1, V_2, T_\mathrm{d2}, T_1, T_3, T_\mathrm{m1}, T_\mathrm{m3} &\ge 0 \\
  s_M &\in \{0, 1\} \\
  V_2 &= V_1 \\
  T_\mathrm{d2} &= 0 \\
  K &> 0 \\
  B_f^{\min} &< B_f^{\max} \\
  B^{\min} &< B^{\max} \\
  V_s^{\min} &< V_s^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  s_\mathrm{vc} &= \begin{cases} 1 & V_1 > 0 \\
  0 & \text{otherwise} \end{cases}
\end{aligned}
```

## Model Ports

Name      | Port   | Init  | Description
----------|--------|-------|----------------------------------------------------------------
`bus`     | Bus    | Known | Terminal bus voltage
`vref`    | Input  | Known | Voltage-control reference
`ismf`    | Input  | Known | Current of the monitored branch, not converted from system base
`ir`      | Output | Known | Terminal current, real component
`ii`      | Output | Known | Terminal current, imaginary component
`qbranch` | Output | Known | Reactive power into the bus

## Model Variables

### Internal Variables

#### Differential

Symbol   | Units  | Description                              | Note
---------|--------|------------------------------------------|----------------------------------
$x_1$    | [p.u.] | First voltage stabilization state        | State 1 in Fig. 1
$x_2$    | [p.u.] | Second voltage stabilization state       | State 2 in Fig. 1
$x_3$    | [p.u.] | Voltage regulator integrator             | State 3 in Fig. 1; component base
$x_4$    | [p.u.] | Firing delay state                       | State 4 in Fig. 1; component base
$x_5$    | [p.u.] | Firing delay rate state                  | State 5 in Fig. 1; component base
$x_6$    | [p.u.] | Supplemental modulation derivative state | State 6 in Fig. 1
$x_7$    | [p.u.] | Measurement delay state                  | State 7 in Fig. 1
$x_8$    | [p.u.] | Measurement delay rate state             | State 8 in Fig. 1
$x_9$    | [p.u.] | First supplemental modulation state      | State 9 in Fig. 1
$x_{10}$ | [p.u.] | Second supplemental modulation state     | State 10 in Fig. 1

#### Algebraic

Symbol           | Units  | Description                           | Note
-----------------|--------|---------------------------------------|-----------------------------------------
$B_\mathrm{svc}$ | [p.u.] | Susceptance                           | Component base
$V_F$            | [p.u.] | Voltage stabilization output          |
$I_r$            | [p.u.] | Terminal current, real component      | System base; published through `ir`
$I_i$            | [p.u.] | Terminal current, imaginary component | System base; published through `ii`
$Q^\mathrm{br}$  | [p.u.] | Reactive power into the bus           | System base; published through `qbranch`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                                                     | Note
-----------------|--------|-----------------------------------------------------------------|-------------------
$V_r$            | [p.u.] | Terminal voltage, real component                                | Bus input
$V_i$            | [p.u.] | Terminal voltage, imaginary component                           | Bus input
$V_\mathrm{ref}$ | [p.u.] | Voltage-control reference                                       | Signal port `vref`
$I_\mathrm{SMF}$ | [p.u.] | Current of the monitored branch, not converted from system base | Signal port `ismf`

## Model Equations

Functions: [`below`](../../../../CommonMath.md#below), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_\mathrm{in} &= E_C - \dfrac{1}{k_\mathrm{base}} X_C E_C B_\mathrm{svc} \\
  y_1 &= \text{leadlag}(V_\mathrm{in}, x_1; T_1, T_2) \\
  y_6 &= \dfrac{K_M}{T_w}(I_\mathrm{SMF} - x_6) \\
  y_9 &= \text{leadlag}(y_6 - x_8, x_9; T_\mathrm{m1}, T_\mathrm{m2}) \\
  V_\mathrm{SMF} &= \text{clamp}(\text{leadlag}(y_9, x_{10}; T_\mathrm{m3}, T_\mathrm{m4});\, V_s^{\min}, V_s^{\max}) \\
  K_\mathrm{vc} &= 1 - s_\mathrm{vc}\,\text{below}(E_C;\, V_1) \\
  r^{\max} &= \dfrac{1}{\epsilon_T}(K_\mathrm{vc} B_f^{\max} - x_3) \\
  r^{\min} &= \dfrac{1}{\epsilon_T}(K_\mathrm{vc} B_f^{\min} - x_3)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_1 + \dfrac{1}{T_2}(V_\mathrm{in} - x_1) \\
  0 &= -\dot{x}_2 + \dfrac{1}{T_4}(y_1 - x_2) \\
  0 &= -\dot{x}_3 + \text{min}(\text{max}(K(V_\mathrm{ref} - V_F + s_M V_\mathrm{SMF}), r^{\min}), r^{\max}) \\
  0 &= -\dot{x}_4 + \dfrac{1}{T_\mathrm{d1}} x_5 \\
  0 &= -\dot{x}_5 + \dfrac{1}{T_\mathrm{d1}}\left[12(x_3 - x_4) - 6 x_5\right] \\
  0 &= -\dot{x}_6 + \dfrac{1}{T_w}(I_\mathrm{SMF} - x_6) \\
  0 &= -\dot{x}_7 + \dfrac{1}{T_\mathrm{d3}} x_8 \\
  0 &= -\dot{x}_8 + \dfrac{1}{T_\mathrm{d3}}\left[12(y_6 - x_7) - 6 x_8\right] \\
  0 &= -\dot{x}_9 + \dfrac{1}{T_\mathrm{m2}}(y_6 - x_8 - x_9) \\
  0 &= -\dot{x}_{10} + \dfrac{1}{T_\mathrm{m4}}(y_9 - x_{10})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -B_\mathrm{svc} + \text{clamp}(x_3 - x_5;\, B^{\min}, B^{\max}) \\
  0 &= -V_F + \text{leadlag}(y_1, x_2; T_3, T_4) \\
  0 &= -k_\mathrm{base} I_r + V_i B_\mathrm{svc} \\
  0 &= -k_\mathrm{base} I_i - V_r B_\mathrm{svc} \\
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

Symbol           | Units  | JSON         | Description                                                     | Default
-----------------|--------|--------------|-----------------------------------------------------------------|--------
$I_r$            | [p.u.] | `ir`         | Initial real terminal current into the bus on system base       |
$I_i$            | [p.u.] | `ii`         | Initial imaginary terminal current into the bus on system base  |
                 | -      | `in_service` | Initial service status                                          | `true`
$Q^\mathrm{br}$  | [p.u.] | `qbranch`    | Reactive power into the bus                                     |
$I_\mathrm{SMF}$ | [p.u.] | `ismf`       | Current of the monitored branch, not converted from system base | 0.0
$V_\mathrm{ref}$ | [p.u.] | `vref`       | Voltage-control reference                                       | 0.0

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
  x_6 &\leftarrow I_\mathrm{SMF} \\
  B_\mathrm{svc} &\leftarrow \dfrac{k_\mathrm{base} Q^\mathrm{br}}{E_C^2} \\
  V_\mathrm{in} &\leftarrow E_C - \dfrac{1}{k_\mathrm{base}} X_C E_C B_\mathrm{svc} \\
  x_1 &\leftarrow V_\mathrm{in} \\
  y_1 &\leftarrow x_1 \\
  x_2 &\leftarrow y_1 \\
  V_F &\leftarrow x_2 \\
  x_3 &\leftarrow B_\mathrm{svc} \\
  x_4 &\leftarrow x_3 \\
  x_5 &\leftarrow 0 \\
  x_7 &\leftarrow 0 \\
  x_8 &\leftarrow 0 \\
  y_6 &\leftarrow 0 \\
  x_9 &\leftarrow 0 \\
  y_9 &\leftarrow 0 \\
  x_{10} &\leftarrow 0
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|----------------------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | System base
`q`     | [p.u.] | Reactive power into the bus           | $Q^\mathrm{br}$ (system base)
`b`     | [p.u.] | Susceptance                           | $B_\mathrm{svc}$ (component base)
