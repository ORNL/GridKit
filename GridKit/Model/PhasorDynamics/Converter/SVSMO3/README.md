# SVSMO3

SVSMO3 is the WECC generic model of a static var system based on a voltage
source converter (STATCOM). It regulates the sensed terminal voltage by the
reactive current with a linear or piecewise linear slope, voltage-dependent
current limits, and an optional slow current reset.

## Notes

- The device injects reactive current only. A positive $I_t$ supplies reactive
  power to the bus.
- The regulated voltage is the terminal voltage.
- `vref` is $V_\mathrm{sched}$ and `vs` is $V_\mathrm{sig}$ in Fig. 1.
  `Vrefmin` and `Vrefmax` are power flow data in PowerWorld and act only with
  `Flag1` = 1.
- The inductive current limit equals the capacitive one. Both decrease linearly
  from `UV1` to `UV2` and from `OV1` to `OV2` and are 0 beyond. They act on the
  current order at once and on the regulator state through a 1 ms lag.
- The short-term rating needs timers: `Ishrt` must be 1, and `Tdelay1`, `I2t`,
  `Reset` and `hyst` are not parameters.
- The voltage deadband needs a timer: `dbd` must be 0, and `Kdbd` and `Tdbd`
  are not parameters.
- Mechanically switched shunts are not modeled: `ecap` must be 0, and `Iupr`,
  `Ilwr`, `TdelLC`, `Tout` and `Tmssbrk` are not parameters.
- The delay `sdelay` must be 0. The overvoltage trip is not modeled: `Vtrip`
  and `Tdelay2` are not parameters.

## Block Diagram

![SVSMO3 converter block diagram](../../../../../docs/Figures/PhasorDynamics/SVSMO3/diagram.png)

Figure 1: SVSMO3 converter model. Figure courtesy of the
[PowerWorld SVSMO3 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Switched%20Shunt%20SVSMO3.htm).

## Model Parameters

Symbol                  | Units     | JSON      | Description                                                      | Typical Value | Note
------------------------|-----------|-----------|------------------------------------------------------------------|---------------|-----------------------------
$S^\mathrm{base}$       | [MVA]     | `modbase` | Component power base                                             | 100.0         |
$X_\mathrm{C0}$         | [p.u.]    | `Xc0`     | Linear slope                                                     | 0.02          |
$T_\mathrm{C1}$         | [s]       | `Tc1`     | Voltage measurement lead time constant                           | 0.0           |
$T_\mathrm{B1}$         | [s]       | `Tb1`     | Voltage measurement lag time constant                            | 0.01          |
$K_P$                   | [p.u.]    | `Kp`      | Voltage regulator proportional gain                              | 0.0           |
$K_I$                   | [p.u./s]  | `Ki`      | Voltage regulator integral gain                                  | 100.0         |
$V_e^{\max}$            | [p.u.]    | `vemax`   | Maximum voltage error                                            | 0.2           |
$V_e^{\min}$            | [p.u.]    | `vemin`   | Minimum voltage error                                            | -0.2          |
$T_o$                   | [s]       | `To`      | Firing sequence control time constant                            | 0.01          |
$I_1^{\max}$            | [p.u.]    | `Imax1`   | Continuous current rating                                        | 1.0           |
$D_V$                   | [p.u.]    | `dbd`     | Voltage deadband                                                 | 0.0           | Must be 0
$K_\mathrm{PR}$         | [p.u.]    | `Kpr`     | Slow reset proportional gain                                     | 0.0           |
$K_\mathrm{IR}$         | [p.u./s]  | `Kir`     | Slow reset integral gain                                         | 0.01          |
$I_\mathrm{dbd}$        | [p.u.]    | `Idbd`    | Current band of the slow reset                                   | 0.5           |
$V_R^{\max}$            | [p.u.]    | `Vrmax`   | Maximum slow reset output                                        | 0.1           |
$V_R^{\min}$            | [p.u.]    | `Vrmin`   | Minimum slow reset output                                        | -0.1          |
$k_\mathrm{shrt}$       | [-]       | `Ishrt`   | Short-term current rating as a multiple of the continuous rating | 1.0           | Must be 1
$V_\mathrm{UV1}$        | [p.u.]    | `UV1`     | Voltage below which the current limits decrease                  | 0.5           |
$V_\mathrm{UV2}$        | [p.u.]    | `UV2`     | Undervoltage at which the current limits reach 0                 | 0.2           |
$V_\mathrm{OV1}$        | [p.u.]    | `OV1`     | Voltage above which the current limits decrease                  | 1.2           |
$V_\mathrm{OV2}$        | [p.u.]    | `OV2`     | Overvoltage at which the current limits reach 0                  | 1.3           |
$s_\mathrm{MSS}$        | [boolean] | `ecap`    | Mechanically switched shunt flag                                 | `false`       | Must be 0
$T_\mathrm{s}$          | [s]       | `sdelay`  | Delay                                                            | 0.0           | Must be 0
$s_R$                   | [boolean] | `Flag1`   | Slow reset flag                                                  | `false`       |
$s_\mathrm{NL}$         | [boolean] | `Flag2`   | Slope flag                                                       | `false`       | 0 linear; 1 piecewise linear
$X_\mathrm{C1}$         | [p.u.]    | `Xc1`     | Slope above the upper voltage breakpoint                         | 0.02          |
$X_\mathrm{C2}$         | [p.u.]    | `Xc2`     | Slope between the breakpoints                                    | 0.02          |
$X_\mathrm{C3}$         | [p.u.]    | `Xc3`     | Slope below the lower voltage breakpoint                         | 0.02          |
$V_1$                   | [p.u.]    | `V1`      | Upper voltage breakpoint of the slope                            | 1.05          |
$V_2$                   | [p.u.]    | `V2`      | Lower voltage breakpoint of the slope                            | 0.95          |
$T_\mathrm{C2}$         | [s]       | `Tc2`     | Transient gain reduction lead time constant                      | 0.05          |
$T_\mathrm{B2}$         | [s]       | `Tb2`     | Transient gain reduction lag time constant                       | 0.05          |
$V_\mathrm{ref}^{\min}$ | [p.u.]    | `Vrefmin` | Minimum reference                                                | 0.8           | Used with the slow reset
$V_\mathrm{ref}^{\max}$ | [p.u.]    | `Vrefmax` | Maximum reference                                                | 1.2           | Used with the slow reset

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{B1}, T_o, T_\mathrm{B2}\} \\
  S^\mathrm{base} &> 0 \\
  X_\mathrm{C0}, T_\mathrm{C1}, K_P, D_V, K_\mathrm{PR}, K_\mathrm{IR}, T_\mathrm{s}, X_\mathrm{C1}, X_\mathrm{C2}, X_\mathrm{C3}, T_\mathrm{C2} &\ge 0 \\
  s_\mathrm{MSS}, s_R, s_\mathrm{NL} &\in \{0, 1\} \\
  D_V &= 0 \\
  k_\mathrm{shrt} &= 1 \\
  s_\mathrm{MSS} &= 0 \\
  T_\mathrm{s} &= 0 \\
  K_I &> 0 \\
  I_1^{\max} &> 0 \\
  I_\mathrm{dbd} &> 0 \\
  V_e^{\min} &< 0 < V_e^{\max} \\
  V_R^{\min} &< 0 < V_R^{\max} \\
  0 &\le V_\mathrm{UV2} < V_\mathrm{UV1} < V_\mathrm{OV1} < V_\mathrm{OV2} \\
  V_2 &< V_1 \\
  V_\mathrm{ref}^{\min} &< V_\mathrm{ref}^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}}
\end{aligned}
```

## Model Ports

Name      | Port   | Init  | Description
----------|--------|-------|--------------------------------------
`bus`     | Bus    | Known | Terminal bus voltage
`vref`    | Input  | Known | Voltage-control reference
`vs`      | Input  | Known | Auxiliary voltage signal
`ir`      | Output | Known | Terminal current, real component
`ii`      | Output | Known | Terminal current, imaginary component
`qbranch` | Output | Known | Reactive power into the bus

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description                    | Note
-------|--------|--------------------------------|----------------------------------
$x_1$  | [p.u.] | Voltage measurement state      | State 1 in Fig. 1
$x_2$  | [p.u.] | Voltage regulator integrator   | State 2 in Fig. 1; component base
$I_t$  | [p.u.] | Reactive current               | State 3 in Fig. 1; component base
$x_4$  | [p.u.] | Slow reset integrator          | State 4 in Fig. 1
$x_5$  | [p.u.] | Transient gain reduction state | State 5 in Fig. 1

#### Algebraic

Symbol                      | Units  | Description                           | Note
----------------------------|--------|---------------------------------------|-----------------------------------------
$V_M$                       | [p.u.] | Sensed voltage                        | $V_r$ in Fig. 1
$V_\mathrm{comp}$           | [p.u.] | Sensed voltage with slope             |
$V_\mathrm{ref}^\mathrm{c}$ | [p.u.] | Reference with slow reset             |
$I^\mathrm{lim}$            | [p.u.] | Current limit                         | Component base
$I_\mathrm{ord}$            | [p.u.] | Current order                         | Component base
$I_r$                       | [p.u.] | Terminal current, real component      | System base; published through `ir`
$I_i$                       | [p.u.] | Terminal current, imaginary component | System base; published through `ii`
$Q^\mathrm{br}$             | [p.u.] | Reactive power into the bus           | System base; published through `qbranch`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                           | Note
-----------------|--------|---------------------------------------|-------------------
$V_r$            | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$            | [p.u.] | Terminal voltage, imaginary component | Bus input
$V_\mathrm{ref}$ | [p.u.] | Voltage-control reference             | Signal port `vref`
$V_S$            | [p.u.] | Auxiliary voltage signal              | Signal port `vs`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`below`](../../../../CommonMath.md#below), [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`leadlag`](../../../../CommonMath.md#lead-lag), [`linseg`](../../../../CommonMath.md#linear-segment), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  e_I &= -\text{deadband2}(I_t;\, -I_\mathrm{dbd}, I_\mathrm{dbd}) \\
  e_V &= \text{clamp}(V_\mathrm{ref}^\mathrm{c} + V_S - V_\mathrm{comp};\, V_e^{\min}, V_e^{\max}) \\
  y_5 &= \text{leadlag}(e_V, x_5; T_\mathrm{C2}, T_\mathrm{B2}) \\
  r^{\max} &= \dfrac{1}{\epsilon_T}(I^\mathrm{lim} - x_2) \\
  r^{\min} &= \dfrac{1}{\epsilon_T}(-I^\mathrm{lim} - x_2)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_1 + \dfrac{1}{T_\mathrm{B1}}(E_C - x_1) \\
  0 &= -\dot{x}_2 + \text{min}(\text{max}(K_I y_5, r^{\min}), r^{\max}) \\
  0 &= -\dot{I}_t + \dfrac{1}{T_o}(I_\mathrm{ord} - I_t) \\
  0 &= -\dot{x}_4 + s_R\,\text{antiwindup}(x_4, K_\mathrm{IR} e_I;\, V_R^{\min}, V_R^{\max}) \\
  0 &= -\dot{x}_5 + \dfrac{1}{T_\mathrm{B2}}(e_V - x_5)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_M + \text{leadlag}(E_C, x_1; T_\mathrm{C1}, T_\mathrm{B1}) \\
  0 &= -V_\mathrm{comp} + V_M + I_t\left\{X_\mathrm{C0} + s_\mathrm{NL}\left[X_\mathrm{C1} - X_\mathrm{C0} + (X_\mathrm{C2} - X_\mathrm{C1})\,\text{below}(V_M;\, V_1) + (X_\mathrm{C3} - X_\mathrm{C2})\,\text{below}(V_M;\, V_2)\right]\right\} \\
  0 &= -V_\mathrm{ref}^\mathrm{c} + V_\mathrm{ref} + s_R\left[\text{clamp}\left(V_\mathrm{ref} + \text{clamp}(K_\mathrm{PR} e_I + x_4;\, V_R^{\min}, V_R^{\max});\, V_\mathrm{ref}^{\min}, V_\mathrm{ref}^{\max}\right) - V_\mathrm{ref}\right] \\
  0 &= -I^\mathrm{lim} + I_1^{\max}\left[\text{linseg}(V_M;\, V_\mathrm{UV2}, V_\mathrm{UV1}, 1) - \text{linseg}(V_M;\, V_\mathrm{OV1}, V_\mathrm{OV2}, 1)\right] \\
  0 &= -I_\mathrm{ord} + \text{clamp}(K_P y_5 + x_2;\, -I^\mathrm{lim}, I^\mathrm{lim}) \\
  0 &= -k_\mathrm{base} E_C I_r + V_i I_t \\
  0 &= -k_\mathrm{base} E_C I_i - V_r I_t \\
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

Symbol           | Units  | JSON         | Description                                                    | Default
-----------------|--------|--------------|----------------------------------------------------------------|--------
$I_r$            | [p.u.] | `ir`         | Initial real terminal current into the bus on system base      |
$I_i$            | [p.u.] | `ii`         | Initial imaginary terminal current into the bus on system base |
                 | -      | `in_service` | Initial service status                                         | `true`
$Q^\mathrm{br}$  | [p.u.] | `qbranch`    | Reactive power into the bus                                    |
$V_S$            | [p.u.] | `vs`         | Auxiliary voltage signal                                       | 0.0
$V_\mathrm{ref}$ | [p.u.] | `vref`       | Voltage-control reference                                      | 0.0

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
  x_1 &\leftarrow E_C \\
  V_M &\leftarrow x_1 \\
  I^\mathrm{lim} &\leftarrow I_1^{\max}\left[\text{linseg}(V_M;\, V_\mathrm{UV2}, V_\mathrm{UV1}, 1) - \text{linseg}(V_M;\, V_\mathrm{OV1}, V_\mathrm{OV2}, 1)\right] \\
  I_t &\leftarrow \dfrac{k_\mathrm{base} Q^\mathrm{br}}{E_C} \\
  V_\mathrm{comp} &\leftarrow V_M + I_t\left\{X_\mathrm{C0} + s_\mathrm{NL}\left[X_\mathrm{C1} - X_\mathrm{C0} + (X_\mathrm{C2} - X_\mathrm{C1})\,\text{below}(V_M;\, V_1) + (X_\mathrm{C3} - X_\mathrm{C2})\,\text{below}(V_M;\, V_2)\right]\right\} \\
  x_2 &\leftarrow I_t \\
  e_I &\leftarrow -\text{deadband2}(I_t;\, -I_\mathrm{dbd}, I_\mathrm{dbd}) \\
  x_4 &\leftarrow 0 \\
  V_\mathrm{ref}^\mathrm{c} &\leftarrow V_\mathrm{ref} + s_R\left[\text{clamp}\left(V_\mathrm{ref} + \text{clamp}(K_\mathrm{PR} e_I + x_4;\, V_R^{\min}, V_R^{\max});\, V_\mathrm{ref}^{\min}, V_\mathrm{ref}^{\max}\right) - V_\mathrm{ref}\right] \\
  e_V &\leftarrow \text{clamp}(V_\mathrm{ref}^\mathrm{c} + V_S - V_\mathrm{comp};\, V_e^{\min}, V_e^{\max}) \\
  x_5 &\leftarrow e_V \\
  y_5 &\leftarrow x_5 \\
  I_\mathrm{ord} &\leftarrow \text{clamp}(K_P y_5 + x_2;\, -I^\mathrm{lim}, I^\mathrm{lim})
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|------------------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | System base
`q`     | [p.u.] | Reactive power into the bus           | $Q^\mathrm{br}$ (system base)
`it`    | [p.u.] | Reactive current                      | $I_t$ (component base)
