# SVSMO1

SVSMO1 is the WECC generic model of a static var system with continuous
susceptance control. It regulates the sensed terminal voltage with a linear or
piecewise linear slope, and a slow regulator can return the susceptance to a
band.

## Notes

- The device injects reactive current only. A positive susceptance supplies
  reactive power to the bus.
- The PowerWorld model is on the system base: its data apply directly when
  `mva` is the system base. The regulated voltage is the terminal voltage.
- `vref` is $V_\mathrm{sched}$ and `vs` is $V_\mathrm{sig}$ in Fig. 1.
  `Vrefmin` and `Vrefmax` are power flow data in PowerWorld and act only with
  the slow regulator.
- The slow regulator is on when `Kps` or `Kis` is positive. Fig. 1 does not
  define its reference: the model uses the band `Bsis` - `Eps` to `Bscs` +
  `Eps`, with the limiter form of
  [SVSMO3](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Switched%20Shunt%20SVSMO3.htm).
- Fig. 1 does not define the piecewise linear slope: the model uses the rule of
  SVSMO3.
- The undervoltage strategy lowers the capacitive limit to `UVSBmax` while the
  sensed voltage is below `UV1`. The limit acts on the susceptance order at
  once and on the regulator state through a 1 ms lag.
- Mechanically switched shunts are not modeled: `Flag1` must be 0, and `Blcs`,
  `Blis`, `Tmssbrk`, `Tdelay1`, `Tdelay2` and `Tout` are not parameters.
- The short-term rating, the voltage deadband and the PLL delay need timers:
  `Tshrt`, `Vdbd1` and `PLLdelay` must be 0, and `Bshrt`, `Vdbd2` and `Tdbd`
  are not parameters.
- The overvoltage strategy, which Fig. 1 does not define, and the voltage trips
  are not modeled: `UV2`, `UVT`, `OV1`, `OV2`, `UVtm1`, `UVtm2`, `OVtm1` and
  `OVtm2` are not parameters.

## Block Diagram

![SVSMO1 converter block diagram](../../../../../docs/Figures/PhasorDynamics/SVSMO1/diagram.png)

Figure 1: SVSMO1 converter model. Figure courtesy of the
[PowerWorld SVSMO1 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Switched%20Shunt%20SVSMO1.htm).

## Model Parameters

Symbol                  | Units     | JSON       | Description                                          | Typical Value | Note
------------------------|-----------|------------|------------------------------------------------------|---------------|--------------------------------------
$S^\mathrm{base}$       | [MVA]     | `mva`      | Component power base                                 | 100.0         |
$B_\mathrm{UV}^{\max}$  | [p.u.]    | `UVSBmax`  | Maximum susceptance during the undervoltage strategy | 0.0           |
$V_\mathrm{UV1}$        | [p.u.]    | `UV1`      | Undervoltage setpoint 1                              | 0.5           | 0 turns the undervoltage strategy off
$s_\mathrm{MSS}$        | [boolean] | `Flag1`    | Mechanically switched shunt flag                     | `false`       | Must be 0
$s_\mathrm{NL}$         | [boolean] | `Flag2`    | Slope flag                                           | `false`       | 0 linear; 1 piecewise linear
$X_\mathrm{C1}$         | [p.u.]    | `Xc1`      | Linear slope, or slope above the upper breakpoint    | 0.02          |
$X_\mathrm{C2}$         | [p.u.]    | `Xc2`      | Slope between the breakpoints                        | 0.02          |
$X_\mathrm{C3}$         | [p.u.]    | `Xc3`      | Slope below the lower breakpoint                     | 0.02          |
$V_\mathrm{up}$         | [p.u.]    | `Vup`      | Upper voltage breakpoint of the slope                | 1.05          |
$V_\mathrm{low}$        | [p.u.]    | `Vlow`     | Lower voltage breakpoint of the slope                | 0.95          |
$T_\mathrm{C1}$         | [s]       | `Tc1`      | Voltage measurement lead time constant               | 0.0           |
$T_\mathrm{B1}$         | [s]       | `Tb1`      | Voltage measurement lag time constant                | 0.01          |
$T_\mathrm{C2}$         | [s]       | `Tc2`      | Transient gain reduction lead time constant          | 0.05          |
$T_\mathrm{B2}$         | [s]       | `Tb2`      | Transient gain reduction lag time constant           | 0.05          |
$K_\mathrm{PV}$         | [p.u.]    | `Kpv`      | Voltage regulator proportional gain                  | 0.0           |
$K_\mathrm{IV}$         | [p.u./s]  | `Kiv`      | Voltage regulator integral gain                      | 100.0         |
$V_e^{\max}$            | [p.u.]    | `Vemax`    | Maximum voltage error                                | 0.2           |
$V_e^{\min}$            | [p.u.]    | `Vemin`    | Minimum voltage error                                | -0.2          |
$T_2$                   | [s]       | `T2`       | Firing delay time constant                           | 0.01          |
$B^{\max}$              | [p.u.]    | `Bmax`     | Continuous maximum capacitive susceptance            | 1.0           |
$B^{\min}$              | [p.u.]    | `Bmin`     | Continuous minimum inductive susceptance             | -0.5          |
$T_\mathrm{shrt}$       | [s]       | `Tshrt`    | Short-term rating time                               | 0.0           | Must be 0
$K_\mathrm{PS}$         | [p.u.]    | `Kps`      | Slow regulator proportional gain                     | 0.0           |
$K_\mathrm{IS}$         | [p.u./s]  | `Kis`      | Slow regulator integral gain                         | 0.0           |
$V_R^{\max}$            | [p.u.]    | `Vrmax`    | Maximum slow regulator output                        | 0.1           |
$V_R^{\min}$            | [p.u.]    | `Vrmin`    | Minimum slow regulator output                        | -0.1          |
$D_1$                   | [p.u.]    | `Vdbd1`    | Voltage deadband                                     | 0.0           | Must be 0
$T_\mathrm{PLL}$        | [s]       | `PLLdelay` | PLL recovery delay                                   | 0.0           | Must be 0
$\Delta Q$              | [Mvar]    | `Eps`      | Increase of the slow regulator band                  | 0.0           |
$Q_\mathrm{cs}$         | [Mvar]    | `Bscs`     | Capacitive end of the slow regulator band            | 50.0          |
$Q_\mathrm{is}$         | [Mvar]    | `Bsis`     | Inductive end of the slow regulator band             | -25.0         |
$V_\mathrm{ref}^{\min}$ | [p.u.]    | `Vrefmin`  | Minimum reference                                    | 0.8           | Used with the slow regulator
$V_\mathrm{ref}^{\max}$ | [p.u.]    | `Vrefmax`  | Maximum reference                                    | 1.2           | Used with the slow regulator

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{B1}, T_\mathrm{B2}, T_2\} \\
  S^\mathrm{base} &> 0 \\
  V_\mathrm{UV1}, X_\mathrm{C1}, X_\mathrm{C2}, X_\mathrm{C3}, T_\mathrm{C1}, T_\mathrm{C2}, K_\mathrm{PV}, T_\mathrm{shrt}, K_\mathrm{PS}, K_\mathrm{IS}, D_1, T_\mathrm{PLL}, \Delta Q &\ge 0 \\
  s_\mathrm{MSS}, s_\mathrm{NL} &\in \{0, 1\} \\
  s_\mathrm{MSS} &= 0 \\
  T_\mathrm{shrt} &= 0 \\
  D_1 &= 0 \\
  T_\mathrm{PLL} &= 0 \\
  K_\mathrm{IV} &> 0 \\
  V_\mathrm{low} &< V_\mathrm{up} \\
  V_e^{\min} &< 0 < V_e^{\max} \\
  B^{\min} &< B_\mathrm{UV}^{\max} \le B^{\max} \\
  V_R^{\min} &< 0 < V_R^{\max} \\
  Q_\mathrm{is} &< Q_\mathrm{cs} \\
  V_\mathrm{ref}^{\min} &< V_\mathrm{ref}^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  s_B &= \begin{cases} 1 & K_\mathrm{PS} > 0 \text{ or } K_\mathrm{IS} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  b^{\max} &= \dfrac{1}{S^\mathrm{base}}(Q_\mathrm{cs} + \Delta Q) \\
  b^{\min} &= \dfrac{1}{S^\mathrm{base}}(Q_\mathrm{is} - \Delta Q)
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

Symbol           | Units  | Description                    | Note
-----------------|--------|--------------------------------|----------------------------------
$x_1$            | [p.u.] | Voltage measurement state      | State 1 in Fig. 1
$x_2$            | [p.u.] | Voltage regulator integrator   | State 2 in Fig. 1; component base
$B_\mathrm{svc}$ | [p.u.] | Susceptance                    | State 3 in Fig. 1; component base
$x_4$            | [p.u.] | Slow regulator integrator      | State 4 in Fig. 1
$x_5$            | [p.u.] | Transient gain reduction state | State 5 in Fig. 1

#### Algebraic

Symbol                      | Units  | Description                           | Note
----------------------------|--------|---------------------------------------|-----------------------------------------
$V_M$                       | [p.u.] | Sensed voltage                        | $V_r$ in Fig. 1
$V_\mathrm{comp}$           | [p.u.] | Sensed voltage with slope             |
$V_\mathrm{ref}^\mathrm{c}$ | [p.u.] | Reference with slow regulator         |
$B^\mathrm{lim}$            | [p.u.] | Capacitive limit                      | Component base
$B_\mathrm{ord}$            | [p.u.] | Susceptance order                     | Component base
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

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`below`](../../../../CommonMath.md#below), [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`leadlag`](../../../../CommonMath.md#lead-lag), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  e_B &= -\text{deadband2}(B_\mathrm{svc};\, b^{\min}, b^{\max}) \\
  e_V &= \text{clamp}(V_\mathrm{ref}^\mathrm{c} + V_S - V_\mathrm{comp};\, V_e^{\min}, V_e^{\max}) \\
  y_5 &= \text{leadlag}(e_V, x_5; T_\mathrm{C2}, T_\mathrm{B2}) \\
  r^{\max} &= \dfrac{1}{\epsilon_T}(B^\mathrm{lim} - x_2) \\
  r^{\min} &= \dfrac{1}{\epsilon_T}(B^{\min} - x_2)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_1 + \dfrac{1}{T_\mathrm{B1}}(E_C - x_1) \\
  0 &= -\dot{x}_2 + \text{min}(\text{max}(K_\mathrm{IV} y_5, r^{\min}), r^{\max}) \\
  0 &= -\dot{B}_\mathrm{svc} + \dfrac{1}{T_2}(B_\mathrm{ord} - B_\mathrm{svc}) \\
  0 &= -\dot{x}_4 + s_B\,\text{antiwindup}(x_4, K_\mathrm{IS} e_B;\, V_R^{\min}, V_R^{\max}) \\
  0 &= -\dot{x}_5 + \dfrac{1}{T_\mathrm{B2}}(e_V - x_5)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_M + \text{leadlag}(E_C, x_1; T_\mathrm{C1}, T_\mathrm{B1}) \\
  0 &= -V_\mathrm{comp} + V_M + V_M B_\mathrm{svc}\left\{X_\mathrm{C1} + s_\mathrm{NL}\left[(X_\mathrm{C3} - X_\mathrm{C2})\,\text{below}(V_M;\, V_\mathrm{low}) + (X_\mathrm{C2} - X_\mathrm{C1})\,\text{below}(V_M;\, V_\mathrm{up})\right]\right\} \\
  0 &= -V_\mathrm{ref}^\mathrm{c} + V_\mathrm{ref} + s_B\left[\text{clamp}\left(V_\mathrm{ref} + \text{clamp}(K_\mathrm{PS} e_B + x_4;\, V_R^{\min}, V_R^{\max});\, V_\mathrm{ref}^{\min}, V_\mathrm{ref}^{\max}\right) - V_\mathrm{ref}\right] \\
  0 &= -B^\mathrm{lim} + B_\mathrm{UV}^{\max} + (B^{\max} - B_\mathrm{UV}^{\max})\,\text{above}(V_M;\, V_\mathrm{UV1}) \\
  0 &= -B_\mathrm{ord} + \text{clamp}(K_\mathrm{PV} y_5 + x_2;\, B^{\min}, B^\mathrm{lim}) \\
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
  B^\mathrm{lim} &\leftarrow B_\mathrm{UV}^{\max} + (B^{\max} - B_\mathrm{UV}^{\max})\,\text{above}(V_M;\, V_\mathrm{UV1}) \\
  B_\mathrm{svc} &\leftarrow \dfrac{k_\mathrm{base} Q^\mathrm{br}}{E_C^2} \\
  V_\mathrm{comp} &\leftarrow V_M + V_M B_\mathrm{svc}\left\{X_\mathrm{C1} + s_\mathrm{NL}\left[(X_\mathrm{C3} - X_\mathrm{C2})\,\text{below}(V_M;\, V_\mathrm{low}) + (X_\mathrm{C2} - X_\mathrm{C1})\,\text{below}(V_M;\, V_\mathrm{up})\right]\right\} \\
  x_2 &\leftarrow B_\mathrm{svc} \\
  e_B &\leftarrow -\text{deadband2}(B_\mathrm{svc};\, b^{\min}, b^{\max}) \\
  x_4 &\leftarrow 0 \\
  V_\mathrm{ref}^\mathrm{c} &\leftarrow V_\mathrm{ref} + s_B\left[\text{clamp}\left(V_\mathrm{ref} + \text{clamp}(K_\mathrm{PS} e_B + x_4;\, V_R^{\min}, V_R^{\max});\, V_\mathrm{ref}^{\min}, V_\mathrm{ref}^{\max}\right) - V_\mathrm{ref}\right] \\
  e_V &\leftarrow \text{clamp}(V_\mathrm{ref}^\mathrm{c} + V_S - V_\mathrm{comp};\, V_e^{\min}, V_e^{\max}) \\
  x_5 &\leftarrow e_V \\
  y_5 &\leftarrow x_5 \\
  B_\mathrm{ord} &\leftarrow \text{clamp}(K_\mathrm{PV} y_5 + x_2;\, B^{\min}, B^\mathrm{lim})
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
