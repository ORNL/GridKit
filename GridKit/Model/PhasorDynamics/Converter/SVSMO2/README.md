# SVSMO2

SVSMO2 is the WECC generic model of a static var system with thyristor switched
capacitors and reactors. Its susceptance changes in steps: a look-up table
gives the level that is closest to the order of the voltage regulator.

## Notes

- The device injects reactive current only. A positive susceptance supplies
  reactive power to the bus.
- The voltage measurement, the slope and the slow regulator are those of
  [SVSMO1](../SVSMO1/README.md), with the same meaning of `vref`, `vs`,
  `Vrefmin` and `Vrefmax`. The PowerWorld data apply directly when `mva` is the
  system base.
- `Qbr1` to `Qbr4` are the power flow data of the thyristor switched branches.
  They define the table and its limits $B^{\min}$ and $B^{\max}$.
- The deadband after the regulator in Fig. 1 is `dbb`: the level changes when
  the order passes the midpoint of two levels by `dbb`.
- Below `UV1` the capacitive limit is `UVSBmax`, and after more than `UVtm1` it
  remains for `PLLdelay` after the recovery. Below `UV2` and above `OV1` the
  device goes to its inductive limit.
- The voltage deadband compares the sensed voltage with the reference. A trip
  is permanent.
- `Tshrt` must be 0, and `Bshrt` is not a parameter: the table has no level
  above $B^{\max}$.
- Mechanically switched shunts are not modeled: `Flag1` must be 0, and `Blcs`,
  `Blis`, `Tmssbrk`, `Tdelay1`, `Tdelay2` and `Tout` are not parameters.

## Block Diagram

![SVSMO2 converter block diagram](../../../../../docs/Figures/PhasorDynamics/SVSMO2/diagram.png)

Figure 1: SVSMO2 converter model. Figure courtesy of the
[PowerWorld SVSMO2 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Switched%20Shunt%20SVSMO2.htm).

## Model Parameters

Symbol                  | Units     | JSON       | Description                                          | Typical Value | Note
------------------------|-----------|------------|------------------------------------------------------|---------------|------------------------------------------------
$S^\mathrm{base}$       | [MVA]     | `mva`      | Component power base                                 | 100.0         |
$B_\mathrm{UV}^{\max}$  | [p.u.]    | `UVSBmax`  | Maximum susceptance during the undervoltage strategy | 0.0           |
$V_\mathrm{UV1}$        | [p.u.]    | `UV1`      | Undervoltage setpoint 1                              | 0.5           | 0 turns the undervoltage strategy off
$V_\mathrm{UV2}$        | [p.u.]    | `UV2`      | Undervoltage setpoint 2                              | 0.3           | 0 turns the inductive limit off
$V_\mathrm{UVT}$        | [p.u.]    | `UVT`      | Undervoltage trip setpoint                           | 0.5           | 0 turns the trip off
$V_\mathrm{OV1}$        | [p.u.]    | `OV1`      | Overvoltage setpoint 1                               | 1.2           | 0 turns the overvoltage strategy and trip 1 off
$V_\mathrm{OV2}$        | [p.u.]    | `OV2`      | Overvoltage setpoint 2                               | 1.3           | 0 turns trip 2 off
$T_\mathrm{UV1}$        | [s]       | `UVtm1`    | Undervoltage time 1                                  | 1.0           |
$T_\mathrm{UVT}$        | [s]       | `UVtm2`    | Undervoltage trip time                               | 7.0           |
$T_\mathrm{OV1}$        | [s]       | `OVtm1`    | Overvoltage trip time 1                              | 1.0           |
$T_\mathrm{OV2}$        | [s]       | `OVtm2`    | Overvoltage trip time 2                              | 0.25          |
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
$T_\mathrm{shrt}$       | [s]       | `Tshrt`    | Short-term rating time                               | 0.0           | Must be 0
$K_\mathrm{PS}$         | [p.u.]    | `Kps`      | Slow regulator proportional gain                     | 0.0           |
$K_\mathrm{IS}$         | [p.u./s]  | `Kis`      | Slow regulator integral gain                         | 0.0           |
$V_R^{\max}$            | [p.u.]    | `Vrmax`    | Maximum slow regulator output                        | 0.1           |
$V_R^{\min}$            | [p.u.]    | `Vrmin`    | Minimum slow regulator output                        | -0.1          |
$D_1$                   | [p.u.]    | `Vdbd1`    | Voltage deadband                                     | 0.0           | 0 turns the voltage deadband off
$D_2$                   | [p.u.]    | `Vdbd2`    | Inner voltage deadband                               | 0.0           |
$T_D$                   | [s]       | `Tdbd`     | Time inside the inner deadband to return             | 0.1           |
$T_\mathrm{PLL}$        | [s]       | `PLLdelay` | PLL recovery delay                                   | 0.1           |
$\Delta Q$              | [Mvar]    | `Eps`      | Increase of the slow regulator band                  | 0.0           |
$Q_\mathrm{cs}$         | [Mvar]    | `Bscs`     | Capacitive end of the slow regulator band            | 50.0          |
$Q_\mathrm{is}$         | [Mvar]    | `Bsis`     | Inductive end of the slow regulator band             | -25.0         |
$D_e$                   | [p.u.]    | `dbe`      | Voltage error deadband                               | 0.01          |
$D_B$                   | [p.u.]    | `dbb`      | Susceptance deadband                                 | 0.02          | Component base
$Q_1$                   | [Mvar]    | `Qbr1`     | Reactive power of branch 1 at nominal voltage        | 25.0          | Positive for a capacitor; 0 without the branch
$Q_2$                   | [Mvar]    | `Qbr2`     | Reactive power of branch 2 at nominal voltage        | 50.0          | Positive for a capacitor; 0 without the branch
$Q_3$                   | [Mvar]    | `Qbr3`     | Reactive power of branch 3 at nominal voltage        | -50.0         | Positive for a capacitor; 0 without the branch
$Q_4$                   | [Mvar]    | `Qbr4`     | Reactive power of branch 4 at nominal voltage        | 0.0           | Positive for a capacitor; 0 without the branch
$V_\mathrm{ref}^{\min}$ | [p.u.]    | `Vrefmin`  | Minimum reference                                    | 0.8           | Used with the slow regulator
$V_\mathrm{ref}^{\max}$ | [p.u.]    | `Vrefmax`  | Maximum reference                                    | 1.2           | Used with the slow regulator

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{B1}, T_\mathrm{B2}, T_2, T_\mathrm{UV1}, T_\mathrm{UVT}, T_\mathrm{OV1}, T_\mathrm{OV2}, T_D, T_\mathrm{PLL}\} \\
  S^\mathrm{base} &> 0 \\
  X_\mathrm{C1}, X_\mathrm{C2}, X_\mathrm{C3}, T_\mathrm{C1}, T_\mathrm{C2}, K_\mathrm{PV}, T_\mathrm{shrt}, K_\mathrm{PS}, K_\mathrm{IS}, D_1, \Delta Q &\ge 0 \\
  s_\mathrm{MSS}, s_\mathrm{NL} &\in \{0, 1\} \\
  s_\mathrm{MSS} &= 0 \\
  T_\mathrm{shrt} &= 0 \\
  0 &\le V_\mathrm{UV1}, V_\mathrm{UV2}, V_\mathrm{UVT} < 1 \\
  V_\mathrm{OV1} &= 0 \text{ or } V_\mathrm{OV1} > 1 \\
  V_\mathrm{OV2} &= 0 \text{ or } V_\mathrm{OV2} > 1 \\
  D_1 &= 0 \text{ or } s_\mathrm{NL} + K_\mathrm{PS} + K_\mathrm{IS} = 0 \\
  0 &< D_2 \le D_1 \quad D_1 > 0 \\
  K_\mathrm{IV}, D_e, D_B &> 0 \\
  V_\mathrm{low} &< V_\mathrm{up} \\
  V_e^{\min} &< 0 < V_e^{\max} \\
  V_R^{\min} &< 0 < V_R^{\max} \\
  Q_\mathrm{is} &< Q_\mathrm{cs} \\
  V_\mathrm{ref}^{\min} &< V_\mathrm{ref}^{\max} \\
  B^{\min} &\le B_\mathrm{UV}^{\max} \le B^{\max} \\
  B_j &= B_{j-1} \text{ or } B_j - B_{j-1} > 2D_B \quad j = 1, \dots, 15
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
  b^{\min} &= \dfrac{1}{S^\mathrm{base}}(Q_\mathrm{is} - \Delta Q) \\
  m_k &= \begin{cases} 1 & V_k > 0 \\
  0 & \text{otherwise} \end{cases} \quad k \in \{\mathrm{UV1}, \mathrm{UV2}, \mathrm{UVT}, \mathrm{OV1}, \mathrm{OV2}\} \\
  m_D &= \begin{cases} 1 & D_1 > 0 \\
  0 & \text{otherwise} \end{cases} \\
  h_n &= \begin{cases} 1/D_n^2 & D_1 > 0 \\
  0 & \text{otherwise} \end{cases} \quad n = 1, 2 \\
  \bar{B}_j &= \dfrac{1}{2}(B_{j-1} + B_j) \quad j = 1, \dots, 15 \\
  B^{\min} &= B_0 \\
  B^{\max} &= B_{15} \\
  T_r &= 5 \times 10^{-3} \\
  T_s &= 5 \times 10^{-3}
\end{aligned}
```

The levels $B_0$ to $B_{15}$ are the distinct sums of $Q_n/S^\mathrm{base}$ over
the subsets of the four branches, in ascending order. The largest one fills the
remaining places.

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

Symbol           | Units  | Description                              | Note
-----------------|--------|------------------------------------------|----------------------------------
$x_1$            | [p.u.] | Voltage measurement state                | State 1 in Fig. 1
$x_2$            | [p.u.] | Voltage regulator integrator             | State 2 in Fig. 1; component base
$B_\mathrm{svc}$ | [p.u.] | Susceptance                              | State 3 in Fig. 1; component base
$x_4$            | [p.u.] | Slow regulator integrator                | State 4 in Fig. 1
$x_5$            | [p.u.] | Transient gain reduction state           | State 5 in Fig. 1
$s_j$            | [-]    | Level j reached                          | j = 1, ..., 15
$x_k$            | [-]    | Normalized timer k                       | k = UV1, UVT, OV1, OV2
$s_P$            | [-]    | PLL recovery pending                     |
$x_P$            | [-]    | Normalized timer of the PLL recovery     |
$s_D$            | [-]    | Voltage outside the deadband             |
$x_D$            | [-]    | Normalized timer of the voltage deadband |
$s$              | [-]    | Trip command                             |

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

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`below`](../../../../CommonMath.md#below), [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`latch`](../../../../CommonMath.md#latch), [`leadlag`](../../../../CommonMath.md#lead-lag), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum), [`sigmoid`](../../../../CommonMath.md#logistic-function).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  d_k &= \dfrac{1}{V_k^2 - 1}(V_M^2 - V_k^2) \quad k \in \{\mathrm{UV1}, \mathrm{UV2}, \mathrm{UVT}, \mathrm{OV1}, \mathrm{OV2}\} \\
  p_k &= m_k\,\sigma(d_k) \quad k \in \{\mathrm{UV1}, \mathrm{UV2}, \mathrm{UVT}, \mathrm{OV1}, \mathrm{OV2}\} \\
  f_k &= \dfrac{p_k}{T_k} - \dfrac{1}{T_r}(1 - p_k)x_k \quad k \in \{\mathrm{UV1}, \mathrm{UVT}, \mathrm{OV1}, \mathrm{OV2}\} \\
  p_P &= (1 - p_\mathrm{UV1})\,\sigma\left(s_P - \tfrac{1}{4}\right) \\
  f_P &= \dfrac{p_P}{T_\mathrm{PLL}} - \dfrac{1}{T_r}(1 - p_P)x_P \\
  u_\mathrm{UV} &= 1 - (1 - p_\mathrm{UV1})\left[1 - \sigma\left(s_P - \tfrac{1}{2}\right)\right] \\
  e_D &= V_\mathrm{ref}^\mathrm{c} - V_M \\
  a_D &= \sigma(h_1 e_D^2 - 1) \\
  p_D &= \sigma(1 - h_2 e_D^2)\,\sigma\left(s_D - \tfrac{1}{4}\right) \\
  f_D &= \dfrac{p_D}{T_D} - \dfrac{1}{T_r}(1 - p_D)x_D \\
  e_B &= -\text{deadband2}(B_\mathrm{svc};\, b^{\min}, b^{\max}) \\
  e &= V_\mathrm{ref}^\mathrm{c} + V_S - V_\mathrm{comp} \\
  e_V &= \left[1 - m_D + m_D\,\sigma\left(s_D - \tfrac{1}{2}\right)\right]\text{clamp}\left(D_e\,\text{deadband2}\left(\dfrac{1}{D_e}e;\, -1, 1\right);\, V_e^{\min}, V_e^{\max}\right) \\
  y_5 &= \text{leadlag}(e_V, x_5; T_\mathrm{C2}, T_\mathrm{B2}) \\
  r^{\max} &= \dfrac{1}{\epsilon_T}(B^\mathrm{lim} - x_2) \\
  r^{\min} &= \dfrac{1}{\epsilon_T}(B^{\min} - x_2) \\
  B_\mathrm{tab} &= B_0 + \sum_{j=1}^{15} (B_j - B_{j-1})\,\sigma\left(s_j - \tfrac{1}{2}\right)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_1 + \dfrac{1}{T_\mathrm{B1}}(E_C - x_1) \\
  0 &= -\dot{x}_2 + \text{min}(\text{max}(K_\mathrm{IV} y_5, r^{\min}), r^{\max}) \\
  0 &= -\dot{B}_\mathrm{svc} + \dfrac{1}{T_2}(B_\mathrm{tab} - B_\mathrm{svc}) \\
  0 &= -\dot{x}_4 + s_B\,\text{antiwindup}(x_4, K_\mathrm{IS} e_B;\, V_R^{\min}, V_R^{\max}) \\
  0 &= -\dot{x}_5 + \dfrac{1}{T_\mathrm{B2}}(e_V - x_5) \\
  0 &= -\dot{s}_j + \dfrac{1}{T_s}\text{latch}\left(s_j, \sigma\left(\dfrac{1}{D_B}(B_\mathrm{ord} - \bar{B}_j) - 1\right), \sigma\left(\dfrac{1}{D_B}(\bar{B}_j - B_\mathrm{ord}) - 1\right)\right) \quad j = 1, \dots, 15 \\
  0 &= -\dot{x}_k + \text{antiwindup}(x_k, f_k;\, 0, 1) \quad k \in \{\mathrm{UV1}, \mathrm{UVT}, \mathrm{OV1}, \mathrm{OV2}\} \\
  0 &= -\dot{s}_P + \dfrac{1}{T_s}\text{latch}(s_P, \sigma(x_\mathrm{UV1} - 1), \sigma(x_P - 1)) \\
  0 &= -\dot{x}_P + \text{antiwindup}(x_P, f_P;\, 0, 1) \\
  0 &= -\dot{s}_D + \dfrac{1}{T_s}\text{latch}(s_D, a_D, \sigma(x_D - 1)) \\
  0 &= -\dot{x}_D + \text{antiwindup}(x_D, f_D;\, 0, 1) \\
  0 &= -\dot{s} + \dfrac{1}{T_s}\text{latch}\left(s, 1 - \left[1 - \sigma(x_\mathrm{UVT} - 1)\right]\left[1 - \sigma(x_\mathrm{OV1} - 1)\right]\left[1 - \sigma(x_\mathrm{OV2} - 1)\right], 0\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_M + \text{leadlag}(E_C, x_1; T_\mathrm{C1}, T_\mathrm{B1}) \\
  0 &= -V_\mathrm{comp} + V_M + V_M B_\mathrm{svc}\left\{X_\mathrm{C1} + s_\mathrm{NL}\left[(X_\mathrm{C3} - X_\mathrm{C2})\,\text{below}(V_M;\, V_\mathrm{low}) + (X_\mathrm{C2} - X_\mathrm{C1})\,\text{below}(V_M;\, V_\mathrm{up})\right]\right\} \\
  0 &= -V_\mathrm{ref}^\mathrm{c} + V_\mathrm{ref} + s_B\left[\text{clamp}\left(V_\mathrm{ref} + \text{clamp}(K_\mathrm{PS} e_B + x_4;\, V_R^{\min}, V_R^{\max});\, V_\mathrm{ref}^{\min}, V_\mathrm{ref}^{\max}\right) - V_\mathrm{ref}\right] \\
  0 &= -B^\mathrm{lim} + B^{\min} + (1 - p_\mathrm{OV1})(1 - p_\mathrm{UV2})\left[B^{\max} - B^{\min} - u_\mathrm{UV}(B^{\max} - B_\mathrm{UV}^{\max})\right] \\
  0 &= -B_\mathrm{ord} + \text{clamp}(K_\mathrm{PV} y_5 + x_2;\, B^{\min}, B^\mathrm{lim}) \\
  0 &= -k_\mathrm{base} I_r + V_i B_\mathrm{svc}\left[1 - \sigma\left(s - \tfrac{1}{2}\right)\right] \\
  0 &= -k_\mathrm{base} I_i - V_r B_\mathrm{svc}\left[1 - \sigma\left(s - \tfrac{1}{2}\right)\right] \\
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
$x_2$            | [p.u.] | `bcmd`       | Voltage regulator integrator                                   |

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
  x_k &\leftarrow 0 \quad k \in \{\mathrm{UV1}, \mathrm{UVT}, \mathrm{OV1}, \mathrm{OV2}\} \\
  s_P &\leftarrow 0 \\
  x_P &\leftarrow 0 \\
  s_D &\leftarrow 0 \\
  x_D &\leftarrow 0 \\
  s &\leftarrow 0 \\
  B^\mathrm{lim} &\leftarrow B^{\max} \\
  B_\mathrm{svc} &\leftarrow \dfrac{k_\mathrm{base} Q^\mathrm{br}}{E_C^2} \\
  s_j &\leftarrow \begin{cases} 1 & B_\mathrm{svc} > \bar{B}_j \\
  0 & \text{otherwise} \end{cases} \quad j = 1, \dots, 15 \\
  V_\mathrm{comp} &\leftarrow V_M + V_M B_\mathrm{svc}\left\{X_\mathrm{C1} + s_\mathrm{NL}\left[(X_\mathrm{C3} - X_\mathrm{C2})\,\text{below}(V_M;\, V_\mathrm{low}) + (X_\mathrm{C2} - X_\mathrm{C1})\,\text{below}(V_M;\, V_\mathrm{up})\right]\right\} \\
  e_B &\leftarrow -\text{deadband2}(B_\mathrm{svc};\, b^{\min}, b^{\max}) \\
  x_4 &\leftarrow 0 \\
  V_\mathrm{ref}^\mathrm{c} &\leftarrow V_\mathrm{ref} + s_B\left[\text{clamp}\left(V_\mathrm{ref} + \text{clamp}(K_\mathrm{PS} e_B + x_4;\, V_R^{\min}, V_R^{\max});\, V_\mathrm{ref}^{\min}, V_\mathrm{ref}^{\max}\right) - V_\mathrm{ref}\right] \\
  e &\leftarrow V_\mathrm{ref}^\mathrm{c} + V_S - V_\mathrm{comp} \\
  e_V &\leftarrow \left[1 - m_D + m_D\,\sigma\left(s_D - \tfrac{1}{2}\right)\right]\text{clamp}\left(D_e\,\text{deadband2}\left(\dfrac{1}{D_e}e;\, -1, 1\right);\, V_e^{\min}, V_e^{\max}\right) \\
  x_5 &\leftarrow e_V \\
  y_5 &\leftarrow x_5 \\
  B_\mathrm{ord} &\leftarrow \text{clamp}(K_\mathrm{PV} y_5 + x_2;\, B^{\min}, B^\mathrm{lim})
\end{aligned}
```

### Initialization Validation

```math
\begin{aligned}
  B_\mathrm{svc} &= B_0 + \sum_{j=1}^{15} (B_j - B_{j-1})s_j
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
`bord`  | [p.u.] | Susceptance order                     | $B_\mathrm{ord}$ (component base)
`trip`  | [-]    | Trip command                          | $s$
