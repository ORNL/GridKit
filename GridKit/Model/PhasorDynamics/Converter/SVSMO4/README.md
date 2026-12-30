# SVSMO4

SVSMO4 is the WECC generic model of a hybrid STATCOM: a voltage-source converter
with one thyristor switched capacitor and one thyristor switched reactor. It
regulates the sensed terminal voltage by the total reactive current.

## Notes

- The device injects reactive current only. A positive $I_t$ supplies reactive
  power to the bus.
- The voltage control, the slope and the slow reset are those of
  [SVSMO3](../SVSMO3/README.md), the voltage deadband is that of
  [SVSMO2](../SVSMO2/README.md). `vref` is $V_\mathrm{sched}$ and `vs` is
  $V_\mathrm{sig}$ in Fig. 1.
- `iaux` is the reactive current of a controlled plant into the terminal bus,
  and `iqcmd` is its command. These ports replace `REBUS`, `REID`, the monitored
  branch and `Mflag`.
- The specification does not define the limits $I_\mathrm{maxt}$ and
  $I_\mathrm{mint}$. The model uses the sum of the plant current, the converter
  rating and the branch currents.
- Below `UV` the capacitor and the converter are blocked. Above `OV` the
  converter is blocked and the reactor is switched in. The converter returns
  `Tplld` after the voltage does. A trip is permanent.
- `Qtsc` and `Qtsr` are power flow data. The mechanically switched shunts of
  Appendix A of the specification are not modeled.

## Block Diagram

![SVSMO4 converter block diagram](../../../../../docs/Figures/PhasorDynamics/SVSMO4/diagram.png)

Figure 1: SVSMO4 converter model. Figure courtesy of the
[WECC SVSMO4 model specification](https://www.wecc.org/sites/default/files/documents/meeting/2024/Memo_SVSMO4_121621_Rev4.pdf).

## Model Parameters

Symbol                  | Units     | JSON      | Description                                                             | Typical Value | Note
------------------------|-----------|-----------|-------------------------------------------------------------------------|---------------|-----------------------------------------------------------
$S^\mathrm{base}$       | [MVA]     | `MVASTAT` | Component power base                                                    | 100.0         | 0 selects the system base
$s_R$                   | [boolean] | `Flag1`   | Slow reset flag                                                         | `false`       |
$M_X$                   | [integer] | `Flag2`   | Slope option                                                            | 0             | 0 linear; 1 by the sign of the current; 2 piecewise linear
$T_\mathrm{C1}$         | [s]       | `Tc1`     | Voltage measurement lead time constant                                  | 0.0           |
$T_\mathrm{B1}$         | [s]       | `Tb1`     | Voltage measurement lag time constant                                   | 0.02          |
$K_P$                   | [p.u.]    | `Kp`      | Voltage regulator proportional gain                                     | 0.0           |
$K_I$                   | [p.u./s]  | `Ki`      | Voltage regulator integral gain                                         | 100.0         |
$V_e^{\max}$            | [p.u.]    | `vemax`   | Maximum voltage error                                                   | 0.2           |
$V_e^{\min}$            | [p.u.]    | `vemin`   | Minimum voltage error                                                   | -0.2          |
$I_c^{\max}$            | [p.u.]    | `Imaxc`   | Continuous current rating of the converter                              | 1.0           |
$D_1$                   | [p.u.]    | `dbd`     | Voltage deadband                                                        | 0.0           | 0 turns the voltage deadband off
$K_D$                   | [-]       | `Kdbd`    | Ratio of the voltage deadband to the inner deadband                     | 5.0           |
$T_D$                   | [s]       | `Tdbd`    | Time inside the inner deadband to return                                | 0.1           |
$K_\mathrm{PR}$         | [p.u.]    | `Kpr`     | Slow reset proportional gain                                            | 0.0           |
$K_\mathrm{IR}$         | [p.u./s]  | `Kir`     | Slow reset integral gain                                                | 0.01          |
$I_\mathrm{dbd}$        | [p.u.]    | `Idbd`    | Current band of the slow reset                                          | 0.5           |
$V_R^{\max}$            | [p.u.]    | `Vrmax`   | Maximum slow reset output                                               | 0.05          |
$V_R^{\min}$            | [p.u.]    | `Vrmin`   | Minimum slow reset output                                               | -0.05         |
$V_\mathrm{UV}$         | [p.u.]    | `UV`      | Voltage below which the undervoltage strategy acts                      | 0.3           | 0 turns the undervoltage strategy off
$V_\mathrm{OV}$         | [p.u.]    | `OV`      | Voltage above which the overvoltage strategy acts                       | 1.2           | 0 turns the overvoltage strategy off
$T_\mathrm{trip}$       | [s]       | `Ttrip`   | Overvoltage trip time                                                   | 1.0           |
$T_\mathrm{PLL}$        | [s]       | `Tplld`   | PLL recovery delay                                                      | 0.1           |
$I_\mathrm{cin}$        | [p.u.]    | `Icin`    | Converter current above which the capacitor is switched in              | 0.5           |
$I_\mathrm{cout}$       | [p.u.]    | `Icout`   | Converter current below which the capacitor is switched out             | -0.2          |
$I_\mathrm{lin}$        | [p.u.]    | `Ilin`    | Converter current below which the reactor is switched in                | -0.5          |
$I_\mathrm{lout}$       | [p.u.]    | `Ilout`   | Converter current above which the reactor is switched out               | 0.2           |
$X_\mathrm{C1}$         | [p.u.]    | `Xc1`     | Linear or capacitive slope, or slope above the upper voltage breakpoint | 0.02          |
$X_\mathrm{C2}$         | [p.u.]    | `Xc2`     | Inductive slope, or slope between the breakpoints                       | 0.02          |
$X_\mathrm{C3}$         | [p.u.]    | `Xc3`     | Slope below the lower voltage breakpoint                                | 0.02          |
$V_1$                   | [p.u.]    | `Vc1`     | Upper voltage breakpoint of the slope                                   | 1.05          |
$V_2$                   | [p.u.]    | `Vc2`     | Lower voltage breakpoint of the slope                                   | 0.95          |
$T_\mathrm{C2}$         | [s]       | `Tc2`     | Transient gain reduction lead time constant                             | 0.0           |
$T_\mathrm{B2}$         | [s]       | `Tb2`     | Transient gain reduction lag time constant                              | 0.02          |
$T_o$                   | [s]       | `To`      | Firing sequence control time constant                                   | 0.01          |
$T_\mathrm{fltr}$       | [s]       | `Tfltr`   | Voltage filter time constant of the voltage strategies                  | 0.02          |
$T_\mathrm{com}$        | [s]       | `Tcom`    | Communication time constant of the plant command                        | 0.1           |
$Q_\mathrm{tsc}$        | [Mvar]    | `Qtsc`    | Reactive power of the capacitor at nominal voltage                      | 50.0          | 0 without a capacitor
$Q_\mathrm{tsr}$        | [Mvar]    | `Qtsr`    | Reactive power of the reactor at nominal voltage                        | -50.0         | 0 without a reactor
$V_\mathrm{ref}^{\min}$ | [p.u.]    | `Vrefmin` | Minimum reference                                                       | 0.8           | Used with the slow reset
$V_\mathrm{ref}^{\max}$ | [p.u.]    | `Vrefmax` | Maximum reference                                                       | 1.2           | Used with the slow reset

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{B1}, T_D, T_\mathrm{trip}, T_\mathrm{PLL}, T_\mathrm{B2}, T_o, T_\mathrm{fltr}, T_\mathrm{com}\} \\
  S^\mathrm{base}, T_\mathrm{C1}, K_P, D_1, K_\mathrm{PR}, K_\mathrm{IR}, X_\mathrm{C1}, X_\mathrm{C2}, X_\mathrm{C3}, T_\mathrm{C2}, Q_\mathrm{tsc} &\ge 0 \\
  Q_\mathrm{tsr} &\le 0 \\
  s_R &\in \{0, 1\} \\
  M_X &\in \{0, 1, 2\} \\
  K_I, I_c^{\max}, I_\mathrm{dbd} &> 0 \\
  V_e^{\min} &< 0 < V_e^{\max} \\
  V_R^{\min} &< 0 < V_R^{\max} \\
  K_D &\ge 1 \\
  D_1 &= 0 \text{ or } s_R + M_X = 0 \\
  0 &\le V_\mathrm{UV} < 1 \\
  V_\mathrm{OV} &= 0 \text{ or } V_\mathrm{OV} > 1 \\
  I_\mathrm{cout} &< 0 < I_\mathrm{cin} \\
  I_\mathrm{lin} &< 0 < I_\mathrm{lout} \\
  I_\mathrm{cin} - I_\mathrm{cout} &> B_C \\
  I_\mathrm{lout} - I_\mathrm{lin} &> -B_L \\
  V_2 &< V_1 \\
  V_\mathrm{ref}^{\min} &< V_\mathrm{ref}^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \begin{cases} S^\mathrm{sys}/S^\mathrm{base} & S^\mathrm{base} > 0 \\
  1 & \text{otherwise} \end{cases} \\
  B_C &= \dfrac{k_\mathrm{base}}{S^\mathrm{sys}}Q_\mathrm{tsc} \\
  B_L &= \dfrac{k_\mathrm{base}}{S^\mathrm{sys}}Q_\mathrm{tsr} \\
  s_X &= \begin{cases} 1 & M_X = 1 \\
  0 & \text{otherwise} \end{cases} \\
  s_\mathrm{NL} &= \begin{cases} 1 & M_X = 2 \\
  0 & \text{otherwise} \end{cases} \\
  m_k &= \begin{cases} 1 & V_k > 0 \\
  0 & \text{otherwise} \end{cases} \quad k \in \{\mathrm{UV}, \mathrm{OV}\} \\
  m_D &= \begin{cases} 1 & D_1 > 0 \\
  0 & \text{otherwise} \end{cases} \\
  h_1 &= \begin{cases} 1/D_1^2 & D_1 > 0 \\
  0 & \text{otherwise} \end{cases} \\
  h_2 &= K_D^2 h_1 \\
  T_r &= 5 \times 10^{-3} \\
  T_s &= 5 \times 10^{-3}
\end{aligned}
```

## Model Ports

Name      | Port   | Init  | Description
----------|--------|-------|-------------------------------------------------
`bus`     | Bus    | Known | Terminal bus voltage
`vref`    | Input  | Known | Voltage-control reference
`vs`      | Input  | Known | Auxiliary voltage signal
`iaux`    | Input  | Known | Reactive current of the controlled plant
`ir`      | Output | Known | Terminal current, real component
`ii`      | Output | Known | Terminal current, imaginary component
`qbranch` | Output | Known | Reactive power into the bus
`iqcmd`   | Output | Known | Reactive current command of the controlled plant

## Model Variables

### Internal Variables

#### Differential

Symbol             | Units  | Description                              | Note
-------------------|--------|------------------------------------------|---------------------------------------
$x_1$              | [p.u.] | Voltage measurement state                | State s0 in Fig. 1
$x_2$              | [p.u.] | Voltage regulator integrator             | State s2 in Fig. 1; component base
$x_3$              | [p.u.] | Converter current demand                 | State s3 in Fig. 1; component base
$x_4$              | [p.u.] | Slow reset integrator                    | State s4 in Fig. 1
$x_5$              | [p.u.] | Transient gain reduction state           | State s1 in Fig. 1
$V_F$              | [p.u.] | Filtered voltage                         | State s5 in Fig. 1
$I_Q^\mathrm{cmd}$ | [p.u.] | Reactive current command of the plant    | System base; published through `iqcmd`
$s_C$              | [-]    | Capacitor switched in                    |
$s_L$              | [-]    | Reactor switched in                      |
$s_P$              | [-]    | Converter blocked                        |
$x_P$              | [-]    | Normalized timer of the PLL recovery     |
$s_D$              | [-]    | Voltage outside the deadband             |
$x_D$              | [-]    | Normalized timer of the voltage deadband |
$x_\mathrm{OV}$    | [-]    | Normalized timer of the overvoltage trip |
$s$                | [-]    | Trip command                             |

#### Algebraic

Symbol                      | Units  | Description                           | Note
----------------------------|--------|---------------------------------------|-----------------------------------------
$V_M$                       | [p.u.] | Sensed voltage                        | $V_r$ in Fig. 1
$V_\mathrm{comp}$           | [p.u.] | Sensed voltage with slope             |
$V_\mathrm{ref}^\mathrm{c}$ | [p.u.] | Reference with slow reset             |
$I_t$                       | [p.u.] | Total reactive current demand         | Component base
$I_Q$                       | [p.u.] | Reactive current of the device        | Component base
$I_r$                       | [p.u.] | Terminal current, real component      | System base; published through `ir`
$I_i$                       | [p.u.] | Terminal current, imaginary component | System base; published through `ii`
$Q^\mathrm{br}$             | [p.u.] | Reactive power into the bus           | System base; published through `qbranch`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                              | Note
-----------------|--------|------------------------------------------|--------------------------------
$V_r$            | [p.u.] | Terminal voltage, real component         | Bus input
$V_i$            | [p.u.] | Terminal voltage, imaginary component    | Bus input
$V_\mathrm{ref}$ | [p.u.] | Voltage-control reference                | Signal port `vref`
$V_S$            | [p.u.] | Auxiliary voltage signal                 | Signal port `vs`
$I_\mathrm{aux}$ | [p.u.] | Reactive current of the controlled plant | Signal port `iaux`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`below`](../../../../CommonMath.md#below), [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`latch`](../../../../CommonMath.md#latch), [`leadlag`](../../../../CommonMath.md#lead-lag), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum), [`sigmoid`](../../../../CommonMath.md#logistic-function).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  d_k &= \dfrac{1}{V_k^2 - 1}(V_F^2 - V_k^2) \quad k \in \{\mathrm{UV}, \mathrm{OV}\} \\
  p_k &= m_k\,\sigma(d_k) \quad k \in \{\mathrm{UV}, \mathrm{OV}\} \\
  f_\mathrm{OV} &= \dfrac{p_\mathrm{OV}}{T_\mathrm{trip}} - \dfrac{1}{T_r}(1 - p_\mathrm{OV})x_\mathrm{OV} \\
  p_N &= (1 - p_\mathrm{UV})(1 - p_\mathrm{OV}) \\
  p_P &= p_N\,\sigma\left(s_P - \tfrac{1}{4}\right) \\
  f_P &= \dfrac{p_P}{T_\mathrm{PLL}} - \dfrac{1}{T_r}(1 - p_P)x_P \\
  u_c &= p_N\left[1 - \sigma\left(s_P - \tfrac{1}{2}\right)\right] \\
  e_D &= V_\mathrm{ref}^\mathrm{c} - V_M \\
  a_D &= \sigma(h_1 e_D^2 - 1) \\
  p_D &= \sigma(1 - h_2 e_D^2)\,\sigma\left(s_D - \tfrac{1}{4}\right) \\
  f_D &= \dfrac{p_D}{T_D} - \dfrac{1}{T_r}(1 - p_D)x_D \\
  e_I &= -\text{deadband2}(I_t;\, -I_\mathrm{dbd}, I_\mathrm{dbd}) \\
  e_V &= \left[1 - m_D + m_D\,\sigma\left(s_D - \tfrac{1}{2}\right)\right]\text{clamp}(V_\mathrm{ref}^\mathrm{c} + V_S - V_\mathrm{comp};\, V_e^{\min}, V_e^{\max}) \\
  y_5 &= \text{leadlag}(e_V, x_5; T_\mathrm{C2}, T_\mathrm{B2}) \\
  I_\mathrm{cap} &= (1 - p_\mathrm{UV})B_C E_C\,\sigma\left(s_C - \tfrac{1}{2}\right) \\
  I_\mathrm{ind} &= B_L E_C\,\sigma\left(s_L - \tfrac{1}{2}\right) \\
  I_t^{\max} &= k_\mathrm{base} I_\mathrm{aux} + u_c I_c^{\max} + (1 - p_\mathrm{UV})B_C E_C \\
  I_t^{\min} &= k_\mathrm{base} I_\mathrm{aux} - u_c I_c^{\max} + B_L E_C \\
  r^{\max} &= \dfrac{1}{\epsilon_T}(I_t^{\max} - x_2) \\
  r^{\min} &= \dfrac{1}{\epsilon_T}(I_t^{\min} - x_2)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_1 + \dfrac{1}{T_\mathrm{B1}}(E_C - x_1) \\
  0 &= -\dot{x}_2 + \text{min}(\text{max}(K_I y_5, r^{\min}), r^{\max}) \\
  0 &= -\dot{x}_3 + \dfrac{1}{T_o}(I_t - k_\mathrm{base} I_\mathrm{aux} - I_\mathrm{cap} - I_\mathrm{ind} - x_3) \\
  0 &= -\dot{x}_4 + s_R\,\text{antiwindup}(x_4, K_\mathrm{IR} e_I;\, V_R^{\min}, V_R^{\max}) \\
  0 &= -\dot{x}_5 + \dfrac{1}{T_\mathrm{B2}}(e_V - x_5) \\
  0 &= -\dot{V}_F + \dfrac{1}{T_\mathrm{fltr}}(E_C - V_F) \\
  0 &= -\dot{I}_Q^\mathrm{cmd} + \dfrac{1}{T_\mathrm{com}}\left(\dfrac{1}{k_\mathrm{base}}I_t - I_Q^\mathrm{cmd}\right) \\
  0 &= -\dot{s}_C + \dfrac{1}{T_s}\text{latch}\left(s_C, \sigma\left(\dfrac{x_3}{I_\mathrm{cin}} - 1\right), \sigma\left(\dfrac{x_3}{I_\mathrm{cout}} - 1\right)\right) \\
  0 &= -\dot{s}_L + \dfrac{1}{T_s}\text{latch}\left(s_L, 1 - (1 - p_\mathrm{OV})\left[1 - \sigma\left(\dfrac{x_3}{I_\mathrm{lin}} - 1\right)\right], (1 - p_\mathrm{OV})\,\sigma\left(\dfrac{x_3}{I_\mathrm{lout}} - 1\right)\right) \\
  0 &= -\dot{s}_P + \dfrac{1}{T_s}\text{latch}(s_P, 1 - p_N, \sigma(x_P - 1)) \\
  0 &= -\dot{x}_P + \text{antiwindup}(x_P, f_P;\, 0, 1) \\
  0 &= -\dot{s}_D + \dfrac{1}{T_s}\text{latch}(s_D, a_D, \sigma(x_D - 1)) \\
  0 &= -\dot{x}_D + \text{antiwindup}(x_D, f_D;\, 0, 1) \\
  0 &= -\dot{x}_\mathrm{OV} + \text{antiwindup}(x_\mathrm{OV}, f_\mathrm{OV};\, 0, 1) \\
  0 &= -\dot{s} + \dfrac{1}{T_s}\text{latch}(s, \sigma(x_\mathrm{OV} - 1), 0)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_M + \text{leadlag}(E_C, x_1; T_\mathrm{C1}, T_\mathrm{B1}) \\
  0 &= -V_\mathrm{comp} + V_M + I_t\left\{X_\mathrm{C1} + s_X(X_\mathrm{C2} - X_\mathrm{C1})\,\text{below}(I_t;\, 0) + s_\mathrm{NL}\left[(X_\mathrm{C2} - X_\mathrm{C1})\,\text{below}(V_M;\, V_1) + (X_\mathrm{C3} - X_\mathrm{C2})\,\text{below}(V_M;\, V_2)\right]\right\} \\
  0 &= -V_\mathrm{ref}^\mathrm{c} + V_\mathrm{ref} + s_R\left[\text{clamp}\left(V_\mathrm{ref} + \text{clamp}(K_\mathrm{PR} e_I + x_4;\, V_R^{\min}, V_R^{\max});\, V_\mathrm{ref}^{\min}, V_\mathrm{ref}^{\max}\right) - V_\mathrm{ref}\right] \\
  0 &= -I_t + \text{clamp}(K_P y_5 + x_2;\, I_t^{\min}, I_t^{\max}) \\
  0 &= -I_Q + \left[1 - \sigma\left(s - \tfrac{1}{2}\right)\right]\left[u_c\,\text{clamp}(x_3;\, -I_c^{\max}, I_c^{\max}) + I_\mathrm{cap} + I_\mathrm{ind}\right] \\
  0 &= -k_\mathrm{base} E_C I_r + V_i I_Q \\
  0 &= -k_\mathrm{base} E_C I_i - V_r I_Q \\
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

Symbol             | Units  | JSON         | Description                                                    | Default
-------------------|--------|--------------|----------------------------------------------------------------|--------
$I_r$              | [p.u.] | `ir`         | Initial real terminal current into the bus on system base      |
$I_i$              | [p.u.] | `ii`         | Initial imaginary terminal current into the bus on system base |
                   | -      | `in_service` | Initial service status                                         | `true`
$Q^\mathrm{br}$    | [p.u.] | `qbranch`    | Reactive power into the bus                                    |
$I_Q^\mathrm{cmd}$ | [p.u.] | `iqcmd`      | Reactive current command of the controlled plant               |
$I_\mathrm{aux}$   | [p.u.] | `iaux`       | Reactive current of the controlled plant                       | 0.0
$V_S$              | [p.u.] | `vs`         | Auxiliary voltage signal                                       | 0.0
$V_\mathrm{ref}$   | [p.u.] | `vref`       | Voltage-control reference                                      | 0.0
$s_C$              | [-]    | `tsc`        | Capacitor switched in, 0 or 1                                  |
$s_L$              | [-]    | `tsr`        | Reactor switched in, 0 or 1                                    |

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
  V_F &\leftarrow E_C \\
  s_P &\leftarrow 0 \\
  x_P &\leftarrow 0 \\
  s_D &\leftarrow 0 \\
  x_D &\leftarrow 0 \\
  x_\mathrm{OV} &\leftarrow 0 \\
  s &\leftarrow 0 \\
  I_Q &\leftarrow \dfrac{k_\mathrm{base} Q^\mathrm{br}}{E_C} \\
  I_t &\leftarrow I_Q + k_\mathrm{base} I_\mathrm{aux} \\
  x_3 &\leftarrow I_Q - (B_C s_C + B_L s_L)E_C \\
  V_\mathrm{comp} &\leftarrow V_M + I_t\left\{X_\mathrm{C1} + s_X(X_\mathrm{C2} - X_\mathrm{C1})\,\text{below}(I_t;\, 0) + s_\mathrm{NL}\left[(X_\mathrm{C2} - X_\mathrm{C1})\,\text{below}(V_M;\, V_1) + (X_\mathrm{C3} - X_\mathrm{C2})\,\text{below}(V_M;\, V_2)\right]\right\} \\
  x_2 &\leftarrow I_t \\
  e_I &\leftarrow -\text{deadband2}(I_t;\, -I_\mathrm{dbd}, I_\mathrm{dbd}) \\
  x_4 &\leftarrow 0 \\
  V_\mathrm{ref}^\mathrm{c} &\leftarrow V_\mathrm{ref} + s_R\left[\text{clamp}\left(V_\mathrm{ref} + \text{clamp}(K_\mathrm{PR} e_I + x_4;\, V_R^{\min}, V_R^{\max});\, V_\mathrm{ref}^{\min}, V_\mathrm{ref}^{\max}\right) - V_\mathrm{ref}\right] \\
  e_V &\leftarrow \left[1 - m_D + m_D\,\sigma\left(s_D - \tfrac{1}{2}\right)\right]\text{clamp}(V_\mathrm{ref}^\mathrm{c} + V_S - V_\mathrm{comp};\, V_e^{\min}, V_e^{\max}) \\
  x_5 &\leftarrow e_V
\end{aligned}
```

### Initialization Validation

```math
\begin{aligned}
  s_C, s_L &\in \{0, 1\} \\
  I_\mathrm{cout} &< x_3 < I_\mathrm{cin} \\
  I_\mathrm{lin} &< x_3 < I_\mathrm{lout}
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|----------------------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | System base
`q`     | [p.u.] | Reactive power into the bus           | $Q^\mathrm{br}$ (system base)
`it`    | [p.u.] | Total reactive current demand         | $I_t$ (component base)
`iconv` | [p.u.] | Converter current demand              | $x_3$ (component base)
`icap`  | [p.u.] | Capacitor current                     | $I_\mathrm{cap}$ (component base)
`iind`  | [p.u.] | Reactor current                       | $I_\mathrm{ind}$ (component base)
`trip`  | [-]    | Trip command                          | $s$
