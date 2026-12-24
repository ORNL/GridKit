# REGFMB1

REGFMB1 is the WECC virtual-synchronous-machine grid-forming inverter model
REGFM_B1: an internal voltage behind a coupling impedance, with a swing
equation, a phase-locked loop, reactive-power or current droop, steady-state
current limits, and a fault-current limit.

## Notes

- `QVflag` is not used. In PowerWorld it only selects the initial `qref`: zero
  when set, the initial reactive power otherwise. Both `vref` and `qref` act in
  either mode.
- `VdrpFlag` acts only with `QVflag` set.
- The limits of the angle, the voltage integrator, and the angle limits are
  approached through a 1 ms lag.
- The frequency limits are evaluated in rad/s.

## Block Diagram

![REGFMB1 converter block diagram](../../../../../docs/Figures/PhasorDynamics/REGFMB1/diagram.png)

Figure 1: REGFMB1 converter model. Figure courtesy of the
[PowerWorld REGFMB1 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Machine%20Model%20REGFM_B1.htm).

## Model Parameters

Symbol                       | Units        | JSON        | Description                                     | Typical Value | Note
-----------------------------|--------------|-------------|-------------------------------------------------|---------------|-------------------------------------------------------
$S^\mathrm{base}$            | [MVA]        | `mva`       | Component power base                            | 100.0         |
$s_\omega$                   | [boolean]    | `wFlag`     | Droop frequency flag                            | `false`       | 0 internal frequency; 1 PLL frequency
$s_\mathrm{Vdrp}$            | [boolean]    | `VdrpFlag`  | Voltage droop flag                              | `false`       | 0 reactive power; 1 reactive current
$s_\mathrm{QV}$              | [boolean]    | `QVflag`    | Reference mode flag                             | `true`        | 0 reactive-power reference; 1 voltage reference
$s_\mathrm{PQ}$              | [boolean]    | `PQflag`    | Current priority flag                           | `true`        | 0 reactive-current priority; 1 active-current priority
$s_F$                        | [boolean]    | `FFlag`     | Power-frequency droop flag                      | `true`        |
$s_\mathrm{ES}$              | [boolean]    | `ESFlag`    | Energy storage flag                             | `true`        | 0 prevents a negative angle
$R_e$                        | [p.u.]       | `Re`        | Coupling resistance                             | 0.0           |
$X_e$                        | [p.u.]       | `Xe`        | Coupling reactance                              | 0.15          |
$m_q$                        | [p.u.]       | `mq`        | Voltage droop gain                              | 0.05          |
$K_\mathrm{pv}$              | [p.u.]       | `kpv`       | Voltage-controller proportional gain            | 0.0           |
$K_\mathrm{iv}$              | [p.u./s]     | `kiv`       | Voltage-controller integral gain                | 5.86          |
$m_p$                        | [p.u.]       | `mp`        | Power-frequency droop gain                      | 0.02          |
$\omega^{\max}$              | [p.u.]       | `Dwmax`     | Maximum internal frequency deviation            | 0.05          |
$\omega^{\min}$              | [p.u.]       | `Dwmin`     | Minimum internal frequency deviation            | -0.05         |
$K_\mathrm{ppll}$            | [p.u.]       | `kpPLL`     | PLL proportional gain                           | 0.1           |
$K_\mathrm{ipll}$            | [p.u./s]     | `kiPLL`     | PLL integral gain                               | 2.0           |
$\omega_\mathrm{PLL}^{\max}$ | [p.u.]       | `DwPLLmax`  | Maximum PLL frequency deviation                 | 0.1           |
$\omega_\mathrm{PLL}^{\min}$ | [p.u.]       | `DwPLLmin`  | Minimum PLL frequency deviation                 | -0.1          |
$T_p$                        | [s]          | `Tp`        | Power-frequency droop time constant             | 0.02          |
$H$                          | [s]          | `H`         | Inertia constant                                | 2.0           |
$D_1$                        | [p.u.]       | `D1`        | Damping                                         | 0.0           |
$D_2$                        | [p.u.]       | `D2`        | Transient damping                               | 100.0         |
$\omega_D$                   | [rad/s]      | `wD`        | Transient damping washout frequency             | 2.0           |
$I_\mathrm{ss}^{\max}$       | [p.u.]       | `Issmax`    | Steady-state current limit                      | 1.2           | $1/X_e$ when not positive
$K_F$                        | [p.u.]       | `Kf`        | Scale of the current limit on the priority axis | 1.0           | 1 when not positive
$K_I$                        | [rad/s/p.u.] | `kI`        | Active-current limiter integral gain            | 5.0           |
$I_\mathrm{fault}^{\max}$    | [p.u.]       | `Ifaultmax` | Fault-current limit                             | 2.0           | Disabled when not positive
$T_\mathrm{Pf}$              | [s]          | `Tpf`       | Active-power filter time constant               | 0.02          |
$T_\mathrm{Qf}$              | [s]          | `TQf`       | Reactive-power filter time constant             | 0.02          |
$T_\mathrm{Vf}$              | [s]          | `TVf`       | Voltage filter time constant                    | 0.02          |
$T_\mathrm{If}$              | [s]          | `TIf`       | Current filter time constant                    | 0.02          |
$K_e$                        | [p.u.]       | `Ke`        | Scale of the negative active-current limit      | 1.0           |
$V_\mathrm{frz}$             | [p.u.]       | `Vpllfrz`   | Voltage below which the PLL is frozen           | 0.1           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_p, T_\mathrm{Pf}, T_\mathrm{Qf}, T_\mathrm{Vf}, T_\mathrm{If}\} \\
  S^\mathrm{base} &> 0 \\
  R_e, K_\mathrm{ppll}, \omega_D, K_I, K_e, V_\mathrm{frz} &\ge 0 \\
  s_\omega, s_\mathrm{Vdrp}, s_\mathrm{QV}, s_\mathrm{PQ}, s_F, s_\mathrm{ES} &\in \{0, 1\} \\
  X_e &\ge 10^{-4} \\
  K_\mathrm{iv} &> 0 \\
  m_p &> 0 \\
  \omega^{\min} &< 0 < \omega^{\max} \\
  K_\mathrm{ipll} &> 0 \\
  \omega_\mathrm{PLL}^{\min} &< 0 < \omega_\mathrm{PLL}^{\max} \\
  H &> 0 \\
  X_e I_\mathrm{ss}^{\max} &\le 1 \\
  I_\mathrm{ss}^{\max} &\le I_\mathrm{fault}^{\max} \quad s_I = 1 \\
  K_e &\le 1
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  G &= \dfrac{R_e}{R_e^2 + X_e^2} \\
  B &= -\dfrac{X_e}{R_e^2 + X_e^2} \\
  I_\mathrm{ss} &= \begin{cases} I_\mathrm{ss}^{\max} & I_\mathrm{ss}^{\max} > 0 \\
  \dfrac{1}{X_e} & \text{otherwise} \end{cases} \\
  I_F &= \begin{cases} K_F I_\mathrm{ss} & K_F > 0 \\
  I_\mathrm{ss} & \text{otherwise} \end{cases} \\
  \delta^{\max} &= \sin^{-1}(X_e I_\mathrm{ss}) \\
  R_I &= \max(K_I, 10^{-6}) \\
  s_I &= \begin{cases} 1 & I_\mathrm{fault}^{\max} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  s_D &= s_\mathrm{QV} s_\mathrm{Vdrp} \\
  \omega_0 &= 2\pi f^\mathrm{base}
\end{aligned}
```

## Model Ports

Name      | Port   | Init  | Description
----------|--------|-------|---------------------------------------
`bus`     | Bus    | Known | Terminal bus voltage
`wref`    | Input  | Known | Frequency reference, absolute per unit
`pref`    | Input  | Known | Active-power reference
`vref`    | Input  | Known | Voltage-control reference
`qref`    | Input  | Known | Reactive-power reference
`speed`   | Output | Known | Internal frequency deviation
`ir`      | Output | Known | Terminal current, real component
`ii`      | Output | Known | Terminal current, imaginary component
`pbranch` | Output | Known | Active power into the bus
`qbranch` | Output | Known | Reactive power into the bus

## Model Variables

### Internal Variables

#### Differential

Symbol                      | Units  | Description                                | Note
----------------------------|--------|--------------------------------------------|----------------------------------------------------------
$\delta_\mathrm{IT}$        | [rad]  | Internal voltage angle relative to the PLL | State 1 in Fig. 1
$x_E$                       | [p.u.] | Voltage-controller integrator              | State 2 in Fig. 1
$x_D$                       | [p.u.] | Transient damping washout state            | State 3 in Fig. 1; lagged frequency deviation
$\omega$                    | [p.u.] | Internal frequency deviation               | State 4 in Fig. 1; published through `speed`
$P_D$                       | [p.u.] | Power-frequency droop                      | State 5 in Fig. 1; component base
$V_M$                       | [p.u.] | Filtered terminal voltage                  | State 6 in Fig. 1
$P_M$                       | [p.u.] | Filtered active power                      | State 7 in Fig. 1; component base
$Q_M$                       | [p.u.] | Filtered reactive power                    | State 8 in Fig. 1; component base
$I_{dM}$                    | [p.u.] | Filtered active current                    | State 9 in Fig. 1; component base
$I_{qM}$                    | [p.u.] | Filtered reactive current                  | State 10 in Fig. 1; component base; positive into the bus
$\delta_\mathrm{IT}^{\max}$ | [rad]  | Maximum angle                              | State 11 in Fig. 1
$\delta_\mathrm{IT}^{\min}$ | [rad]  | Minimum angle                              | State 12 in Fig. 1
$x_\mathrm{PLL}$            | [p.u.] | PLL integrator                             | State 13 in Fig. 1
$\delta_\mathrm{PLL}$       | [rad]  | PLL angle                                  | State 14 in Fig. 1; relative to the synchronous frame

#### Algebraic

Symbol                | Units  | Description                           | Note
----------------------|--------|---------------------------------------|-----------------------------------------
$\omega_\mathrm{PLL}$ | [p.u.] | PLL frequency deviation               |
$I_\mathrm{rem}$      | [p.u.] | Remaining current on the other axis   | Component base
$E^{\min}$            | [p.u.] | Minimum internal voltage              |
$E^{\max}$            | [p.u.] | Maximum internal voltage              |
$E$                   | [p.u.] | Internal voltage magnitude            |
$I_r$                 | [p.u.] | Terminal current, real component      | System base; published through `ir`
$I_i$                 | [p.u.] | Terminal current, imaginary component | System base; published through `ii`
$P^\mathrm{br}$       | [p.u.] | Active power into the bus             | System base; published through `pbranch`
$Q^\mathrm{br}$       | [p.u.] | Reactive power into the bus           | System base; published through `qbranch`

### External Variables

#### Differential

None.

#### Algebraic

Symbol                | Units  | Description                            | Note
----------------------|--------|----------------------------------------|--------------------------------
$V_r$                 | [p.u.] | Terminal voltage, real component       | Bus input
$V_i$                 | [p.u.] | Terminal voltage, imaginary component  | Bus input
$\omega_\mathrm{ref}$ | [p.u.] | Frequency reference, absolute per unit | Signal port `wref`
$P^\mathrm{ref}$      | [p.u.] | Active-power reference                 | Signal port `pref`; system base
$V_\mathrm{ref}$      | [p.u.] | Voltage-control reference              | Signal port `vref`
$Q^\mathrm{ref}$      | [p.u.] | Reactive-power reference               | Signal port `qref`; system base

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum), [`ramp`](../../../../CommonMath.md#ramp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  s_\mathrm{PLL} &= \text{above}(E_C;\, V_\mathrm{frz}) \\
  V_q &= s_\mathrm{PLL}(V_i\cos\delta_\mathrm{PLL} - V_r\sin\delta_\mathrm{PLL}) \\
  \omega_D^\mathrm{in} &= \omega + s_\omega(\omega_\mathrm{PLL} - \omega) \\
  P_\mathrm{damp} &= D_1\omega + D_2(\omega - x_D) \\
  \alpha &= \dfrac{1}{2H}(k_\mathrm{base} P^\mathrm{ref} - s_F P_D - P_M - P_\mathrm{damp}) \\
  I_\mathrm{pr} &= \text{clamp}\left(I_{qM} + s_\mathrm{PQ}(I_{dM} - I_{qM});\, -I_\mathrm{ss}, I_\mathrm{ss}\right) \\
  I_d^{\max} &= I_\mathrm{rem} + s_\mathrm{PQ}(I_F - I_\mathrm{rem}) \\
  I_q^{\max} &= I_F + s_\mathrm{PQ}(I_\mathrm{rem} - I_F) \\
  V_\mathrm{cmd} &= V_\mathrm{ref} + m_q\left[k_\mathrm{base} Q^\mathrm{ref} - Q_M - s_D(I_{qM} - Q_M)\right] \\
  \delta &= \delta_\mathrm{IT} + \delta_\mathrm{PLL} \\
  \Delta E_r &= E\cos\delta - V_r \\
  \Delta E_i &= E\sin\delta - V_i \\
  I_r^\mathrm{u} &= G\,\Delta E_r - B\,\Delta E_i \\
  I_i^\mathrm{u} &= B\,\Delta E_r + G\,\Delta E_i \\
  k_I &= 1 + s_I\left[\dfrac{I_\mathrm{fault}^{\max}}{\sqrt{(I_\mathrm{fault}^{\max})^2 + \text{ramp}\left((I_r^\mathrm{u})^2 + (I_i^\mathrm{u})^2 - (I_\mathrm{fault}^{\max})^2\right)}} - 1\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{\delta}_\mathrm{IT} + \text{min}\left(\text{max}\left(\omega_0(\omega - \omega_\mathrm{PLL}), \dfrac{1}{\epsilon_T}(s_\mathrm{ES}\delta_\mathrm{IT}^{\min} - \delta_\mathrm{IT})\right), \dfrac{1}{\epsilon_T}(\delta_\mathrm{IT}^{\max} - \delta_\mathrm{IT})\right) \\
  0 &= -\dot{x}_E + \text{min}\left(\text{max}\left(K_\mathrm{iv}(V_\mathrm{cmd} - V_M), \dfrac{1}{\epsilon_T}(E^{\min} - x_E)\right), \dfrac{1}{\epsilon_T}(E^{\max} - x_E)\right) \\
  0 &= -\dot{x}_D + \omega_D(\omega - x_D) \\
  0 &= -\dot{\omega} + \dfrac{1}{\omega_0}\text{antiwindup}(\omega_0\omega, \omega_0\alpha;\, \omega_0\omega^{\min}, \omega_0\omega^{\max}) \\
  0 &= -\dot{P}_D + \dfrac{1}{T_p}\left[\dfrac{1}{m_p}(1 + \omega_D^\mathrm{in} - \omega_\mathrm{ref}) - P_D\right] \\
  0 &= -\dot{V}_M + \dfrac{1}{T_\mathrm{Vf}}(E_C - V_M) \\
  0 &= -\dot{P}_M + \dfrac{1}{T_\mathrm{Pf}}(k_\mathrm{base} P^\mathrm{br} - P_M) \\
  0 &= -\dot{Q}_M + \dfrac{1}{T_\mathrm{Qf}}(k_\mathrm{base} Q^\mathrm{br} - Q_M) \\
  0 &= -\dot{I}_{dM} + \dfrac{1}{T_\mathrm{If}}\left[k_\mathrm{base}(I_r\cos\delta_\mathrm{PLL} + I_i\sin\delta_\mathrm{PLL}) - I_{dM}\right] \\
  0 &= -\dot{I}_{qM} + \dfrac{1}{T_\mathrm{If}}\left[k_\mathrm{base}(I_r\sin\delta_\mathrm{PLL} - I_i\cos\delta_\mathrm{PLL}) - I_{qM}\right] \\
  0 &= -\dot{\delta}_\mathrm{IT}^{\max} + K_I\,\text{min}\left(\text{max}\left(I_d^{\max} - I_{dM}, -\dfrac{\delta_\mathrm{IT}^{\max}}{\epsilon_T R_I}\right), \dfrac{1}{\epsilon_T R_I}(\delta^{\max} - \delta_\mathrm{IT}^{\max})\right) \\
  0 &= -\dot{\delta}_\mathrm{IT}^{\min} + K_I\,\text{max}\left(\text{min}\left(-K_e I_d^{\max} - I_{dM}, -\dfrac{\delta_\mathrm{IT}^{\min}}{\epsilon_T R_I}\right), -\dfrac{1}{\epsilon_T R_I}(\delta^{\max} + \delta_\mathrm{IT}^{\min})\right) \\
  0 &= -\dot{x}_\mathrm{PLL} + \dfrac{1}{\omega_0}\text{antiwindup}(\omega_0 x_\mathrm{PLL}, \omega_0 K_\mathrm{ipll} V_q;\, \omega_0\omega_\mathrm{PLL}^{\min}, \omega_0\omega_\mathrm{PLL}^{\max}) \\
  0 &= -\dot{\delta}_\mathrm{PLL} + s_\mathrm{PLL}\,\omega_0\omega_\mathrm{PLL}
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -\omega_\mathrm{PLL} + \dfrac{1}{\omega_0}\text{clamp}\left(\omega_0(K_\mathrm{ppll} V_q + x_\mathrm{PLL});\, \omega_0\omega_\mathrm{PLL}^{\min}, \omega_0\omega_\mathrm{PLL}^{\max}\right) \\
  0 &= -I_\mathrm{rem} + \sqrt{\text{max}\left(I_\mathrm{ss}^2 - I_\mathrm{pr}^2, 0\right)} \\
  0 &= -E^{\min} + \sqrt{(V_M - I_q^{\max} X_e)^2 + (I_{dM} X_e)^2} \\
  0 &= -E^{\max} + \sqrt{(V_M + I_q^{\max} X_e)^2 + (I_{dM} X_e)^2} \\
  0 &= -E + \text{min}\left(\text{max}\left(K_\mathrm{pv}(V_\mathrm{cmd} - V_M) + x_E, E^{\min}\right), E^{\max}\right) \\
  0 &= -k_\mathrm{base} I_r + k_I I_r^\mathrm{u} \\
  0 &= -k_\mathrm{base} I_i + k_I I_i^\mathrm{u} \\
  0 &= -P^\mathrm{br} + V_r I_r + V_i I_i \\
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

Symbol                | Units  | JSON         | Description                                                    | Default
----------------------|--------|--------------|----------------------------------------------------------------|--------
$I_r$                 | [p.u.] | `ir`         | Initial real terminal current into the bus on system base      |
$I_i$                 | [p.u.] | `ii`         | Initial imaginary terminal current into the bus on system base |
                      | -      | `in_service` | Initial service status                                         | `true`
$\omega$              | [p.u.] | `speed`      | Internal frequency deviation                                   |
$P^\mathrm{br}$       | [p.u.] | `pbranch`    | Active power into the bus                                      |
$Q^\mathrm{br}$       | [p.u.] | `qbranch`    | Reactive power into the bus                                    |
$\omega_\mathrm{ref}$ | [p.u.] | `wref`       | Frequency reference, absolute per unit                         | 1.0
$P^\mathrm{ref}$      | [p.u.] | `pref`       | Active-power reference                                         | 0.0
$V_\mathrm{ref}$      | [p.u.] | `vref`       | Voltage-control reference                                      | 0.0
$Q^\mathrm{ref}$      | [p.u.] | `qref`       | Reactive-power reference                                       | 0.0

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
  P_M &\leftarrow k_\mathrm{base} P^\mathrm{br} \\
  Q_M &\leftarrow k_\mathrm{base} Q^\mathrm{br} \\
  V_M &\leftarrow E_C \\
  I_i^\mathrm{u} &\leftarrow k_\mathrm{base}I_i \\
  I_r^\mathrm{u} &\leftarrow k_\mathrm{base}I_r \\
  E_i &\leftarrow V_i + X_e I_r^\mathrm{u} + R_e I_i^\mathrm{u} \\
  E_r &\leftarrow V_r + R_e I_r^\mathrm{u} - X_e I_i^\mathrm{u} \\
  E &\leftarrow \sqrt{E_r^2 + E_i^2} \\
  x_E &\leftarrow E \\
  \delta_\mathrm{IT} &\leftarrow \text{atan2}(E_i V_r - E_r V_i, E_r V_r + E_i V_i) \\
  \omega_\mathrm{PLL} &\leftarrow 0 \\
  x_D &\leftarrow 0 \\
  x_\mathrm{PLL} &\leftarrow 0 \\
  \omega_D^\mathrm{in} &\leftarrow \omega + s_\omega(\omega_\mathrm{PLL} - \omega) \\
  P_D &\leftarrow \dfrac{1}{m_p}(1 + \omega_D^\mathrm{in} - \omega_\mathrm{ref}) \\
  \delta_\mathrm{IT}^{\max} &\leftarrow \delta^{\max} \\
  \delta_\mathrm{IT}^{\min} &\leftarrow -\delta^{\max} \\
  \delta_\mathrm{PLL} &\leftarrow \text{atan2}(V_i, V_r) \\
  I_{dM} &\leftarrow k_\mathrm{base}(I_r\cos\delta_\mathrm{PLL} + I_i\sin\delta_\mathrm{PLL}) \\
  I_{qM} &\leftarrow k_\mathrm{base}(I_r\sin\delta_\mathrm{PLL} - I_i\cos\delta_\mathrm{PLL}) \\
  I_\mathrm{pr} &\leftarrow \text{clamp}\left(I_{qM} + s_\mathrm{PQ}(I_{dM} - I_{qM});\, -I_\mathrm{ss}, I_\mathrm{ss}\right) \\
  I_\mathrm{rem} &\leftarrow \sqrt{\text{max}\left(I_\mathrm{ss}^2 - I_\mathrm{pr}^2, 0\right)} \\
  I_q^{\max} &\leftarrow I_F + s_\mathrm{PQ}(I_\mathrm{rem} - I_F) \\
  E^{\min} &\leftarrow \sqrt{(V_M - I_q^{\max} X_e)^2 + (I_{dM} X_e)^2} \\
  E^{\max} &\leftarrow \sqrt{(V_M + I_q^{\max} X_e)^2 + (I_{dM} X_e)^2}
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|----------------------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | $P^\mathrm{br}$ (system base)
`q`     | [p.u.] | Reactive power into the bus           | $Q^\mathrm{br}$ (system base)
`speed` | [p.u.] | Internal frequency deviation          | $\omega$
`delta` | [rad]  | Internal voltage angle                | Relative to the synchronous frame
`e`     | [p.u.] | Internal voltage magnitude            | $E$
