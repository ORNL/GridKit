# REGFMA1

REGFMA1 is the WECC droop-controlled grid-forming inverter model REGFM_A1: an
internal voltage behind a coupling impedance, with active-power and frequency
droop, reactive-power and voltage droop, and a terminal-current limit.

## Notes

- `QVflag` is not used. In PowerWorld it only selects the initial `qref`: zero
  when set, the initial reactive power otherwise. Both `vref` and `qref` act in
  either mode.
- The power-limit integrators rest at zero while the power is inside its
  limits. They approach that bound through a 1 ms lag.

## Block Diagram

![REGFMA1 converter block diagram](../../../../../docs/Figures/PhasorDynamics/REGFMA1/diagram.png)

Figure 1: REGFMA1 converter model. Figure courtesy of the
[PowerWorld REGFMA1 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Machine%20Model%20REGFM_A1.htm).

## Model Parameters

Symbol             | Units     | JSON     | Description                              | Typical Value | Note
-------------------|-----------|----------|------------------------------------------|---------------|------------------------------------------------
$S^\mathrm{base}$  | [MVA]     | `mva`    | Component power base                     | 100.0         |
$T_\mathrm{Pf}$    | [s]       | `TPf`    | Active-power filter time constant        | 0.02          |
$T_\mathrm{Qf}$    | [s]       | `TQf`    | Reactive-power filter time constant      | 0.02          |
$T_\mathrm{Vf}$    | [s]       | `TVf`    | Voltage filter time constant             | 0.02          |
$R_e$              | [p.u.]    | `Re`     | Coupling resistance                      | 0.0           |
$X_e$              | [p.u.]    | `Xe`     | Coupling reactance                       | 0.15          |
$I^{\max}$         | [p.u.]    | `Imax`   | Maximum output current                   | 2.0           | 0 disables the limit
$E^{\max}$         | [p.u.]    | `Emax`   | Maximum internal voltage                 | 1.15          |
$E^{\min}$         | [p.u.]    | `Emin`   | Minimum internal voltage                 | 0.0           |
$P^{\max}$         | [p.u.]    | `Pmax`   | Maximum active power                     | 1.0           |
$P^{\min}$         | [p.u.]    | `Pmin`   | Minimum active power                     | 0.0           |
$Q^{\max}$         | [p.u.]    | `Qmax`   | Maximum reactive power                   | 1.0           |
$Q^{\min}$         | [p.u.]    | `Qmin`   | Minimum reactive power                   | -1.0          |
$m_p$              | [p.u.]    | `Mp`     | Active-power and frequency droop gain    | 0.01          |
$m_q$              | [p.u.]    | `Mq`     | Reactive-power and voltage droop gain    | 0.05          |
$K_\mathrm{pv}$    | [p.u.]    | `Kpv`    | Voltage-controller proportional gain     | 0.0           |
$K_\mathrm{iv}$    | [p.u./s]  | `Kiv`    | Voltage-controller integral gain         | 5.86          |
$K_\mathrm{ppmax}$ | [p.u.]    | `Kppmax` | Active-power limiter proportional gain   | 0.01          |
$K_\mathrm{ipmax}$ | [p.u./s]  | `Kipmax` | Active-power limiter integral gain       | 0.1           |
$K_\mathrm{pqmax}$ | [p.u.]    | `Kpqmax` | Reactive-power limiter proportional gain | 3.0           |
$K_\mathrm{iqmax}$ | [p.u./s]  | `Kiqmax` | Reactive-power limiter integral gain     | 20.0          |
$s_V$              | [boolean] | `Vflag`  | Voltage-controller flag                  | `true`        | 0 applies the voltage command directly
$s_\mathrm{QV}$    | [boolean] | `QVflag` | Reference mode flag                      | `true`        | 1 voltage reference; 0 reactive-power reference

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{Pf}, T_\mathrm{Qf}, T_\mathrm{Vf}\} \\
  S^\mathrm{base} &> 0 \\
  R_e, I^{\max}, K_\mathrm{ppmax}, K_\mathrm{ipmax}, K_\mathrm{pqmax}, K_\mathrm{iqmax} &\ge 0 \\
  s_V, s_\mathrm{QV} &\in \{0, 1\} \\
  X_e &\ge 10^{-4} \\
  E^{\min} &< E^{\max} \\
  P^{\min} &< P^{\max} \\
  Q^{\min} &< Q^{\max} \\
  m_p &> 0 \\
  K_\mathrm{iv} &> 0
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
  \epsilon_K &= 10^{-6} \\
  S_P &= \max(K_\mathrm{ppmax}, \epsilon_K) \\
  S_Q &= \max(K_\mathrm{pqmax}, \epsilon_K) \\
  R_P &= \max(K_\mathrm{ipmax}, \epsilon_K) \\
  R_Q &= \max(K_\mathrm{iqmax}, \epsilon_K) \\
  s_I &= \begin{cases} 1 & I^{\max} > 0 \\
  0 & \text{otherwise} \end{cases}
\end{aligned}
```

## Model Ports

Name      | Port   | Init  | Description
----------|--------|-------|--------------------------------------
`bus`     | Bus    | Known | Terminal bus voltage
`pref`    | Input  | Known | Active-power reference
`vref`    | Input  | Known | Voltage-control reference
`qref`    | Input  | Known | Reactive-power reference
`speed`   | Output | Known | Frequency deviation
`ir`      | Output | Known | Terminal current, real component
`ii`      | Output | Known | Terminal current, imaginary component
`pbranch` | Output | Known | Active power into the bus
`qbranch` | Output | Known | Reactive power into the bus

## Model Variables

### Internal Variables

#### Differential

Symbol   | Units  | Description                               | Note
---------|--------|-------------------------------------------|-----------------------------------------------------
$\delta$ | [rad]  | Internal voltage angle                    | State 1 in Fig. 1; relative to the synchronous frame
$x_E$    | [p.u.] | Voltage-controller integrator             | State 2 in Fig. 1
$P_M$    | [p.u.] | Filtered active power                     | State 3 in Fig. 1; component base
$Q_M$    | [p.u.] | Filtered reactive power                   | State 4 in Fig. 1; component base
$V_M$    | [p.u.] | Filtered terminal voltage                 | State 5 in Fig. 1
$x_6$    | [p.u.] | Maximum active-power limiter integrator   | State 6 in Fig. 1
$x_7$    | [p.u.] | Minimum active-power limiter integrator   | State 7 in Fig. 1
$x_8$    | [p.u.] | Maximum reactive-power limiter integrator | State 8 in Fig. 1
$x_9$    | [p.u.] | Minimum reactive-power limiter integrator | State 9 in Fig. 1

#### Algebraic

Symbol          | Units  | Description                           | Note
----------------|--------|---------------------------------------|-----------------------------------------
$\omega$        | [p.u.] | Frequency deviation                   | Published through `speed`
$E$             | [p.u.] | Internal voltage magnitude            |
$I_r$           | [p.u.] | Terminal current, real component      | System base; published through `ir`
$I_i$           | [p.u.] | Terminal current, imaginary component | System base; published through `ii`
$P^\mathrm{br}$ | [p.u.] | Active power into the bus             | System base; published through `pbranch`
$Q^\mathrm{br}$ | [p.u.] | Reactive power into the bus           | System base; published through `qbranch`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                           | Note
-----------------|--------|---------------------------------------|--------------------------------
$V_r$            | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$            | [p.u.] | Terminal voltage, imaginary component | Bus input
$P^\mathrm{ref}$ | [p.u.] | Active-power reference                | Signal port `pref`; system base
$V_\mathrm{ref}$ | [p.u.] | Voltage-control reference             | Signal port `vref`
$Q^\mathrm{ref}$ | [p.u.] | Reactive-power reference              | Signal port `qref`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum), [`ramp`](../../../../CommonMath.md#ramp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  u_P^{\max} &= S_P\,\text{min}\left(\dfrac{1}{S_P}\left[K_\mathrm{ppmax}(P^{\max} - P_M) + x_6\right], 0\right) \\
  u_P^{\min} &= S_P\,\text{max}\left(\dfrac{1}{S_P}\left[K_\mathrm{ppmax}(P^{\min} - P_M) + x_7\right], 0\right) \\
  u_Q^{\max} &= S_Q\,\text{min}\left(\dfrac{1}{S_Q}\left[K_\mathrm{pqmax}(Q^{\max} - Q_M) + x_8\right], 0\right) \\
  u_Q^{\min} &= S_Q\,\text{max}\left(\dfrac{1}{S_Q}\left[K_\mathrm{pqmax}(Q^{\min} - Q_M) + x_9\right], 0\right) \\
  V_\mathrm{cmd} &= V_\mathrm{ref} + m_q(k_\mathrm{base} Q^\mathrm{ref} - Q_M) + u_Q^{\max} + u_Q^{\min} \\
  \Delta E_r &= E\cos\delta - V_r \\
  \Delta E_i &= E\sin\delta - V_i \\
  I_r^\mathrm{u} &= G\,\Delta E_r - B\,\Delta E_i \\
  I_i^\mathrm{u} &= B\,\Delta E_r + G\,\Delta E_i \\
  k_I &= 1 + s_I\left[\dfrac{I^{\max}}{\sqrt{(I^{\max})^2 + \text{ramp}\left((I_r^\mathrm{u})^2 + (I_i^\mathrm{u})^2 - (I^{\max})^2\right)}} - 1\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{\delta} + 2\pi f^\mathrm{base}\omega \\
  0 &= -\dot{x}_E + s_V\,\text{antiwindup}\left(x_E, K_\mathrm{iv}(V_\mathrm{cmd} - V_M);\, E^{\min}, E^{\max}\right) \\
  0 &= -\dot{P}_M + \dfrac{1}{T_\mathrm{Pf}}(k_\mathrm{base} P^\mathrm{br} - P_M) \\
  0 &= -\dot{Q}_M + \dfrac{1}{T_\mathrm{Qf}}(k_\mathrm{base} Q^\mathrm{br} - Q_M) \\
  0 &= -\dot{V}_M + \dfrac{1}{T_\mathrm{Vf}}(E_C - V_M) \\
  0 &= -\dot{x}_6 + K_\mathrm{ipmax}\,\text{min}\left(P^{\max} - P_M, -\dfrac{x_6}{\epsilon_T R_P}\right) \\
  0 &= -\dot{x}_7 + K_\mathrm{ipmax}\,\text{max}\left(P^{\min} - P_M, -\dfrac{x_7}{\epsilon_T R_P}\right) \\
  0 &= -\dot{x}_8 + K_\mathrm{iqmax}\,\text{min}\left(Q^{\max} - Q_M, -\dfrac{x_8}{\epsilon_T R_Q}\right) \\
  0 &= -\dot{x}_9 + K_\mathrm{iqmax}\,\text{max}\left(Q^{\min} - Q_M, -\dfrac{x_9}{\epsilon_T R_Q}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -\omega + m_p(k_\mathrm{base} P^\mathrm{ref} - P_M) + u_P^{\max} + u_P^{\min} \\
  0 &= -E + \text{clamp}\left(V_\mathrm{cmd} + s_V\left[K_\mathrm{pv}(V_\mathrm{cmd} - V_M) + x_E - V_\mathrm{cmd}\right];\, E^{\min}, E^{\max}\right) \\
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

Symbol           | Units  | JSON         | Description                                                    | Default
-----------------|--------|--------------|----------------------------------------------------------------|--------
$I_r$            | [p.u.] | `ir`         | Initial real terminal current into the bus on system base      |
$I_i$            | [p.u.] | `ii`         | Initial imaginary terminal current into the bus on system base |
                 | -      | `in_service` | Initial service status                                         | `true`
$\omega$         | [p.u.] | `speed`      | Frequency deviation                                            |
$P^\mathrm{br}$  | [p.u.] | `pbranch`    | Active power into the bus                                      |
$Q^\mathrm{br}$  | [p.u.] | `qbranch`    | Reactive power into the bus                                    |
$P^\mathrm{ref}$ | [p.u.] | `pref`       | Active-power reference                                         | 0.0
$V_\mathrm{ref}$ | [p.u.] | `vref`       | Voltage-control reference                                      | 0.0
$Q^\mathrm{ref}$ | [p.u.] | `qref`       | Reactive-power reference                                       | 0.0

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
  \delta &\leftarrow \text{atan2}(E_i, E_r) \\
  E &\leftarrow \sqrt{E_r^2 + E_i^2} \\
  x_E &\leftarrow E \\
  x_6 &\leftarrow 0 \\
  x_7 &\leftarrow 0 \\
  x_8 &\leftarrow 0 \\
  x_9 &\leftarrow 0
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|------------------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | $P^\mathrm{br}$ (system base)
`q`     | [p.u.] | Reactive power into the bus           | $Q^\mathrm{br}$ (system base)
`speed` | [p.u.] | Frequency deviation                   | $\omega$
`delta` | [rad]  | Internal voltage angle                | $\delta$
`e`     | [p.u.] | Internal voltage magnitude            | $E$
