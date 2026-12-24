# REGFMC1

REGFMC1 is the WECC hybrid-control inverter model REGFM_C1. A grid-forming
branch, a virtual synchronous machine behind an impedance, acts in parallel
with a grid-following current source. Both share one terminal-current limit.

## Notes

- At rest the grid-forming branch carries no power and the commands of the
  grid-following branch are the terminal power.
- [REPCGFMC1](../../Controller/REPCGFMC1/README.md) supplies `vref`, `wref`,
  `pcmdgfl`, and `qcmdgfl`, and reads `vterm`.
- $P_\mathrm{GFM}$ and $I_{Q\mathrm{GFM}}$ are those of the branch before the
  terminal-current limit, as Fig. 1 defines them.
- `Vref0` is used as entered; a zero does not select the initial voltage.
- The rule $\text{sqrtramp}$ is defined in [Appendix A](#appendix-a-sqrtramp).

## Block Diagram

![REGFMC1 converter block diagram](../../../../../docs/Figures/PhasorDynamics/REGFMC1/diagram.png)

Figure 1: REGFMC1 converter model. Figure courtesy of the
[PowerWorld REGFMC1 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Machine%20Model%20REGFM_C1.htm).

## Model Parameters

Symbol                         | Units     | JSON         | Description                                                 | Typical Value | Note
-------------------------------|-----------|--------------|-------------------------------------------------------------|---------------|-------------------------------------------------
$S^\mathrm{base}$              | [MVA]     | `mva`        | Component power base                                        | 100.0         |
$s_F$                          | [boolean] | `FFlag`      | Active-power and frequency droop flag                       | `true`        |
$s_V$                          | [boolean] | `Vflag`      | Voltage droop flag                                          | `true`        |
$s_\mathrm{PQ}$                | [boolean] | `PQFlag`     | Current priority of the grid-following branch               | `true`        | 0 reactive; 1 active
$R_e$                          | [p.u.]    | `Re`         | Virtual resistance                                          | 0.0           | Component base
$X_e$                          | [p.u.]    | `Xe`         | Virtual reactance                                           | 0.15          | Component base
$m_q$                          | [p.u.]    | `Mq`         | Reactive-current and voltage droop gain                     | 0.05          | Component base
$K_\mathrm{pE}$                | [p.u.]    | `KpE`        | Voltage-controller proportional gain                        | 0.0           | Component base
$K_\mathrm{iE}$                | [p.u./s]  | `KiE`        | Voltage-controller integral gain                            | 1.0           | Component base
$\Delta E^{\max}$              | [p.u.]    | `DEmax`      | Maximum voltage-controller output                           | 0.5           |
$\Delta E^{\min}$              | [p.u.]    | `DEmin`      | Minimum voltage-controller output                           | -0.5          |
$\Delta P_D^{\max}$            | [p.u.]    | `DPDmax`     | Maximum damping power                                       | 1.0           | Component base
$\Delta P_D^{\min}$            | [p.u.]    | `DPDmin`     | Minimum damping power                                       | -1.0          | Component base
$T_\mathrm{Vr}$                | [s]       | `TVr`        | Voltage-reference filter time constant                      | 0.02          |
$T_\mathrm{VSM}$               | [s]       | `TVSM`       | Internal-voltage lag time constant                          | 0.02          |
$\Delta P_\mathrm{GFM}^{\max}$ | [p.u.]    | `DPGFMmax`   | Maximum droop power                                         | 1.0           | Component base
$\Delta P_\mathrm{GFM}^{\min}$ | [p.u.]    | `DPGFMmin`   | Minimum droop power                                         | -1.0          | Component base
$T_{\omega\mathrm{r}}$         | [s]       | `Twr`        | Frequency-reference filter time constant                    | 0.02          |
$T_{\omega\mathrm{m}}$         | [s]       | `Twm`        | Internal-frequency filter time constant                     | 0.02          |
$m_p$                          | [p.u.]    | `Mp`         | Active-power and frequency droop gain                       | 0.02          | Component base
$\omega^{\max}$                | [p.u.]    | `Dwmax`      | Maximum internal frequency deviation                        | 0.1           |
$\omega^{\min}$                | [p.u.]    | `Dwmin`      | Minimum internal frequency deviation                        | -0.1          |
$H$                            | [s]       | `H`          | Inertia constant                                            | 1.0           | Component base
$D_1$                          | [p.u.]    | `D1`         | Damping gain                                                | 0.0           | Component base
$D_2$                          | [p.u.]    | `D2`         | Transient damping gain                                      | 100.0         | Component base
$\omega_D$                     | [rad/s]   | `wD`         | Corner frequency of the transient damping                   | 5.0           |
$T_\mathrm{Vf}$                | [s]       | `TVf`        | Voltage filter time constant                                | 0.02          |
$T_\mathrm{Pf}$                | [s]       | `TPf`        | Active-power filter time constant                           | 0.01          |
$T_\mathrm{If}$                | [s]       | `TIf`        | Reactive-current filter time constant                       | 0.02          |
$V^{\min}$                     | [p.u.]    | `Vmin`       | Minimum voltage of the current-command divisor              | 0.1           |
$V_\mathrm{ref0}$              | [p.u.]    | `Vref0`      | Voltage reference of the grid-following branch              | 1.0           |
$D_{V\mathrm{L}}$              | [p.u.]    | `dbVL1`      | Lower voltage deadband threshold                            | -0.1          | Not positive; overvoltage side
$D_{V\mathrm{H}}$              | [p.u.]    | `dbVH1`      | Upper voltage deadband threshold                            | 0.1           | Undervoltage side
$K_\mathrm{qv}$                | [p.u.]    | `Kqv`        | Voltage-control gain of the grid-following branch           | 2.0           | Component base
$I^{\max}$                     | [p.u.]    | `Imax`       | Maximum terminal current                                    | 1.2           | Component base; not positive disables the limits
$K_f$                          | [p.u.]    | `Kf`         | Priority-current limit factor                               | 1.0           |
$P_\mathrm{GFL}^{\max}$        | [p.u.]    | `PcmdGFLmax` | Maximum active-power command of the grid-following branch   | 1.0           | Component base
$P_\mathrm{GFL}^{\min}$        | [p.u.]    | `PcmdGFLmin` | Minimum active-power command of the grid-following branch   | -1.0          | Component base
$Q_\mathrm{GFL}^{\max}$        | [p.u.]    | `QcmdGFLmax` | Maximum reactive-power command of the grid-following branch | 0.436         | Component base
$Q_\mathrm{GFL}^{\min}$        | [p.u.]    | `QcmdGFLmin` | Minimum reactive-power command of the grid-following branch | -0.436        | Component base

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{Vr}, T_\mathrm{VSM}, T_{\omega\mathrm{r}}, T_{\omega\mathrm{m}}, T_\mathrm{Vf}, T_\mathrm{Pf}, T_\mathrm{If}\} \\
  S^\mathrm{base} &> 0 \\
  R_e, K_\mathrm{pE}, K_\mathrm{iE}, D_1, D_2, \omega_D, V^{\min}, D_{V\mathrm{H}}, K_\mathrm{qv} &\ge 0 \\
  s_F, s_V, s_\mathrm{PQ} &\in \{0, 1\} \\
  0.04 &\le X_e \le 0.4 \\
  R_e &\le 0.25 X_e \\
  H &\ge 0.1 \\
  s_F = 1 &\Rightarrow m_p > 0 \\
  s_V = 1 &\Rightarrow m_q > 0 \\
  \Delta E^{\min} &< 0 < \Delta E^{\max} \\
  \Delta P_D^{\min} &< 0 < \Delta P_D^{\max} \\
  \Delta P_\mathrm{GFM}^{\min} &< 0 < \Delta P_\mathrm{GFM}^{\max} \\
  \omega^{\min} &< 0 < \omega^{\max} \\
  D_{V\mathrm{L}} &\le 0 \\
  0 &< K_f \le 1 \\
  P_\mathrm{GFL}^{\min} &< P_\mathrm{GFL}^{\max} \\
  Q_\mathrm{GFL}^{\min} &< Q_\mathrm{GFL}^{\max}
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
  \omega_0 &= 2\pi f^\mathrm{base} \\
  I_\mathrm{lim} &= \begin{cases} I^{\max} & I^{\max} > 0 \\
  1000 & \text{otherwise} \end{cases} \\
  K_\omega &= \begin{cases} \dfrac{1}{m_p} & s_F = 1 \\
  0 & s_F = 0 \end{cases} \\
  K_V &= \begin{cases} \dfrac{1}{m_q} & s_V = 1 \\
  0 & s_V = 0 \end{cases}
\end{aligned}
```

## Model Ports

Name      | Port   | Init  | Description
----------|--------|-------|------------------------------------------------------------------
`bus`     | Bus    | Known | Terminal bus voltage
`vref`    | Input  | Known | Voltage reference of the grid-forming branch
`wref`    | Input  | Known | Frequency reference of the grid-forming branch, absolute per unit
`pcmdgfl` | Input  | Known | Active-power command of the grid-following branch
`qcmdgfl` | Input  | Known | Reactive-power command of the grid-following branch
`ir`      | Output | Known | Terminal current, real component
`ii`      | Output | Known | Terminal current, imaginary component
`pbranch` | Output | Known | Active power into the bus
`qbranch` | Output | Known | Reactive power into the bus
`vterm`   | Output | Known | Terminal voltage magnitude
`speed`   | Output | Known | Internal frequency deviation

## Model Variables

### Internal Variables

#### Differential

Symbol                              | Units  | Description                                          | Note
------------------------------------|--------|------------------------------------------------------|-----------------------------------------------------
$\delta$                            | [rad]  | Internal voltage angle                               | State 1 in Fig. 1; relative to the synchronous frame
$E$                                 | [p.u.] | Internal voltage magnitude                           | State 2 in Fig. 1
$x_D$                               | [p.u.] | Transient-damping washout state                      | State 3 in Fig. 1
$\omega$                            | [p.u.] | Internal frequency deviation                         | State 4 in Fig. 1; published through `speed`
$x_E$                               | [p.u.] | Voltage-controller integral                          | State 5 in Fig. 1
$\omega_m^\mathrm{meas}$            | [p.u.] | Filtered internal frequency                          | State 6 in Fig. 1; absolute per unit
$P_\mathrm{inv}$                    | [p.u.] | Filtered active power of the grid-forming branch     | State 7 in Fig. 1; component base
$\omega_\mathrm{ref}^\mathrm{meas}$ | [p.u.] | Filtered frequency reference                         | State 8 in Fig. 1; absolute per unit
$V_\mathrm{ref}^\mathrm{meas}$      | [p.u.] | Filtered voltage reference                           | State 9 in Fig. 1
$V_\mathrm{inv}$                    | [p.u.] | Filtered terminal voltage                            | State 10 in Fig. 1
$I_{Q\mathrm{inv}}$                 | [p.u.] | Filtered reactive current of the grid-forming branch | State 11 in Fig. 1; component base

#### Algebraic

Symbol                           | Units  | Description                                           | Note
---------------------------------|--------|-------------------------------------------------------|-----------------------------------------
$I_{P\mathrm{GFL}}^\mathrm{cmd}$ | [p.u.] | Active-current command of the grid-following branch   | Component base
$I_{Q\mathrm{GFL}}^\mathrm{cmd}$ | [p.u.] | Reactive-current command of the grid-following branch | Component base; positive into the bus
$I_{P\mathrm{GFL}}$              | [p.u.] | Active current of the grid-following branch           | Component base
$I_{Q\mathrm{GFL}}$              | [p.u.] | Reactive current of the grid-following branch         | Component base; positive into the bus
$I_r$                            | [p.u.] | Terminal current, real component                      | System base; published through `ir`
$I_i$                            | [p.u.] | Terminal current, imaginary component                 | System base; published through `ii`
$P^\mathrm{br}$                  | [p.u.] | Active power into the bus                             | System base; published through `pbranch`
$Q^\mathrm{br}$                  | [p.u.] | Reactive power into the bus                           | System base; published through `qbranch`
$V_\mathrm{term}$                | [p.u.] | Terminal voltage magnitude                            | Published through `vterm`

### External Variables

#### Differential

None.

#### Algebraic

Symbol                        | Units  | Description                                                       | Note
------------------------------|--------|-------------------------------------------------------------------|-----------------------------------
$V_r$                         | [p.u.] | Terminal voltage, real component                                  | Bus input
$V_i$                         | [p.u.] | Terminal voltage, imaginary component                             | Bus input
$V_\mathrm{ref}$              | [p.u.] | Voltage reference of the grid-forming branch                      | Signal port `vref`
$\omega_\mathrm{ref}$         | [p.u.] | Frequency reference of the grid-forming branch, absolute per unit | Signal port `wref`
$P_\mathrm{GFL}^\mathrm{cmd}$ | [p.u.] | Active-power command of the grid-following branch                 | Signal port `pcmdgfl`; system base
$Q_\mathrm{GFL}^\mathrm{cmd}$ | [p.u.] | Reactive-power command of the grid-following branch               | Signal port `qcmdgfl`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`max`](../../../../CommonMath.md#maximum), [`ramp`](../../../../CommonMath.md#ramp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  \Delta E_r &= E\cos\delta - V_r \\
  \Delta E_i &= E\sin\delta - V_i \\
  I_{r\mathrm{GFM}} &= G\,\Delta E_r - B\,\Delta E_i \\
  I_{i\mathrm{GFM}} &= B\,\Delta E_r + G\,\Delta E_i \\
  I_r^\mathrm{u} &= I_{r\mathrm{GFM}} + \dfrac{1}{E_C}(V_r I_{P\mathrm{GFL}} + V_i I_{Q\mathrm{GFL}}) \\
  I_i^\mathrm{u} &= I_{i\mathrm{GFM}} + \dfrac{1}{E_C}(V_i I_{P\mathrm{GFL}} - V_r I_{Q\mathrm{GFL}}) \\
  k_I &= \dfrac{I_\mathrm{lim}}{\sqrt{I_\mathrm{lim}^2 + \text{ramp}\left((I_r^\mathrm{u})^2 + (I_i^\mathrm{u})^2 - I_\mathrm{lim}^2\right)}} \\
  P_D &= \text{clamp}\left(D_1\omega + D_2(\omega - x_D);\, \Delta P_D^{\min}, \Delta P_D^{\max}\right) \\
  P_\mathrm{GFM}^\mathrm{cmd} &= \text{clamp}\left(K_\omega(\omega_\mathrm{ref}^\mathrm{meas} - \omega_m^\mathrm{meas});\, \Delta P_\mathrm{GFM}^{\min}, \Delta P_\mathrm{GFM}^{\max}\right) \\
  e_Q &= K_V(V_\mathrm{ref}^\mathrm{meas} - V_\mathrm{inv}) - I_{Q\mathrm{inv}} \\
  I_\mathrm{h} &= s_\mathrm{PQ}I_{P\mathrm{GFL}}^\mathrm{cmd} + (1 - s_\mathrm{PQ})I_{Q\mathrm{GFL}}^\mathrm{cmd} \\
  I_\mathrm{c} &= \text{sqrtramp}\left((I_\mathrm{lim} - I_\mathrm{h})(I_\mathrm{lim} + I_\mathrm{h})\right) \\
  I_{P\mathrm{GFL}}^{\max} &= s_\mathrm{PQ}K_f I_\mathrm{lim} + (1 - s_\mathrm{PQ})I_\mathrm{c} \\
  I_{Q\mathrm{GFL}}^{\max} &= (1 - s_\mathrm{PQ})K_f I_\mathrm{lim} + s_\mathrm{PQ}I_\mathrm{c}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{\delta} + \omega_0\omega \\
  0 &= -\dot{E} + \dfrac{1}{T_\mathrm{VSM}}\left[V_\mathrm{ref}^\mathrm{meas} + \text{clamp}(K_\mathrm{pE}e_Q + x_E;\, \Delta E^{\min}, \Delta E^{\max}) - E\right] \\
  0 &= -\dot{x}_D + \omega_D(\omega - x_D) \\
  0 &= -\dot{\omega} + \text{antiwindup}\left(\omega_0\omega, \dfrac{1}{2H}(P_\mathrm{GFM}^\mathrm{cmd} - P_\mathrm{inv} - P_D);\, \omega_0\omega^{\min}, \omega_0\omega^{\max}\right) \\
  0 &= -\dot{x}_E + \text{antiwindup}(x_E, K_\mathrm{iE}e_Q;\, \Delta E^{\min}, \Delta E^{\max}) \\
  0 &= -\dot{\omega}_m^\mathrm{meas} + \dfrac{1}{T_{\omega\mathrm{m}}}(1 + \omega - \omega_m^\mathrm{meas}) \\
  0 &= -\dot{P}_\mathrm{inv} + \dfrac{1}{T_\mathrm{Pf}}(V_r I_{r\mathrm{GFM}} + V_i I_{i\mathrm{GFM}} - P_\mathrm{inv}) \\
  0 &= -\dot{\omega}_\mathrm{ref}^\mathrm{meas} + \dfrac{1}{T_{\omega\mathrm{r}}}(\omega_\mathrm{ref} - \omega_\mathrm{ref}^\mathrm{meas}) \\
  0 &= -\dot{V}_\mathrm{ref}^\mathrm{meas} + \dfrac{1}{T_\mathrm{Vr}}(V_\mathrm{ref} - V_\mathrm{ref}^\mathrm{meas}) \\
  0 &= -\dot{V}_\mathrm{inv} + \dfrac{1}{T_\mathrm{Vf}}(E_C - V_\mathrm{inv}) \\
  0 &= -\dot{I}_{Q\mathrm{inv}} + \dfrac{1}{T_\mathrm{If}}\left[\dfrac{1}{E_C}(V_i I_{r\mathrm{GFM}} - V_r I_{i\mathrm{GFM}}) - I_{Q\mathrm{inv}}\right]
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -I_{P\mathrm{GFL}}^\mathrm{cmd} + \dfrac{1}{\text{max}(V_\mathrm{inv}, V^{\min})}\text{clamp}(k_\mathrm{base}P_\mathrm{GFL}^\mathrm{cmd};\, P_\mathrm{GFL}^{\min}, P_\mathrm{GFL}^{\max}) \\
  0 &= -I_{Q\mathrm{GFL}}^\mathrm{cmd} + \dfrac{1}{\text{max}(V_\mathrm{inv}, V^{\min})}\text{clamp}(k_\mathrm{base}Q_\mathrm{GFL}^\mathrm{cmd};\, Q_\mathrm{GFL}^{\min}, Q_\mathrm{GFL}^{\max}) + K_\mathrm{qv}\,\text{deadband2}(V_\mathrm{ref0} - V_\mathrm{inv};\, D_{V\mathrm{L}}, D_{V\mathrm{H}}) \\
  0 &= -I_{P\mathrm{GFL}} + \text{clamp}(I_{P\mathrm{GFL}}^\mathrm{cmd};\, -I_{P\mathrm{GFL}}^{\max}, I_{P\mathrm{GFL}}^{\max}) \\
  0 &= -I_{Q\mathrm{GFL}} + \text{clamp}(I_{Q\mathrm{GFL}}^\mathrm{cmd};\, -I_{Q\mathrm{GFL}}^{\max}, I_{Q\mathrm{GFL}}^{\max}) \\
  0 &= -k_\mathrm{base} I_r + k_I I_r^\mathrm{u} \\
  0 &= -k_\mathrm{base} I_i + k_I I_i^\mathrm{u} \\
  0 &= -P^\mathrm{br} + V_r I_r + V_i I_i \\
  0 &= -Q^\mathrm{br} + V_i I_r - V_r I_i \\
  0 &= -V_\mathrm{term} + E_C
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

Symbol                        | Units  | JSON         | Description                                                       | Default
------------------------------|--------|--------------|-------------------------------------------------------------------|--------
$I_r$                         | [p.u.] | `ir`         | Initial real terminal current into the bus on system base         |
$I_i$                         | [p.u.] | `ii`         | Initial imaginary terminal current into the bus on system base    |
                              | -      | `in_service` | Initial service status                                            | `true`
$P^\mathrm{br}$               | [p.u.] | `pbranch`    | Active power into the bus                                         |
$Q^\mathrm{br}$               | [p.u.] | `qbranch`    | Reactive power into the bus                                       |
$V_\mathrm{term}$             | [p.u.] | `vterm`      | Terminal voltage magnitude                                        |
$\omega$                      | [p.u.] | `speed`      | Internal frequency deviation                                      |
$V_\mathrm{ref}$              | [p.u.] | `vref`       | Voltage reference of the grid-forming branch                      | 0.0
$\omega_\mathrm{ref}$         | [p.u.] | `wref`       | Frequency reference of the grid-forming branch, absolute per unit | 0.0
$P_\mathrm{GFL}^\mathrm{cmd}$ | [p.u.] | `pcmdgfl`    | Active-power command of the grid-following branch                 | 0.0
$Q_\mathrm{GFL}^\mathrm{cmd}$ | [p.u.] | `qcmdgfl`    | Reactive-power command of the grid-following branch               | 0.0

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
  V_\mathrm{inv} &\leftarrow E_C \\
  V_\mathrm{ref}^\mathrm{meas} &\leftarrow V_\mathrm{ref} \\
  \omega_m^\mathrm{meas} &\leftarrow 1 + \omega \\
  I_{P\mathrm{GFL}}^\mathrm{cmd} &\leftarrow \dfrac{1}{\text{max}(V_\mathrm{inv}, V^{\min})}\text{clamp}(k_\mathrm{base}P_\mathrm{GFL}^\mathrm{cmd};\, P_\mathrm{GFL}^{\min}, P_\mathrm{GFL}^{\max}) \\
  I_{Q\mathrm{GFL}}^\mathrm{cmd} &\leftarrow \dfrac{1}{\text{max}(V_\mathrm{inv}, V^{\min})}\text{clamp}(k_\mathrm{base}Q_\mathrm{GFL}^\mathrm{cmd};\, Q_\mathrm{GFL}^{\min}, Q_\mathrm{GFL}^{\max}) + K_\mathrm{qv}\,\text{deadband2}(V_\mathrm{ref0} - V_\mathrm{inv};\, D_{V\mathrm{L}}, D_{V\mathrm{H}}) \\
  I_\mathrm{h} &\leftarrow s_\mathrm{PQ}I_{P\mathrm{GFL}}^\mathrm{cmd} + (1 - s_\mathrm{PQ})I_{Q\mathrm{GFL}}^\mathrm{cmd} \\
  I_\mathrm{c} &\leftarrow \text{sqrtramp}\left((I_\mathrm{lim} - I_\mathrm{h})(I_\mathrm{lim} + I_\mathrm{h})\right) \\
  I_{P\mathrm{GFL}}^{\max} &\leftarrow s_\mathrm{PQ}K_f I_\mathrm{lim} + (1 - s_\mathrm{PQ})I_\mathrm{c} \\
  I_{P\mathrm{GFL}} &\leftarrow \text{clamp}(I_{P\mathrm{GFL}}^\mathrm{cmd};\, -I_{P\mathrm{GFL}}^{\max}, I_{P\mathrm{GFL}}^{\max}) \\
  I_{Q\mathrm{GFL}}^{\max} &\leftarrow (1 - s_\mathrm{PQ})K_f I_\mathrm{lim} + s_\mathrm{PQ}I_\mathrm{c} \\
  I_{Q\mathrm{GFL}} &\leftarrow \text{clamp}(I_{Q\mathrm{GFL}}^\mathrm{cmd};\, -I_{Q\mathrm{GFL}}^{\max}, I_{Q\mathrm{GFL}}^{\max}) \\
  \omega_\mathrm{ref}^\mathrm{meas} &\leftarrow \omega_\mathrm{ref} \\
  I_{Q\mathrm{inv}} &\leftarrow 0 \\
  e_Q &\leftarrow K_V(V_\mathrm{ref}^\mathrm{meas} - V_\mathrm{inv}) - I_{Q\mathrm{inv}} \\
  x_E &\leftarrow 0 \\
  E &\leftarrow V_\mathrm{ref}^\mathrm{meas} + \text{clamp}(K_\mathrm{pE}e_Q + x_E;\, \Delta E^{\min}, \Delta E^{\max}) \\
  \delta &\leftarrow \text{atan2}(V_i, V_r) \\
  \Delta E_i &\leftarrow E\sin\delta - V_i \\
  \Delta E_r &\leftarrow E\cos\delta - V_r \\
  I_{i\mathrm{GFM}} &\leftarrow B\,\Delta E_r + G\,\Delta E_i \\
  I_{r\mathrm{GFM}} &\leftarrow G\,\Delta E_r - B\,\Delta E_i \\
  P_\mathrm{inv} &\leftarrow V_r I_{r\mathrm{GFM}} + V_i I_{i\mathrm{GFM}} \\
  x_D &\leftarrow 0
\end{aligned}
```

## Monitors

Monitor | Units  | Description                                   | Note
--------|--------|-----------------------------------------------|-------------------------------------
`ir`    | [p.u.] | Terminal current, real component              | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component         | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus                     | $P^\mathrm{br}$ (system base)
`q`     | [p.u.] | Reactive power into the bus                   | $Q^\mathrm{br}$ (system base)
`vterm` | [p.u.] | Terminal voltage magnitude                    | $V_\mathrm{term}$
`speed` | [p.u.] | Internal frequency deviation                  | $\omega$
`delta` | [rad]  | Internal voltage angle                        | $\delta$
`e`     | [p.u.] | Internal voltage magnitude                    | $E$
`ipgfl` | [p.u.] | Active current of the grid-following branch   | $I_{P\mathrm{GFL}}$ (component base)
`iqgfl` | [p.u.] | Reactive current of the grid-following branch | $I_{Q\mathrm{GFL}}$ (component base)

## Appendix A: `sqrtramp`

The current left on the current circle uses a smooth
$\sqrt{\max(x, 0)}$ with the CommonMath
[smoothing scale](../../../../CommonMath.md#primitives) $\mu$:

```math
\begin{aligned}
  h(x) &= \dfrac{1}{2}\left(x + \sqrt{x^2 + 10^{-12}}\right) \\
  \text{sqrtramp}(x) &= \dfrac{h(x)}{\sqrt{h(x) + \mu^{-2}}}
\end{aligned}
```
