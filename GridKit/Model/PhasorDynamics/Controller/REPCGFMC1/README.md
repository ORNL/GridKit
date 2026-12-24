# REPCGFMC1

REPCGFMC1 is the WECC renewable energy plant-control model REPCGFM_C1 for
hybrid inverters. It sets the frequency and voltage references of the
grid-forming branch and the active- and reactive-power commands of the
grid-following branch of [REGFMC1](../../Converter/REGFMC1/README.md).

## Notes

- `FFRFlag` must be 0: the fast frequency response is a timed action. Its
  parameters `FFFRhigh` to `DFFR` are omitted.
- `bus` is the measured site bus, and `p` and `q` are measured on the monitored
  branch, positive toward the grid. `MeasFlag` is omitted, because the measured
  branch terminal sets the sign.
- A value of `Rloss` or `Xloss` that is not positive is calculated from the
  initial losses between the inverter and the site.
- $\Delta V$ (`DVerr` in Fig. 1) matches the initial voltage reference for
  either value of `VrefFlag`.
- The threshold `Vfth` acts on the filtered voltage
  $V_\mathrm{site}^\mathrm{meas}$.
- Set `MVABase` to the rating of the inverter.
- With `freq` unattached the frequency stays at 1.0 p.u. `freq` and `freqref`
  are absolute per unit, and the frequency deadband and droop are evaluated in
  rad/s.
- The droop response [`droop`](../REPCA/README.md#appendix-a-droop) is defined
  in the REPCA README.

## Block Diagram

![REPCGFMC1 plant control block diagram](../../../../../docs/Figures/PhasorDynamics/REPCGFMC1/diagram.png)

Figure 1: REPCGFMC1 plant control model. Figure courtesy of the
[PowerWorld REPCGFMC1 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Plant%20Controller%20REPCGFM_C1.htm).

## Model Parameters

Symbol                   | Units     | JSON       | Description                                      | Typical Value | Note
-------------------------|-----------|------------|--------------------------------------------------|---------------|----------------------------------------------
$s_\mathrm{V}$           | [boolean] | `VFlag`    | Site voltage control flag                        | `true`        | 0 reactive-power reference; 1 voltage control
$s_\mathrm{Vref}$        | [boolean] | `VrefFlag` | Source of the grid-forming voltage reference     | `true`        | 0 inverter voltage; 1 site voltage
$s_\mathrm{FFR}$         | [boolean] | `FFRFlag`  | Fast frequency response flag                     | `false`       | Must be 0
$R_f^{\max}$             | [p.u./s]  | `FRmax`    | Maximum rate of the measured frequency           | 99.0          |
$R_f^{\min}$             | [p.u./s]  | `FRmin`    | Minimum rate of the measured frequency           | -99.0         |
$T_\mathrm{frq}$         | [s]       | `Tfrq`     | Frequency filter time constant                   | 0.05          |
$V_\mathrm{fth}$         | [p.u.]    | `Vfth`     | Voltage below which the frequency error is zero  | 0.5           |
$F_\mathrm{ref}^{\max}$  | [p.u.]    | `Frefmax`  | Maximum frequency reference                      | 1.05          |
$F_\mathrm{ref}^{\min}$  | [p.u.]    | `Frefmin`  | Minimum frequency reference                      | 0.95          |
$T_\mathrm{fref}$        | [s]       | `Tfref`    | Frequency-reference lag time constant            | 0.1           |
$T_\mathrm{Vmeas}$       | [s]       | `TVmeas`   | Voltage filter time constant                     | 0.02          |
$T_\mathrm{Vlag}$        | [s]       | `TVlag`    | Inverter-voltage communication lag time constant | 0.05          |
$R_\mathrm{loss}$        | [p.u.]    | `Rloss`    | Resistance of the active-power losses            | 0.0           | Not positive: calculated
$X_\mathrm{loss}$        | [p.u.]    | `Xloss`    | Reactance of the reactive-power losses           | 0.0           | Not positive: calculated
$V_\mathrm{ref}^{\max}$  | [p.u.]    | `Vrefmax`  | Maximum voltage reference                        | 1.1           |
$V_\mathrm{ref}^{\min}$  | [p.u.]    | `Vrefmin`  | Minimum voltage reference                        | 0.9           |
$T_\mathrm{Vref}$        | [s]       | `TVref`    | Voltage-reference lag time constant              | 0.1           |
$D_{f\mathrm{L}}$        | [p.u.]    | `dbfL1`    | Lower frequency deadband threshold               | -0.0006       | Not positive
$D_{f\mathrm{H}}$        | [p.u.]    | `dbfH1`    | Upper frequency deadband threshold               | 0.0006        |
$D_\mathrm{dn}$          | [p.u.]    | `Ddn`      | Droop gain above the reference frequency         | 20.0          |
$D_\mathrm{up}$          | [p.u.]    | `Dup`      | Droop gain below the reference frequency         | 20.0          |
$P_\mathrm{freq}^{\max}$ | [p.u.]    | `Pfreqmax` | Maximum active power of the frequency droop      | 1.0           |
$P_\mathrm{freq}^{\min}$ | [p.u.]    | `Pfreqmin` | Minimum active power of the frequency droop      | -1.0          |
$P_\mathrm{ref}^{\max}$  | [p.u.]    | `Prefmax`  | Maximum active-power target                      | 1.0           | Component base
$P_\mathrm{ref}^{\min}$  | [p.u.]    | `Prefmin`  | Minimum active-power target                      | -1.0          | Component base
$T_\mathrm{Pmeas}$       | [s]       | `TPmeas`   | Active-power filter time constant                | 0.05          |
$K_\mathrm{ip}$          | [p.u./s]  | `Kip`      | Active-power integral gain                       | 0.5           |
$\Delta P^{\max}$        | [p.u.]    | `PerrRmax` | Maximum active-power error                       | 1.0           |
$\Delta P^{\min}$        | [p.u.]    | `PerrRmin` | Minimum active-power error                       | -1.0          |
$P_\mathrm{err}^{\max}$  | [p.u.]    | `Perrmax`  | Maximum active-power correction                  | 0.2           |
$P_\mathrm{err}^{\min}$  | [p.u.]    | `Perrmin`  | Minimum active-power correction                  | -0.2          |
$T_\mathrm{Plag}$        | [s]       | `TPlag`    | Active-power command lag time constant           | 0.05          |
$Q_\mathrm{ref}^{\max}$  | [p.u.]    | `Qrefmax`  | Maximum reactive-power target                    | 0.436         | Component base
$Q_\mathrm{ref}^{\min}$  | [p.u.]    | `Qrefmin`  | Minimum reactive-power target                    | -0.436        | Component base
$T_\mathrm{Qmeas}$       | [s]       | `TQmeas`   | Reactive-power filter time constant              | 0.05          |
$K_\mathrm{iq}$          | [p.u./s]  | `Kiq`      | Reactive-power integral gain                     | 0.5           |
$\Delta Q^{\max}$        | [p.u.]    | `QerrRmax` | Maximum reactive-power error                     | 1.0           |
$\Delta Q^{\min}$        | [p.u.]    | `QerrRmin` | Minimum reactive-power error                     | -1.0          |
$Q_\mathrm{err}^{\max}$  | [p.u.]    | `Qerrmax`  | Maximum reactive-power correction                | 0.2           |
$Q_\mathrm{err}^{\min}$  | [p.u.]    | `Qerrmin`  | Minimum reactive-power correction                | -0.2          |
$T_\mathrm{Qlag}$        | [s]       | `TQlag`    | Reactive-power command lag time constant         | 0.05          |
$V_\mathrm{err}^{\max}$  | [p.u.]    | `Verrmax`  | Maximum site voltage error                       | 0.1           |
$V_\mathrm{err}^{\min}$  | [p.u.]    | `Verrmin`  | Minimum site voltage error                       | -0.1          |
$D_{V\mathrm{L}}$        | [p.u.]    | `dbVSL1`   | Lower site voltage deadband threshold            | 0.0           | Not positive
$D_{V\mathrm{H}}$        | [p.u.]    | `dbVSH1`   | Upper site voltage deadband threshold            | 0.0           |
$K_\mathrm{pvc}$         | [p.u.]    | `Kpvc`     | Site voltage control proportional gain           | 1.0           |
$K_\mathrm{ivc}$         | [p.u./s]  | `Kivc`     | Site voltage control integral gain               | 0.5           |
$Q_\mathrm{vc}^{\max}$   | [p.u.]    | `Qvcmax`   | Maximum output of the site voltage control       | 0.436         | Component base
$Q_\mathrm{vc}^{\min}$   | [p.u.]    | `Qvcmin`   | Minimum output of the site voltage control       | -0.436        | Component base
$T_\mathrm{vc}$          | [s]       | `Tvc`      | Site voltage control time constant               | 0.05          |
$S^\mathrm{base}$        | [MVA]     | `MVABase`  | Component power base                             | 100.0         |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{frq}, T_\mathrm{fref}, T_\mathrm{Vmeas}, T_\mathrm{Vlag}, T_\mathrm{Vref}, T_\mathrm{Pmeas}, T_\mathrm{Plag}, T_\mathrm{Qmeas}, T_\mathrm{Qlag}, T_\mathrm{vc}\} \\
  S^\mathrm{base} &> 0 \\
  V_\mathrm{fth}, D_{f\mathrm{H}}, D_\mathrm{dn}, D_\mathrm{up}, K_\mathrm{ip}, K_\mathrm{iq}, D_{V\mathrm{H}}, K_\mathrm{pvc}, K_\mathrm{ivc} &\ge 0 \\
  s_\mathrm{V}, s_\mathrm{Vref}, s_\mathrm{FFR} &\in \{0, 1\} \\
  s_\mathrm{FFR} &= 0 \\
  R_f^{\min} &< 0 < R_f^{\max} \\
  F_\mathrm{ref}^{\min} &< F_\mathrm{ref}^{\max} \\
  V_\mathrm{ref}^{\min} &< V_\mathrm{ref}^{\max} \\
  D_{f\mathrm{L}}, D_{V\mathrm{L}} &\le 0 \\
  P_\mathrm{freq}^{\min} &< 0 < P_\mathrm{freq}^{\max} \\
  P_\mathrm{ref}^{\min} &< 0 < P_\mathrm{ref}^{\max} \\
  \Delta P^{\min} &< 0 < \Delta P^{\max} \\
  P_\mathrm{err}^{\min} &< 0 < P_\mathrm{err}^{\max} \\
  Q_\mathrm{ref}^{\min} &< Q_\mathrm{ref}^{\max} \\
  \Delta Q^{\min} &< 0 < \Delta Q^{\max} \\
  Q_\mathrm{err}^{\min} &< 0 < Q_\mathrm{err}^{\max} \\
  V_\mathrm{err}^{\min} &< 0 < V_\mathrm{err}^{\max} \\
  Q_\mathrm{vc}^{\min} &< 0 < Q_\mathrm{vc}^{\max} \\
  s_\mathrm{V} = 1 &\Rightarrow K_\mathrm{pvc} + K_\mathrm{ivc} > 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  \omega_0 &= 2\pi f^\mathrm{base}
\end{aligned}
```

## Model Ports

Name      | Port   | Init  | Description
----------|--------|-------|----------------------------------------------------------------------------
`bus`     | Bus    | Known | Terminal bus voltage
`p`       | Input  | Known | Branch active power; required
`q`       | Input  | Known | Branch reactive power; required
`freq`    | Input  | Known | Bus frequency
`vinv`    | Input  | Known | Terminal voltage magnitude of the inverter
`paux`    | Input  | Known | Auxiliary active-power signal
`qaux`    | Input  | Known | Auxiliary reactive-power signal
`vref`    | Input  | Known | Site voltage reference
`qref`    | Input  | Known | Site reactive-power reference
`pref`    | Input  | Known | Site active-power reference
`freqref` | Input  | Known | Site frequency reference
`vrefgfm` | Output | Known | Voltage reference of the grid-forming branch; required
`wrefgfm` | Output | Known | Frequency reference of the grid-forming branch, absolute per unit; required
`pcmdgfl` | Output | Known | Active-power command of the grid-following branch; required
`qcmdgfl` | Output | Known | Reactive-power command of the grid-following branch; required

## Model Variables

### Internal Variables

#### Differential

Symbol                             | Units  | Description                                         | Note
-----------------------------------|--------|-----------------------------------------------------|------------------------------------------------------------------
$V_\mathrm{GFM}^\mathrm{ref}$      | [p.u.] | Voltage reference of the grid-forming branch        | State 1 in Fig. 1; published through `vrefgfm`
$\omega_\mathrm{GFM}^\mathrm{ref}$ | [p.u.] | Frequency reference of the grid-forming branch      | State 2 in Fig. 1; absolute per unit; published through `wrefgfm`
$P_\mathrm{GFL}^\mathrm{cmd}$      | [p.u.] | Active-power command of the grid-following branch   | State 3 in Fig. 1; system base; published through `pcmdgfl`
$Q_\mathrm{GFL}^\mathrm{cmd}$      | [p.u.] | Reactive-power command of the grid-following branch | State 4 in Fig. 1; system base; published through `qcmdgfl`
$x_\mathrm{ip}$                    | [p.u.] | Active-power integrator                             | State 5 in Fig. 1; component base
$x_\mathrm{iq}$                    | [p.u.] | Reactive-power integrator                           | State 6 in Fig. 1; component base
$x_\mathrm{ivc}$                   | [p.u.] | Site voltage control integrator                     | State 7 in Fig. 1; component base
$x_\mathrm{pvc}$                   | [p.u.] | Site voltage control proportional path              | State 8 in Fig. 1; component base
$V_\mathrm{lag}$                   | [p.u.] | Delayed inverter voltage                            | State 9 in Fig. 1
$V_\mathrm{inv}^\mathrm{meas}$     | [p.u.] | Filtered inverter voltage                           | State 10 in Fig. 1
$V_\mathrm{site}^\mathrm{meas}$    | [p.u.] | Filtered site voltage                               | State 11 in Fig. 1
$f^\mathrm{meas}$                  | [p.u.] | Filtered frequency                                  | State 12 in Fig. 1
$P^\mathrm{meas}$                  | [p.u.] | Filtered site active power                          | State 13 in Fig. 1; component base
$Q^\mathrm{meas}$                  | [p.u.] | Filtered site reactive power                        | State 14 in Fig. 1; component base

#### Algebraic

Symbol              | Units  | Description                | Note
--------------------|--------|----------------------------|---------------
$P_\mathrm{target}$ | [p.u.] | Site active-power target   | Component base
$Q_\mathrm{target}$ | [p.u.] | Site reactive-power target | Component base

### External Variables

#### Differential

None.

#### Algebraic

Symbol                         | Units  | Description                                | Note
-------------------------------|--------|--------------------------------------------|--------------------------------------------------------
$V_r$                          | [p.u.] | Terminal voltage, real component           | Bus input
$V_i$                          | [p.u.] | Terminal voltage, imaginary component      | Bus input
$P$                            | [p.u.] | Branch active power                        | Signal port `p`; system base
$Q$                            | [p.u.] | Branch reactive power                      | Signal port `q`; system base
$f$                            | [p.u.] | Bus frequency                              | Signal port `freq`
$V_\mathrm{inv}$               | [p.u.] | Terminal voltage magnitude of the inverter | Signal port `vinv`; Required with $s_\mathrm{Vref} = 0$
$P^\mathrm{aux}$               | [p.u.] | Auxiliary active-power signal              | Signal port `paux`; system base
$Q^\mathrm{aux}$               | [p.u.] | Auxiliary reactive-power signal            | Signal port `qaux`; system base
$V_\mathrm{site}^\mathrm{ref}$ | [p.u.] | Site voltage reference                     | Signal port `vref`
$Q_\mathrm{site}^\mathrm{ref}$ | [p.u.] | Site reactive-power reference              | Signal port `qref`; system base
$P_\mathrm{site}^\mathrm{ref}$ | [p.u.] | Site active-power reference                | Signal port `pref`; system base
$f_\mathrm{site}^\mathrm{ref}$ | [p.u.] | Site frequency reference                   | Signal port `freqref`

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  s_f &= \text{above}(V_\mathrm{site}^\mathrm{meas};\, V_\mathrm{fth}) \\
  \Delta\omega &= s_f\omega_0(f_\mathrm{site}^\mathrm{ref} - f^\mathrm{meas}) \\
  P_\mathrm{droop} &= \text{clamp}\left(\dfrac{1}{\omega_0}\text{droop}\left(\text{deadband2}(\Delta\omega;\, \omega_0 D_{f\mathrm{L}}, \omega_0 D_{f\mathrm{H}}); D_\mathrm{dn}, D_\mathrm{up}\right);\, P_\mathrm{freq}^{\min}, P_\mathrm{freq}^{\max}\right) \\
  e_V &= s_\mathrm{V}\,\text{clamp}(V_\mathrm{site}^\mathrm{ref} - V_\mathrm{site}^\mathrm{meas};\, V_\mathrm{err}^{\min}, V_\mathrm{err}^{\max}) \\
  V_\mathrm{sel} &= s_\mathrm{Vref}V_\mathrm{GFM} + (1 - s_\mathrm{Vref})V_\mathrm{lag} \\
  S_\Sigma &= P_\mathrm{target}^2 + Q_\mathrm{target}^2
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_\mathrm{GFM}^\mathrm{ref} + \dfrac{1}{T_\mathrm{Vref}}\left[\text{clamp}(V_\mathrm{sel} + \Delta V;\, V_\mathrm{ref}^{\min}, V_\mathrm{ref}^{\max}) - V_\mathrm{GFM}^\mathrm{ref}\right] \\
  0 &= -\dot{\omega}_\mathrm{GFM}^\mathrm{ref} + \dfrac{1}{T_\mathrm{fref}}\left[\dfrac{1}{\omega_0}\text{clamp}(\omega_0 f_\mathrm{site}^\mathrm{ref} - \Delta\omega;\, \omega_0 F_\mathrm{ref}^{\min}, \omega_0 F_\mathrm{ref}^{\max}) - \omega_\mathrm{GFM}^\mathrm{ref}\right] \\
  0 &= -\dot{P}_\mathrm{GFL}^\mathrm{cmd} + \dfrac{1}{T_\mathrm{Plag}}\left[\dfrac{1}{k_\mathrm{base}}(P_\mathrm{target} + x_\mathrm{ip} + R_L S_\Sigma) - P_\mathrm{GFL}^\mathrm{cmd}\right] \\
  0 &= -\dot{Q}_\mathrm{GFL}^\mathrm{cmd} + \dfrac{1}{T_\mathrm{Qlag}}\left[\dfrac{1}{k_\mathrm{base}}(Q_\mathrm{target} + x_\mathrm{iq} + X_L S_\Sigma) - Q_\mathrm{GFL}^\mathrm{cmd}\right] \\
  0 &= -\dot{x}_\mathrm{ip} + \text{antiwindup}\left(x_\mathrm{ip}, K_\mathrm{ip}\,\text{clamp}(P_\mathrm{target} - P^\mathrm{meas};\, \Delta P^{\min}, \Delta P^{\max});\, P_\mathrm{err}^{\min}, P_\mathrm{err}^{\max}\right) \\
  0 &= -\dot{x}_\mathrm{iq} + \text{antiwindup}\left(x_\mathrm{iq}, K_\mathrm{iq}\,\text{clamp}(Q_\mathrm{target} - Q^\mathrm{meas};\, \Delta Q^{\min}, \Delta Q^{\max});\, Q_\mathrm{err}^{\min}, Q_\mathrm{err}^{\max}\right) \\
  0 &= -\dot{x}_\mathrm{ivc} + \text{antiwindup}(x_\mathrm{ivc}, K_\mathrm{ivc}e_V;\, Q_\mathrm{vc}^{\min}, Q_\mathrm{vc}^{\max}) \\
  0 &= -\dot{x}_\mathrm{pvc} + \text{antiwindup}\left(x_\mathrm{pvc}, \dfrac{1}{T_\mathrm{vc}}\left[K_\mathrm{pvc}\,\text{deadband2}(e_V;\, D_{V\mathrm{L}}, D_{V\mathrm{H}}) - x_\mathrm{pvc}\right];\, Q_\mathrm{vc}^{\min}, Q_\mathrm{vc}^{\max}\right) \\
  0 &= -\dot{V}_\mathrm{lag} + \dfrac{1}{T_\mathrm{Vlag}}(V_\mathrm{inv}^\mathrm{meas} - V_\mathrm{lag}) \\
  0 &= -\dot{V}_\mathrm{inv}^\mathrm{meas} + \dfrac{1}{T_\mathrm{Vmeas}}(V_\mathrm{inv} - V_\mathrm{inv}^\mathrm{meas}) \\
  0 &= -\dot{V}_\mathrm{site}^\mathrm{meas} + \dfrac{1}{T_\mathrm{Vmeas}}(E_C - V_\mathrm{site}^\mathrm{meas}) \\
  0 &= -\dot{f}^\mathrm{meas} + \dfrac{1}{\omega_0}\text{clamp}\left(\dfrac{\omega_0}{T_\mathrm{frq}}(f - f^\mathrm{meas});\, \omega_0 R_f^{\min}, \omega_0 R_f^{\max}\right) \\
  0 &= -\dot{P}^\mathrm{meas} + \dfrac{1}{T_\mathrm{Pmeas}}(k_\mathrm{base}P - P^\mathrm{meas}) \\
  0 &= -\dot{Q}^\mathrm{meas} + \dfrac{1}{T_\mathrm{Qmeas}}(k_\mathrm{base}Q - Q^\mathrm{meas})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -P_\mathrm{target} + \text{clamp}(P_\mathrm{droop} + k_\mathrm{base}P_\mathrm{site}^\mathrm{ref} + k_\mathrm{base}P^\mathrm{aux};\, P_\mathrm{ref}^{\min}, P_\mathrm{ref}^{\max}) \\
  0 &= -Q_\mathrm{target} + \text{clamp}\left(s_\mathrm{V}\,\text{clamp}(x_\mathrm{pvc} + x_\mathrm{ivc};\, Q_\mathrm{vc}^{\min}, Q_\mathrm{vc}^{\max}) + (1 - s_\mathrm{V})k_\mathrm{base}Q_\mathrm{site}^\mathrm{ref} + k_\mathrm{base}Q^\mathrm{aux};\, Q_\mathrm{ref}^{\min}, Q_\mathrm{ref}^{\max}\right)
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol                             | Units  | JSON      | Description                                                       | Default
-----------------------------------|--------|-----------|-------------------------------------------------------------------|--------
$V_\mathrm{GFM}^\mathrm{ref}$      | [p.u.] | `vrefgfm` | Voltage reference of the grid-forming branch                      |
$\omega_\mathrm{GFM}^\mathrm{ref}$ | [p.u.] | `wrefgfm` | Frequency reference of the grid-forming branch, absolute per unit |
$P_\mathrm{GFL}^\mathrm{cmd}$      | [p.u.] | `pcmdgfl` | Active-power command of the grid-following branch                 |
$Q_\mathrm{GFL}^\mathrm{cmd}$      | [p.u.] | `qcmdgfl` | Reactive-power command of the grid-following branch               |
$P$                                | [p.u.] | `p`       | Branch active power                                               | 0.0
$Q$                                | [p.u.] | `q`       | Branch reactive power                                             | 0.0
$f$                                | [p.u.] | `freq`    | Bus frequency                                                     | 1.0
$V_\mathrm{inv}$                   | [p.u.] | `vinv`    | Terminal voltage magnitude of the inverter                        | 0.0
$P^\mathrm{aux}$                   | [p.u.] | `paux`    | Auxiliary active-power signal                                     | 0.0
$Q^\mathrm{aux}$                   | [p.u.] | `qaux`    | Auxiliary reactive-power signal                                   | 0.0
$V_\mathrm{site}^\mathrm{ref}$     | [p.u.] | `vref`    | Site voltage reference                                            | 0.0
$Q_\mathrm{site}^\mathrm{ref}$     | [p.u.] | `qref`    | Site reactive-power reference                                     | 0.0
$P_\mathrm{site}^\mathrm{ref}$     | [p.u.] | `pref`    | Site active-power reference                                       | 0.0
$f_\mathrm{site}^\mathrm{ref}$     | [p.u.] | `freqref` | Site frequency reference                                          | 0.0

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
  V_\mathrm{site}^\mathrm{meas} &\leftarrow E_C \\
  V_\mathrm{inv}^\mathrm{meas} &\leftarrow V_\mathrm{inv} \\
  V_\mathrm{lag} &\leftarrow V_\mathrm{inv}^\mathrm{meas} \\
  P^\mathrm{meas} &\leftarrow k_\mathrm{base}P \\
  Q^\mathrm{meas} &\leftarrow k_\mathrm{base}Q \\
  e_V &\leftarrow s_\mathrm{V}\,\text{clamp}(V_\mathrm{site}^\mathrm{ref} - V_\mathrm{site}^\mathrm{meas};\, V_\mathrm{err}^{\min}, V_\mathrm{err}^{\max}) \\
  x_\mathrm{pvc} &\leftarrow \min\left(\max\left(K_\mathrm{pvc}\,\text{deadband2}(e_V;\, D_{V\mathrm{L}}, D_{V\mathrm{H}}), Q_\mathrm{vc}^{\min}\right), Q_\mathrm{vc}^{\max}\right) \\
  x_\mathrm{ivc} &\leftarrow \begin{cases} Q^\mathrm{meas} - k_\mathrm{base}Q^\mathrm{aux} - x_\mathrm{pvc} & s_\mathrm{V} = 1, K_\mathrm{ivc} > 0 \\ 0 & \text{otherwise} \end{cases} \\
  Q_\mathrm{target} &\leftarrow \text{clamp}\left(s_\mathrm{V}\,\text{clamp}(x_\mathrm{pvc} + x_\mathrm{ivc};\, Q_\mathrm{vc}^{\min}, Q_\mathrm{vc}^{\max}) + (1 - s_\mathrm{V})k_\mathrm{base}Q_\mathrm{site}^\mathrm{ref} + k_\mathrm{base}Q^\mathrm{aux};\, Q_\mathrm{ref}^{\min}, Q_\mathrm{ref}^{\max}\right) \\
  f^\mathrm{meas} &\leftarrow f - \dfrac{T_\mathrm{frq}}{\omega_0}0 \\
  s_f &\leftarrow \text{above}(V_\mathrm{site}^\mathrm{meas};\, V_\mathrm{fth}) \\
  \Delta\omega &\leftarrow s_f\omega_0(f_\mathrm{site}^\mathrm{ref} - f^\mathrm{meas}) \\
  P_\mathrm{droop} &\leftarrow \text{clamp}\left(\dfrac{1}{\omega_0}\text{droop}\left(\text{deadband2}(\Delta\omega;\, \omega_0 D_{f\mathrm{L}}, \omega_0 D_{f\mathrm{H}}); D_\mathrm{dn}, D_\mathrm{up}\right);\, P_\mathrm{freq}^{\min}, P_\mathrm{freq}^{\max}\right) \\
  P_\mathrm{target} &\leftarrow \text{clamp}(P_\mathrm{droop} + k_\mathrm{base}P_\mathrm{site}^\mathrm{ref} + k_\mathrm{base}P^\mathrm{aux};\, P_\mathrm{ref}^{\min}, P_\mathrm{ref}^{\max}) \\
  R_L &\leftarrow \begin{cases} R_\mathrm{loss} & R_\mathrm{loss} > 0 \\ \dfrac{k_\mathrm{base}P_\mathrm{GFL}^\mathrm{cmd} - P_\mathrm{target}}{P_\mathrm{target}^2 + Q_\mathrm{target}^2} & \text{otherwise} \end{cases} \\
  X_L &\leftarrow \begin{cases} X_\mathrm{loss} & X_\mathrm{loss} > 0 \\ \dfrac{k_\mathrm{base}Q_\mathrm{GFL}^\mathrm{cmd} - Q_\mathrm{target}}{P_\mathrm{target}^2 + Q_\mathrm{target}^2} & \text{otherwise} \end{cases} \\
  V_\mathrm{sel} &\leftarrow s_\mathrm{Vref}V_\mathrm{GFM} + (1 - s_\mathrm{Vref})V_\mathrm{lag} \\
  \Delta V &\leftarrow V_\mathrm{GFM}^\mathrm{ref} - V_\mathrm{sel} \\
  x_\mathrm{ip} &\leftarrow k_\mathrm{base}P_\mathrm{GFL}^\mathrm{cmd} - P_\mathrm{target} - R_L(P_\mathrm{target}^2 + Q_\mathrm{target}^2) \\
  x_\mathrm{iq} &\leftarrow k_\mathrm{base}Q_\mathrm{GFL}^\mathrm{cmd} - Q_\mathrm{target} - X_L(P_\mathrm{target}^2 + Q_\mathrm{target}^2)
\end{aligned}
```

A limited state starts within its limits.

## Monitors

Monitor   | Units  | Description                                         | Note
----------|--------|-----------------------------------------------------|--------------------------------------------
`vrefgfm` | [p.u.] | Voltage reference of the grid-forming branch        | $V_\mathrm{GFM}^\mathrm{ref}$
`wrefgfm` | [p.u.] | Frequency reference of the grid-forming branch      | $\omega_\mathrm{GFM}^\mathrm{ref}$
`pcmdgfl` | [p.u.] | Active-power command of the grid-following branch   | $P_\mathrm{GFL}^\mathrm{cmd}$ (system base)
`qcmdgfl` | [p.u.] | Reactive-power command of the grid-following branch | $Q_\mathrm{GFL}^\mathrm{cmd}$ (system base)
`ptarget` | [p.u.] | Site active-power target                            | $P_\mathrm{target}$ (component base)
`qtarget` | [p.u.] | Site reactive-power target                          | $Q_\mathrm{target}$ (component base)
`vsite`   | [p.u.] | Filtered site voltage                               | $V_\mathrm{site}^\mathrm{meas}$
`fmeas`   | [p.u.] | Filtered frequency                                  | $f^\mathrm{meas}$
