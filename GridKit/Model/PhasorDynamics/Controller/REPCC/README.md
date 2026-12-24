# REPCC

REPCC is the WECC renewable energy plant-control model REPC_C. It extends
[REPCA](../REPCA/README.md) with a power-factor control, auxiliary inputs,
limits and rate limits of the references and commands, and an active-power
feedforward.

## Notes

- `MSSFlag` and `Tfrz` must be 0: the switching of shunts and the delayed
  release of the frozen states need timers. The shunt parameters `Qdn1` to
  `TOUT` are omitted.
- `bus` is the regulated bus, and `ir`, `ii`, `p` and `q` are measured on the
  monitored branch, positive toward the grid. `MeasFlag` is omitted, because
  the measured branch terminal sets the sign. `MeasQFlag` is omitted with the
  shunt switching, the only user of the second branch.
- Fig. 1 scales the feedforward path by a flag `PUflag` that is not in the
  parameter list. The model takes the factor as 1.
- With `Freqflag` = 0 the active-power command keeps its initial value, and
  with `QVFlag` = 0 the reactive-power command does.
- The freeze and frequency-error thresholds act on the filtered voltage
  $V_\mathrm{reg}$.
- Each pure rate limiter tracks its input with the time constant
  $T_\mathrm{rl}$.
- With `freq` unattached the frequency stays at 1.0 p.u. `freq` and `freqref`
  are absolute per unit, and the frequency deadband and droop are evaluated in
  rad/s.
- The droop response [`droop`](../REPCA/README.md#appendix-a-droop) is defined
  in the REPCA README.
- An electrical control that takes a voltage reference from `qext` needs
  `MVABase` equal to the system base.

## Block Diagram

![REPCC plant control block diagram](../../../../../docs/Figures/PhasorDynamics/REPCC/diagram.png)

Figure 1: REPCC plant control model. Figure courtesy of the
[PowerWorld REPCC model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Plant%20Controller%20REPC_C.htm).

## Model Parameters

Symbol                   | Units     | JSON         | Description                                       | Typical Value | Note
-------------------------|-----------|--------------|---------------------------------------------------|---------------|----------------------------------------------
$s_\mathrm{PE}$          | [boolean] | `Pefd_Flag`  | Active-power feedback flag                        | `true`        | 0 off; 1 on
$s_\mathrm{FF}$          | [boolean] | `Ffwrd_Flag` | Active-power feedforward flag                     | `false`       | 0 off; 1 on
$M_\mathrm{ref}$         | [integer] | `RefFlag`    | Reactive-loop reference selector                  | 1             | 0 reactive power; 1 voltage; 2 power factor
$s_\mathrm{comp}$        | [boolean] | `VcompFlag`  | Voltage compensation selector                     | `true`        | 0 reactive droop; 1 line-drop compensation
$s_\mathrm{freq}$        | [boolean] | `Freqflag`   | Active-power loop flag                            | `false`       | 0 off; 1 on
$T_\mathrm{fltr}$        | [s]       | `Tfltr`      | Voltage and reactive-power filter time constant   | 0.05          |
$K_\mathrm{p}$           | [p.u.]    | `Kp`         | Reactive-loop proportional gain                   | 1.0           |
$K_\mathrm{i}$           | [p.u./s]  | `Ki`         | Reactive-loop integral gain                       | 0.5           |
$T_\mathrm{ft}$          | [s]       | `Tft`        | Reactive-command lead time constant               | 0.0           |
$T_\mathrm{fv}$          | [s]       | `Tfv`        | Reactive-command lag time constant                | 0.1           |
$V^\mathrm{frz}$         | [p.u.]    | `Vfrz`       | Voltage below which the control states are frozen | 0.7           |
$R_c$                    | [p.u.]    | `Rc`         | Line-drop compensation resistance                 | 0.0           |
$X_c$                    | [p.u.]    | `Xc`         | Line-drop compensation reactance                  | 0.0           |
$K_c$                    | [p.u.]    | `Kc`         | Reactive droop gain                               | 0.02          |
$e^{\max}$               | [p.u.]    | `emax`       | Maximum reactive-loop error                       | 0.1           |
$e^{\min}$               | [p.u.]    | `emin`       | Minimum reactive-loop error                       | -0.1          |
$D_\mathrm{bd}$          | [p.u.]    | `dbd`        | Reactive-loop deadband                            | 0.0           |
$Q_v^{\max}$             | [p.u.]    | `Qvmax`      | Maximum reactive-loop output                      | 0.436         | Component base
$Q_v^{\min}$             | [p.u.]    | `Qvmin`      | Minimum reactive-loop output                      | -0.436        | Component base
$K_\mathrm{pg}$          | [p.u.]    | `Kpg`        | Active-loop proportional gain                     | 0.1           |
$K_\mathrm{ig}$          | [p.u./s]  | `Kig`        | Active-loop integral gain                         | 0.05          |
$T_\mathrm{p}$           | [s]       | `Tp`         | Active-power filter time constant                 | 0.25          |
$D_\mathrm{bd1}^f$       | [p.u.]    | `fdbd1`      | Lower frequency deadband threshold                | -0.0006       | Not positive
$D_\mathrm{bd2}^f$       | [p.u.]    | `fdbd2`      | Upper frequency deadband threshold                | 0.0006        |
$e_P^{\max}$             | [p.u.]    | `femax`      | Maximum active-loop error                         | 99.0          |
$e_P^{\min}$             | [p.u.]    | `femin`      | Minimum active-loop error                         | -99.0         |
$P^{\max}$               | [p.u.]    | `Pmax`       | Maximum active-power command                      | 1.0           | Component base
$P^{\min}$               | [p.u.]    | `Pmin`       | Minimum active-power command                      | 0.0           | Component base
$T_\mathrm{lag}$         | [s]       | `Tlag`       | Active-power command lag time constant            | 0.1           |
$D_\mathrm{dn}$          | [p.u.]    | `Ddn`        | Droop gain above the reference frequency          | 20.0          |
$D_\mathrm{up}$          | [p.u.]    | `Dup`        | Droop gain below the reference frequency          | 0.0           |
$S^\mathrm{base}$        | [MVA]     | `MVABase`    | Component power base                              | 100.0         |
$V_\mathrm{ref}^{\max}$  | [p.u.]    | `Vrefmax`    | Maximum voltage reference                         | 1.1           |
$V_\mathrm{ref}^{\min}$  | [p.u.]    | `Vrefmin`    | Minimum voltage reference                         | 0.9           |
$Q_\mathrm{ref}^{\max}$  | [p.u.]    | `Qrefmax`    | Maximum reactive-power reference                  | 0.436         | Component base
$Q_\mathrm{ref}^{\min}$  | [p.u.]    | `Qrefmin`    | Minimum reactive-power reference                  | -0.436        | Component base
$R_\mathrm{Qref}^{\max}$ | [p.u./s]  | `dqrefmax`   | Maximum rate of the reactive-power reference      | 99.0          |
$R_\mathrm{Qref}^{\min}$ | [p.u./s]  | `dqrefmin`   | Minimum rate of the reactive-power reference      | -99.0         |
$R_\mathrm{Q}^{\max}$    | [p.u./s]  | `qvrmax`     | Maximum rate of the reactive-power command        | 99.0          |
$R_\mathrm{Q}^{\min}$    | [p.u./s]  | `qvrmin`     | Minimum rate of the reactive-power command        | -99.0         |
$R_\mathrm{Pref}^{\max}$ | [p.u./s]  | `dprmax`     | Maximum rate of the plant active-power reference  | 99.0          |
$R_\mathrm{Pref}^{\min}$ | [p.u./s]  | `dprmin`     | Minimum rate of the plant active-power reference  | -99.0         |
$\mathrm{pf}^{\max}$     | [p.u.]    | `pfmax`      | Smallest power factor at positive reactive power  | 0.9           |
$\mathrm{pf}^{\min}$     | [p.u.]    | `pfmin`      | Smallest power factor at negative reactive power  | 0.9           |
$R_\mathrm{P}^{\max}$    | [p.u./s]  | `Prmax`      | Maximum rate of the active-power command          | 99.0          |
$R_\mathrm{P}^{\min}$    | [p.u./s]  | `Prmin`      | Minimum rate of the active-power command          | -99.0         |
$P_\mathrm{PI}^{\max}$   | [p.u.]    | `PImax`      | Maximum active-loop output                        | 1.0           | Component base; used with $s_\mathrm{FF} = 1$
$P_\mathrm{PI}^{\min}$   | [p.u.]    | `PImin`      | Minimum active-loop output                        | -1.0          | Component base; used with $s_\mathrm{FF} = 1$
$T_\mathrm{c}$           | [s]       | `Tc`         | Reactive droop time constant                      | 0.05          |
$T_\mathrm{frz}$         | [s]       | `Tfrz`       | Release delay of the frozen states                | 0.0           | Must be 0
$T_\mathrm{frq}$         | [s]       | `Tfrq`       | Frequency filter time constant                    | 0.05          |
$\Delta f^{\max}$        | [p.u.]    | `dfmax`      | Maximum frequency error                           | 99.0          |
$\Delta f^{\min}$        | [p.u.]    | `dfmin`      | Minimum frequency error                           | -99.0         |
$M_\mathrm{MSS}$         | [integer] | `MSSFlag`    | Shunt switching flag                              | 0             | Must be 0
$s_\mathrm{QV}$          | [boolean] | `QVFlag`     | Reactive loop flag                                | `true`        | 0 constant command; 1 on
$V^\mathrm{freq}$        | [p.u.]    | `Vfreq`      | Voltage below which the frequency error is zero   | 0.3           |
$R_f^{\max}$             | [p.u./s]  | `frmax`      | Maximum rate of the measured frequency            | 99.0          |
$R_f^{\min}$             | [p.u./s]  | `frmin`      | Minimum rate of the measured frequency            | -99.0         |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{fltr}, T_\mathrm{fv}, T_\mathrm{p}, T_\mathrm{lag}, T_\mathrm{c}, T_\mathrm{frq}\} \\
  S^\mathrm{base} &> 0 \\
  K_\mathrm{p}, K_\mathrm{i}, T_\mathrm{ft}, V^\mathrm{frz}, D_\mathrm{bd}, K_\mathrm{pg}, K_\mathrm{ig}, D_\mathrm{bd2}^f, D_\mathrm{dn}, D_\mathrm{up}, V^\mathrm{freq} &\ge 0 \\
  s_\mathrm{PE}, s_\mathrm{FF}, s_\mathrm{comp}, s_\mathrm{freq}, s_\mathrm{QV} &\in \{0, 1\} \\
  M_\mathrm{ref} &\in \{0, 1, 2\} \\
  M_\mathrm{MSS} &= 0 \\
  T_\mathrm{frz} &= 0 \\
  s_\mathrm{PE} = 0 &\Rightarrow K_\mathrm{ig} = 0 < K_\mathrm{pg} \\
  s_\mathrm{FF} = 1 &\Rightarrow s_\mathrm{PE} = 1, K_\mathrm{ig} > 0 \\
  e^{\min} &< 0 < e^{\max} \\
  Q_v^{\min} &< Q_v^{\max} \\
  D_\mathrm{bd1}^f &\le 0 \\
  e_P^{\min} &< 0 < e_P^{\max} \\
  P^{\min} &< P^{\max} \\
  V_\mathrm{ref}^{\min} &< V_\mathrm{ref}^{\max} \\
  Q_\mathrm{ref}^{\min} &< Q_\mathrm{ref}^{\max} \\
  P_\mathrm{PI}^{\min} &< P_\mathrm{PI}^{\max} \\
  R_\mathrm{Qref}^{\min} &< 0 < R_\mathrm{Qref}^{\max} \\
  R_\mathrm{Q}^{\min} &< 0 < R_\mathrm{Q}^{\max} \\
  R_\mathrm{Pref}^{\min} &< 0 < R_\mathrm{Pref}^{\max} \\
  R_\mathrm{P}^{\min} &< 0 < R_\mathrm{P}^{\max} \\
  R_f^{\min} &< 0 < R_f^{\max} \\
  \Delta f^{\min} &< 0 < \Delta f^{\max} \\
  0 &< |\mathrm{pf}^{\max}|, |\mathrm{pf}^{\min}| \le 1, \quad r^{\min} < r^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  s_\mathrm{V} &= \begin{cases} 1 & M_\mathrm{ref} = 1 \\
  0 & \text{otherwise} \end{cases} \\
  s_\mathrm{Q} &= \begin{cases} 1 & M_\mathrm{ref} = 0 \\
  0 & \text{otherwise} \end{cases} \\
  s_\mathrm{PF} &= \begin{cases} 1 & M_\mathrm{ref} = 2 \\
  0 & \text{otherwise} \end{cases} \\
  T_\mathrm{rl} &= 0.01 \\
  r^{\max} &= \dfrac{\sqrt{1 - (\mathrm{pf}^{\max})^2}}{|\mathrm{pf}^{\max}|} \\
  r^{\min} &= -\dfrac{\sqrt{1 - (\mathrm{pf}^{\min})^2}}{|\mathrm{pf}^{\min}|} \\
  (L_\mathrm{PI}^{\min}, L_\mathrm{PI}^{\max}) &= \begin{cases} (P_\mathrm{PI}^{\min}, P_\mathrm{PI}^{\max}) & s_\mathrm{FF} = 1 \\
  (P^{\min}, P^{\max}) & s_\mathrm{FF} = 0 \end{cases} \\
  \omega_0 &= 2\pi f^\mathrm{base} \\
  (r_Q, k_Q) &= \begin{cases} \left(\dfrac{K_\mathrm{i}}{K_\mathrm{p}}, 0\right) & K_\mathrm{p} > 0 \\
  (0, K_\mathrm{i}) & K_\mathrm{p} = 0 \end{cases} \\
  (r_P, k_P) &= \begin{cases} \left(\dfrac{K_\mathrm{ig}}{K_\mathrm{pg}}, 0\right) & K_\mathrm{pg} > 0 \\
  (0, K_\mathrm{ig}) & K_\mathrm{pg} = 0 \end{cases}
\end{aligned}
```

## Model Ports

Name      | Port   | Init    | Description
----------|--------|---------|----------------------------------------------
`bus`     | Bus    | Known   | Terminal bus voltage
`ir`      | Input  | Known   | Branch current, real component; required
`ii`      | Input  | Known   | Branch current, imaginary component; required
`p`       | Input  | Known   | Branch active power; required
`q`       | Input  | Known   | Branch reactive power; required
`freq`    | Input  | Known   | Bus frequency
`vaux`    | Input  | Known   | Auxiliary voltage signal
`qaux`    | Input  | Known   | Auxiliary reactive-power signal
`paux`    | Input  | Known   | Auxiliary active-power signal
`vref`    | Input  | Unknown | Voltage reference
`qref`    | Input  | Unknown | Reactive-power reference
`qpratio` | Input  | Unknown | Ratio of reactive to active power
`pref`    | Input  | Unknown | Plant active-power reference
`freqref` | Input  | Unknown | Frequency reference
`qext`    | Output | Known   | Reactive-power command
`pext`    | Output | Known   | Active-power command

## Model Variables

### Internal Variables

#### Differential

Symbol                         | Units  | Description                               | Note
-------------------------------|--------|-------------------------------------------|-----------------------------------
$V^\mathrm{meas}$              | [p.u.] | Filtered compensated voltage              | State 1 in Fig. 1
$Q^\mathrm{meas}$              | [p.u.] | Filtered reactive power                   | State 2 in Fig. 1; component base
$x_Q^\mathrm{PI}$              | [p.u.] | Reactive-loop integrator                  | State 3 in Fig. 1; component base
$x_Q^\mathrm{lag}$             | [p.u.] | Reactive-command lead-lag state           | State 4 in Fig. 1; component base
$P^\mathrm{meas}$              | [p.u.] | Filtered active power                     | State 5 in Fig. 1; component base
$x_P^\mathrm{PI}$              | [p.u.] | Active-loop integrator                    | State 6 in Fig. 1; component base
$P^\mathrm{lag}$               | [p.u.] | Active-power command                      | State 7 in Fig. 1; component base
$Q_\mathrm{comp}$              | [p.u.] | Reactive droop voltage                    | State 8 in Fig. 1
$V_\mathrm{reg}$               | [p.u.] | Filtered regulated-bus voltage            | State 9 in Fig. 1
$f^\mathrm{meas}$              | [p.u.] | Filtered frequency                        | State 10 in Fig. 1
$P_\mathrm{plant}^\mathrm{rl}$ | [p.u.] | Rate-limited plant active-power reference | State 11 in Fig. 1; component base
$Q_\mathrm{ref}^\mathrm{rl}$   | [p.u.] | Rate-limited reactive-power reference     | State 12 in Fig. 1; component base
$Q^\mathrm{rl}$                | [p.u.] | Rate-limited reactive-power command       | State 13 in Fig. 1; component base

#### Algebraic

Symbol           | Units  | Description                  | Note
-----------------|--------|------------------------------|--------------------------------------
$Q^\mathrm{PI}$  | [p.u.] | Reactive-loop control output | Component base
$P^\mathrm{PI}$  | [p.u.] | Active-loop control output   | Component base
$Q^\mathrm{ext}$ | [p.u.] | Reactive-power command       | System base; published through `qext`
$P^\mathrm{ext}$ | [p.u.] | Active-power command         | System base; published through `pext`

### External Variables

#### Differential

None.

#### Algebraic

Symbol                          | Units  | Description                           | Note
--------------------------------|--------|---------------------------------------|-----------------------------------------------------------------
$V_r$                           | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$                           | [p.u.] | Terminal voltage, imaginary component | Bus input
$I_r$                           | [p.u.] | Branch current, real component        | Signal port `ir`; system base
$I_i$                           | [p.u.] | Branch current, imaginary component   | Signal port `ii`; system base
$P$                             | [p.u.] | Branch active power                   | Signal port `p`; system base
$Q$                             | [p.u.] | Branch reactive power                 | Signal port `q`; system base
$f$                             | [p.u.] | Bus frequency                         | Signal port `freq`
$V^\mathrm{aux}$                | [p.u.] | Auxiliary voltage signal              | Signal port `vaux`
$Q^\mathrm{aux}$                | [p.u.] | Auxiliary reactive-power signal       | Signal port `qaux`; system base
$P^\mathrm{aux}$                | [p.u.] | Auxiliary active-power signal         | Signal port `paux`; system base
$V^\mathrm{ref}$                | [p.u.] | Voltage reference                     | Signal port `vref`
$Q^\mathrm{ref}$                | [p.u.] | Reactive-power reference              | Signal port `qref`; system base
$\rho^\mathrm{ref}$             | [-]    | Ratio of reactive to active power     | Signal port `qpratio`; $\mathrm{QPRatio}_\mathrm{ref}$ in Fig. 1
$P_\mathrm{plant}^\mathrm{ref}$ | [p.u.] | Plant active-power reference          | Signal port `pref`; system base
$f^\mathrm{ref}$                | [p.u.] | Frequency reference                   | Signal port `freqref`

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V^\mathrm{ldc} &= \sqrt{(V_r - R_c k_\mathrm{base}I_r + X_c k_\mathrm{base}I_i)^2 + (V_i - R_c k_\mathrm{base}I_i - X_c k_\mathrm{base}I_r)^2} \\
  s_\mathrm{frz} &= \text{above}(V_\mathrm{reg};\, V^\mathrm{frz}) \\
  V^\mathrm{ctrl} &= s_\mathrm{comp}V^\mathrm{meas} + (1 - s_\mathrm{comp})(V_\mathrm{reg} + Q_\mathrm{comp}) \\
  e_Q &= s_\mathrm{V}\left[\text{clamp}(V^\mathrm{ref};\, V_\mathrm{ref}^{\min}, V_\mathrm{ref}^{\max}) + V^\mathrm{aux} - V^\mathrm{ctrl}\right] + s_\mathrm{Q}(Q_\mathrm{ref}^\mathrm{rl} + k_\mathrm{base}Q^\mathrm{aux} - Q^\mathrm{meas}) + s_\mathrm{PF}\left[\text{clamp}(\rho^\mathrm{ref};\, r^{\min}, r^{\max})|P^\mathrm{meas}| - Q^\mathrm{meas}\right] \\
  e_Q^\mathrm{lim} &= s_\mathrm{QV}\,\text{clamp}\left(\text{deadband2}(e_Q;\, -D_\mathrm{bd}, D_\mathrm{bd});\, e^{\min}, e^{\max}\right) \\
  Q^\mathrm{LL} &= \text{leadlag}(Q^\mathrm{PI}, x_Q^\mathrm{lag};\, T_\mathrm{ft}, T_\mathrm{fv}) \\
  e_f &= \text{above}(V_\mathrm{reg};\, V^\mathrm{freq})\,\text{clamp}\left(\text{deadband2}\left(\omega_0(f^\mathrm{ref} - f^\mathrm{meas});\, \omega_0 D_\mathrm{bd1}^f, \omega_0 D_\mathrm{bd2}^f\right);\, \omega_0\Delta f^{\min}, \omega_0\Delta f^{\max}\right) \\
  P_\Sigma &= P_\mathrm{plant}^\mathrm{rl} + k_\mathrm{base}P^\mathrm{aux} + \dfrac{1}{\omega_0}\text{droop}(e_f; D_\mathrm{dn}, D_\mathrm{up}) \\
  e_P^\mathrm{lim} &= s_\mathrm{freq}\,\text{clamp}(P_\Sigma - s_\mathrm{PE}P^\mathrm{meas};\, e_P^{\min}, e_P^{\max}) \\
  P^\mathrm{cmd} &= s_\mathrm{FF}\,\text{clamp}(P^\mathrm{PI} + P_\Sigma;\, P^{\min}, P^{\max}) + (1 - s_\mathrm{FF})P^\mathrm{PI}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}^\mathrm{meas} + \dfrac{1}{T_\mathrm{fltr}}(V^\mathrm{ldc} - V^\mathrm{meas}) \\
  0 &= -\dot{Q}^\mathrm{meas} + \dfrac{1}{T_\mathrm{fltr}}(k_\mathrm{base}Q - Q^\mathrm{meas}) \\
  0 &= -\dot{x}_Q^\mathrm{PI} + s_\mathrm{frz}\left(r_Q\left[Q^\mathrm{PI} - \text{clamp}(x_Q^\mathrm{PI};\, Q_v^{\min}, Q_v^{\max})\right] + k_Q\,\text{antiwindup}(x_Q^\mathrm{PI}, e_Q^\mathrm{lim};\, Q_v^{\min}, Q_v^{\max})\right) \\
  0 &= -\dot{x}_Q^\mathrm{lag} + \dfrac{1}{T_\mathrm{fv}}s_\mathrm{frz}(Q^\mathrm{PI} - x_Q^\mathrm{lag}) \\
  0 &= -\dot{P}^\mathrm{meas} + \dfrac{1}{T_\mathrm{p}}(k_\mathrm{base}P - P^\mathrm{meas}) \\
  0 &= -\dot{x}_P^\mathrm{PI} + s_\mathrm{frz}\left(r_P\left[P^\mathrm{PI} - \text{clamp}(x_P^\mathrm{PI};\, L_\mathrm{PI}^{\min}, L_\mathrm{PI}^{\max})\right] + k_P\,\text{antiwindup}(x_P^\mathrm{PI}, e_P^\mathrm{lim};\, L_\mathrm{PI}^{\min}, L_\mathrm{PI}^{\max})\right) \\
  0 &= -\dot{P}^\mathrm{lag} + s_\mathrm{freq}s_\mathrm{frz}\,\text{clamp}\left(\dfrac{1}{T_\mathrm{lag}}(P^\mathrm{cmd} - P^\mathrm{lag});\, R_\mathrm{P}^{\min}, R_\mathrm{P}^{\max}\right) \\
  0 &= -\dot{Q}_\mathrm{comp} + \dfrac{1}{T_\mathrm{c}}(K_c k_\mathrm{base}Q - Q_\mathrm{comp}) \\
  0 &= -\dot{V}_\mathrm{reg} + \dfrac{1}{T_\mathrm{fltr}}(E_C - V_\mathrm{reg}) \\
  0 &= -\dot{f}^\mathrm{meas} + \dfrac{1}{\omega_0}\text{clamp}\left(\dfrac{\omega_0}{T_\mathrm{frq}}(f - f^\mathrm{meas});\, \omega_0 R_f^{\min}, \omega_0 R_f^{\max}\right) \\
  0 &= -\dot{P}_\mathrm{plant}^\mathrm{rl} + \text{clamp}\left(\dfrac{1}{T_\mathrm{rl}}(k_\mathrm{base}P_\mathrm{plant}^\mathrm{ref} - P_\mathrm{plant}^\mathrm{rl});\, R_\mathrm{Pref}^{\min}, R_\mathrm{Pref}^{\max}\right) \\
  0 &= -\dot{Q}_\mathrm{ref}^\mathrm{rl} + \text{clamp}\left(\dfrac{1}{T_\mathrm{rl}}\left[\text{clamp}(k_\mathrm{base}Q^\mathrm{ref};\, Q_\mathrm{ref}^{\min}, Q_\mathrm{ref}^{\max}) - Q_\mathrm{ref}^\mathrm{rl}\right];\, R_\mathrm{Qref}^{\min}, R_\mathrm{Qref}^{\max}\right) \\
  0 &= -\dot{Q}^\mathrm{rl} + s_\mathrm{QV}\,\text{clamp}\left(\dfrac{1}{T_\mathrm{rl}}(Q^\mathrm{LL} - Q^\mathrm{rl});\, R_\mathrm{Q}^{\min}, R_\mathrm{Q}^{\max}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -Q^\mathrm{PI} + \text{clamp}(K_\mathrm{p}e_Q^\mathrm{lim} + x_Q^\mathrm{PI};\, Q_v^{\min}, Q_v^{\max}) \\
  0 &= -P^\mathrm{PI} + \text{clamp}(K_\mathrm{pg}e_P^\mathrm{lim} + x_P^\mathrm{PI};\, L_\mathrm{PI}^{\min}, L_\mathrm{PI}^{\max}) \\
  0 &= -k_\mathrm{base} Q^\mathrm{ext} + Q^\mathrm{rl} \\
  0 &= -k_\mathrm{base} P^\mathrm{ext} + P^\mathrm{lag}
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  V_r, V_i &\leftarrow \text{terminal bus voltage} \\
  Q^\mathrm{ext} &\leftarrow \text{reactive-power command} \\
  P^\mathrm{ext} &\leftarrow \text{active-power command} \\
  I_r &\leftarrow \text{branch current, real component} \\
  I_i &\leftarrow \text{branch current, imaginary component} \\
  P &\leftarrow \text{branch active power} \\
  Q &\leftarrow \text{branch reactive power} \\
  f &\leftarrow \text{bus frequency or 1.0} \\
  V^\mathrm{aux} &\leftarrow \text{auxiliary voltage signal or 0} \\
  Q^\mathrm{aux} &\leftarrow \text{auxiliary reactive-power signal or 0} \\
  P^\mathrm{aux} &\leftarrow \text{auxiliary active-power signal or 0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  Q^\mathrm{rl} &\leftarrow k_\mathrm{base}Q^\mathrm{ext} \\
  P^\mathrm{lag} &\leftarrow k_\mathrm{base}P^\mathrm{ext} \\
  V^\mathrm{ldc} &\leftarrow \sqrt{(V_r - R_c k_\mathrm{base}I_r + X_c k_\mathrm{base}I_i)^2 + (V_i - R_c k_\mathrm{base}I_i - X_c k_\mathrm{base}I_r)^2} \\
  V^\mathrm{meas} &\leftarrow V^\mathrm{ldc} \\
  V_\mathrm{reg} &\leftarrow E_C \\
  Q_\mathrm{comp} &\leftarrow K_c k_\mathrm{base}Q \\
  Q^\mathrm{meas} &\leftarrow k_\mathrm{base}Q \\
  P^\mathrm{meas} &\leftarrow k_\mathrm{base}P \\
  f^\mathrm{meas} &\leftarrow f - \dfrac{T_\mathrm{frq}}{\omega_0}\text{clamp}^{-1}(0;\, \omega_0 R_f^{\min}, \omega_0 R_f^{\max}) \\
  V^\mathrm{ctrl} &\leftarrow s_\mathrm{comp}V^\mathrm{meas} + (1 - s_\mathrm{comp})(V_\mathrm{reg} + Q_\mathrm{comp}) \\
  Q^\mathrm{LL} &\leftarrow Q^\mathrm{rl} + T_\mathrm{rl}\,\text{clamp}^{-1}(0;\, R_\mathrm{Q}^{\min}, R_\mathrm{Q}^{\max}) \\
  x_Q^\mathrm{PI} &\leftarrow \begin{cases} \text{clamp}^{-1}(Q^\mathrm{LL};\, Q_v^{\min}, Q_v^{\max}) & s_\mathrm{QV} = 1 \\ \text{clamp}(Q^\mathrm{LL};\, Q_v^{\min}, Q_v^{\max}) & s_\mathrm{QV} = 0 \end{cases} \\
  Q^\mathrm{PI} &\leftarrow \text{clamp}(x_Q^\mathrm{PI};\, Q_v^{\min}, Q_v^{\max}) \\
  x_Q^\mathrm{lag} &\leftarrow Q^\mathrm{PI} \\
  e_Q &\leftarrow \text{deadband2}^{-1}\left(\text{clamp}^{-1}(0;\, e^{\min}, e^{\max});\, -D_\mathrm{bd}, D_\mathrm{bd}\right) \\
  V^\mathrm{set} &\leftarrow V^\mathrm{ctrl} + e_Q - V^\mathrm{aux} \\
  Q^\mathrm{set} &\leftarrow Q^\mathrm{meas} + e_Q - k_\mathrm{base}Q^\mathrm{aux} + T_\mathrm{rl}\,\text{clamp}^{-1}(0;\, R_\mathrm{Qref}^{\min}, R_\mathrm{Qref}^{\max}) \\
  Q_\mathrm{ref}^\mathrm{rl} &\leftarrow \begin{cases} Q^\mathrm{set} & s_\mathrm{Q}s_\mathrm{QV} = 1 \\ \text{clamp}(Q^\mathrm{set};\, Q_\mathrm{ref}^{\min}, Q_\mathrm{ref}^{\max}) & \text{otherwise} \end{cases} - T_\mathrm{rl}\,\text{clamp}^{-1}(0;\, R_\mathrm{Qref}^{\min}, R_\mathrm{Qref}^{\max}) \\
  \rho^\mathrm{set} &\leftarrow \dfrac{Q^\mathrm{meas} + e_Q}{|P^\mathrm{meas}|} \\
  e_P &\leftarrow \text{clamp}^{-1}(0;\, e_P^{\min}, e_P^{\max}) \\
  P^\mathrm{cmd} &\leftarrow P^\mathrm{lag} + T_\mathrm{lag}\,\text{clamp}^{-1}(0;\, R_\mathrm{P}^{\min}, R_\mathrm{P}^{\max}) \\
  P_\mathrm{set}^\mathrm{PI} &\leftarrow \begin{cases} \text{clamp}^{-1}(P^\mathrm{cmd};\, P^{\min}, P^{\max}) - P^\mathrm{meas} - e_P & s_\mathrm{FF} = 1 \\ P^\mathrm{cmd} & s_\mathrm{FF} = 0 \end{cases} \\
  x_P^\mathrm{PI} &\leftarrow \begin{cases} \text{clamp}(P^\mathrm{meas};\, L_\mathrm{PI}^{\min}, L_\mathrm{PI}^{\max}) & s_\mathrm{freq} = 0 \\ 0 & s_\mathrm{PE} = 0 \\ \text{clamp}^{-1}(P_\mathrm{set}^\mathrm{PI};\, L_\mathrm{PI}^{\min}, L_\mathrm{PI}^{\max}) & \text{otherwise} \end{cases} \\
  P_\Sigma &\leftarrow \begin{cases} \text{clamp}^{-1}\left(\dfrac{1}{K_\mathrm{pg}}\text{clamp}^{-1}(P_\mathrm{set}^\mathrm{PI};\, L_\mathrm{PI}^{\min}, L_\mathrm{PI}^{\max});\, e_P^{\min}, e_P^{\max}\right) & s_\mathrm{freq} = 1, s_\mathrm{PE} = 0 \\ P^\mathrm{meas} + e_P & \text{otherwise} \end{cases} \\
  P^\mathrm{PI} &\leftarrow \text{clamp}(K_\mathrm{pg}e_P^\mathrm{lim} + x_P^\mathrm{PI};\, L_\mathrm{PI}^{\min}, L_\mathrm{PI}^{\max}) \\
  P_\mathrm{plant}^\mathrm{rl} &\leftarrow P_\Sigma - k_\mathrm{base}P^\mathrm{aux} \\
  \Delta f &\leftarrow \dfrac{1}{\omega_0}\text{deadband2}^{-1}\left(\text{clamp}^{-1}(0;\, \omega_0\Delta f^{\min}, \omega_0\Delta f^{\max});\, \omega_0 D_\mathrm{bd1}^f, \omega_0 D_\mathrm{bd2}^f\right)
\end{aligned}
```

Initialization rejects $Q^\mathrm{LL}$ outside $(Q_v^{\min}, Q_v^{\max})$ and a
reference outside its limits with $s_\mathrm{QV} = 1$, zero $P$ with
$s_\mathrm{PF}s_\mathrm{QV} = 1$, and $P^\mathrm{cmd}$ outside $(P^{\min},
P^{\max})$, $P_\mathrm{set}^\mathrm{PI}$ outside $(L_\mathrm{PI}^{\min},
L_\mathrm{PI}^{\max})$ or an active-loop error outside $(e_P^{\min},
e_P^{\max})$ with $s_\mathrm{freq} = 1$.

### Output Initialization

```math
\begin{aligned}
  V^\mathrm{ref} &\leftarrow \begin{cases} \text{clamp}^{-1}(V^\mathrm{set};\, V_\mathrm{ref}^{\min}, V_\mathrm{ref}^{\max}) & s_\mathrm{V}s_\mathrm{QV} = 1 \\ V^\mathrm{ctrl} & \text{otherwise} \end{cases} \\
  Q^\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}\begin{cases} \text{clamp}^{-1}(Q^\mathrm{set};\, Q_\mathrm{ref}^{\min}, Q_\mathrm{ref}^{\max}) & s_\mathrm{Q}s_\mathrm{QV} = 1 \\ Q^\mathrm{set} & \text{otherwise} \end{cases} \\
  \rho^\mathrm{ref} &\leftarrow \begin{cases} \text{clamp}^{-1}(\rho^\mathrm{set};\, r^{\min}, r^{\max}) & s_\mathrm{PF}s_\mathrm{QV} = 1 \\ \rho^\mathrm{set} & \text{otherwise} \end{cases} \\
  P_\mathrm{plant}^\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}\left[P_\mathrm{plant}^\mathrm{rl} + T_\mathrm{rl}\,\text{clamp}^{-1}(0;\, R_\mathrm{Pref}^{\min}, R_\mathrm{Pref}^{\max})\right] \\
  f^\mathrm{ref} &\leftarrow f^\mathrm{meas} + \Delta f
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor | Units  | Description                    | Note
--------|--------|--------------------------------|-----------------------------------
`qext`  | [p.u.] | Reactive-power command         | $Q^\mathrm{ext}$ (system base)
`pext`  | [p.u.] | Active-power command           | $P^\mathrm{ext}$ (system base)
`vmeas` | [p.u.] | Filtered compensated voltage   | $V^\mathrm{meas}$
`vreg`  | [p.u.] | Filtered regulated-bus voltage | $V_\mathrm{reg}$
`qmeas` | [p.u.] | Filtered reactive power        | $Q^\mathrm{meas}$ (component base)
`pmeas` | [p.u.] | Filtered active power          | $P^\mathrm{meas}$ (component base)
`fmeas` | [p.u.] | Filtered frequency             | $f^\mathrm{meas}$
