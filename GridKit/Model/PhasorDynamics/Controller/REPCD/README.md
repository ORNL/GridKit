# REPCD

REPCD is the WECC renewable energy plant-control model REPC_D. It extends
[REPCC](../REPCC/README.md) with separate limited commands for up to six
devices and a high voltage at which the control freezes.

## Notes

- The model drives 6 devices of the 50 of REPC_D.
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
- `qo1` and `po1` connect to `qext` and `pref` of the electrical control of the
  first device. The rating `MVABase1` is that of the device. An unused device
  has a zero rating and unassigned outputs.
- Negative `Kw` of all devices declare that they take voltage references.
  $Q^\mathrm{ext}$ and every $Q_{\mathrm{o},k}$ are then voltages without a
  power-base conversion.
- PowerWorld takes the sum of the device ratings for a zero `MVABase`; the
  model needs the value.
- The shares of the devices do not change when a device trips.

## Block Diagram

![REPCD plant control block diagram](../../../../../docs/Figures/PhasorDynamics/REPCD/diagram.png)

Figure 1: REPCD plant control model. Figure courtesy of the
[PowerWorld REPCD model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Bus%20REPC_D.htm).

## Model Parameters

Symbol                   | Units     | JSON         | Description                                       | Typical Value | Note
-------------------------|-----------|--------------|---------------------------------------------------|---------------|-----------------------------------------------
$s_\mathrm{comp}$        | [boolean] | `VcompFlag`  | Voltage compensation selector                     | `true`        | 0 reactive droop; 1 line-drop compensation
$M_\mathrm{ref}$         | [integer] | `RefFlag`    | Reactive-loop reference selector                  | 1             | 0 reactive power; 1 voltage; 2 power factor
$s_\mathrm{freq}$        | [boolean] | `Freqflag`   | Active-power loop flag                            | `false`       | 0 off; 1 on
$s_\mathrm{PE}$          | [boolean] | `Pefd_Flag`  | Active-power feedback flag                        | `true`        | 0 off; 1 on
$s_\mathrm{FF}$          | [boolean] | `Ffwrd_Flag` | Active-power feedforward flag                     | `false`       | 0 off; 1 on
$M_\mathrm{MSS}$         | [integer] | `MSSFlag`    | Shunt switching flag                              | 0             | Must be 0
$s_\mathrm{QV}$          | [boolean] | `QVFlag`     | Reactive loop flag                                | `true`        | 0 constant command; 1 on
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
$D_\mathrm{bd1}$         | [p.u.]    | `dbd1`       | Lower reactive-loop deadband threshold            | 0.0           | Not positive
$D_\mathrm{bd2}$         | [p.u.]    | `dbd2`       | Upper reactive-loop deadband threshold            | 0.0           |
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
$V^\mathrm{freq}$        | [p.u.]    | `Vfreq`      | Voltage below which the frequency error is zero   | 0.3           |
$\Delta f^{\max}$        | [p.u.]    | `dfmax`      | Maximum frequency error                           | 99.0          |
$\Delta f^{\min}$        | [p.u.]    | `dfmin`      | Minimum frequency error                           | -99.0         |
$S^\mathrm{base}$        | [MVA]     | `MVABase`    | Component power base                              | 100.0         |
$R_f^{\max}$             | [p.u./s]  | `frmax`      | Maximum rate of the measured frequency            | 99.0          |
$R_f^{\min}$             | [p.u./s]  | `frmin`      | Minimum rate of the measured frequency            | -99.0         |
$V^\mathrm{frzh}$        | [p.u.]    | `Vfrzhigh`   | Voltage above which the control states are frozen | 1.3           |
$S_{1}$                  | [MVA]     | `MVABase1`   | Power base of device 1                            | 100.0         | 0 without a device
$K_{\mathrm{z},1}$       | [p.u.]    | `Kz1`        | Active-command weight of device 1                 | 1.0           |
$T_{\mathrm{z},1}$       | [s]       | `Tz1`        | Active-command lag time constant of device 1      | 0.05          |
$P_{1}^{\max}$           | [p.u.]    | `Pmax1`      | Maximum active-power command of device 1          | 1.0           | Device base
$P_{1}^{\min}$           | [p.u.]    | `Pmin1`      | Minimum active-power command of device 1          | 0.0           | Device base
$K_{\mathrm{w},1}$       | [p.u.]    | `Kw1`        | Reactive-command weight of device 1               | 1.0           | Negative for a device with a voltage reference
$T_{\mathrm{w},1}$       | [s]       | `Tw1`        | Reactive-command lag time constant of device 1    | 0.05          |
$Q_{1}^{\max}$           | [p.u.]    | `Qmax1`      | Maximum reactive-power command of device 1        | 0.436         | Device base
$Q_{1}^{\min}$           | [p.u.]    | `Qmin1`      | Minimum reactive-power command of device 1        | -0.436        | Device base
$S_{2}$                  | [MVA]     | `MVABase2`   | Power base of device 2                            | 0.0           | 0 without a device
$K_{\mathrm{z},2}$       | [p.u.]    | `Kz2`        | Active-command weight of device 2                 | 0.0           |
$T_{\mathrm{z},2}$       | [s]       | `Tz2`        | Active-command lag time constant of device 2      | 0.05          |
$P_{2}^{\max}$           | [p.u.]    | `Pmax2`      | Maximum active-power command of device 2          | 1.0           | Device base
$P_{2}^{\min}$           | [p.u.]    | `Pmin2`      | Minimum active-power command of device 2          | 0.0           | Device base
$K_{\mathrm{w},2}$       | [p.u.]    | `Kw2`        | Reactive-command weight of device 2               | 0.0           | Negative for a device with a voltage reference
$T_{\mathrm{w},2}$       | [s]       | `Tw2`        | Reactive-command lag time constant of device 2    | 0.05          |
$Q_{2}^{\max}$           | [p.u.]    | `Qmax2`      | Maximum reactive-power command of device 2        | 0.436         | Device base
$Q_{2}^{\min}$           | [p.u.]    | `Qmin2`      | Minimum reactive-power command of device 2        | -0.436        | Device base
$S_{3}$                  | [MVA]     | `MVABase3`   | Power base of device 3                            | 0.0           | 0 without a device
$K_{\mathrm{z},3}$       | [p.u.]    | `Kz3`        | Active-command weight of device 3                 | 0.0           |
$T_{\mathrm{z},3}$       | [s]       | `Tz3`        | Active-command lag time constant of device 3      | 0.05          |
$P_{3}^{\max}$           | [p.u.]    | `Pmax3`      | Maximum active-power command of device 3          | 1.0           | Device base
$P_{3}^{\min}$           | [p.u.]    | `Pmin3`      | Minimum active-power command of device 3          | 0.0           | Device base
$K_{\mathrm{w},3}$       | [p.u.]    | `Kw3`        | Reactive-command weight of device 3               | 0.0           | Negative for a device with a voltage reference
$T_{\mathrm{w},3}$       | [s]       | `Tw3`        | Reactive-command lag time constant of device 3    | 0.05          |
$Q_{3}^{\max}$           | [p.u.]    | `Qmax3`      | Maximum reactive-power command of device 3        | 0.436         | Device base
$Q_{3}^{\min}$           | [p.u.]    | `Qmin3`      | Minimum reactive-power command of device 3        | -0.436        | Device base
$S_{4}$                  | [MVA]     | `MVABase4`   | Power base of device 4                            | 0.0           | 0 without a device
$K_{\mathrm{z},4}$       | [p.u.]    | `Kz4`        | Active-command weight of device 4                 | 0.0           |
$T_{\mathrm{z},4}$       | [s]       | `Tz4`        | Active-command lag time constant of device 4      | 0.05          |
$P_{4}^{\max}$           | [p.u.]    | `Pmax4`      | Maximum active-power command of device 4          | 1.0           | Device base
$P_{4}^{\min}$           | [p.u.]    | `Pmin4`      | Minimum active-power command of device 4          | 0.0           | Device base
$K_{\mathrm{w},4}$       | [p.u.]    | `Kw4`        | Reactive-command weight of device 4               | 0.0           | Negative for a device with a voltage reference
$T_{\mathrm{w},4}$       | [s]       | `Tw4`        | Reactive-command lag time constant of device 4    | 0.05          |
$Q_{4}^{\max}$           | [p.u.]    | `Qmax4`      | Maximum reactive-power command of device 4        | 0.436         | Device base
$Q_{4}^{\min}$           | [p.u.]    | `Qmin4`      | Minimum reactive-power command of device 4        | -0.436        | Device base
$S_{5}$                  | [MVA]     | `MVABase5`   | Power base of device 5                            | 0.0           | 0 without a device
$K_{\mathrm{z},5}$       | [p.u.]    | `Kz5`        | Active-command weight of device 5                 | 0.0           |
$T_{\mathrm{z},5}$       | [s]       | `Tz5`        | Active-command lag time constant of device 5      | 0.05          |
$P_{5}^{\max}$           | [p.u.]    | `Pmax5`      | Maximum active-power command of device 5          | 1.0           | Device base
$P_{5}^{\min}$           | [p.u.]    | `Pmin5`      | Minimum active-power command of device 5          | 0.0           | Device base
$K_{\mathrm{w},5}$       | [p.u.]    | `Kw5`        | Reactive-command weight of device 5               | 0.0           | Negative for a device with a voltage reference
$T_{\mathrm{w},5}$       | [s]       | `Tw5`        | Reactive-command lag time constant of device 5    | 0.05          |
$Q_{5}^{\max}$           | [p.u.]    | `Qmax5`      | Maximum reactive-power command of device 5        | 0.436         | Device base
$Q_{5}^{\min}$           | [p.u.]    | `Qmin5`      | Minimum reactive-power command of device 5        | -0.436        | Device base
$S_{6}$                  | [MVA]     | `MVABase6`   | Power base of device 6                            | 0.0           | 0 without a device
$K_{\mathrm{z},6}$       | [p.u.]    | `Kz6`        | Active-command weight of device 6                 | 0.0           |
$T_{\mathrm{z},6}$       | [s]       | `Tz6`        | Active-command lag time constant of device 6      | 0.05          |
$P_{6}^{\max}$           | [p.u.]    | `Pmax6`      | Maximum active-power command of device 6          | 1.0           | Device base
$P_{6}^{\min}$           | [p.u.]    | `Pmin6`      | Minimum active-power command of device 6          | 0.0           | Device base
$K_{\mathrm{w},6}$       | [p.u.]    | `Kw6`        | Reactive-command weight of device 6               | 0.0           | Negative for a device with a voltage reference
$T_{\mathrm{w},6}$       | [s]       | `Tw6`        | Reactive-command lag time constant of device 6    | 0.05          |
$Q_{6}^{\max}$           | [p.u.]    | `Qmax6`      | Maximum reactive-power command of device 6        | 0.436         | Device base
$Q_{6}^{\min}$           | [p.u.]    | `Qmin6`      | Minimum reactive-power command of device 6        | -0.436        | Device base

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{fltr}, T_\mathrm{fv}, T_\mathrm{p}, T_\mathrm{lag}, T_\mathrm{c}, T_\mathrm{frq}, T_{\mathrm{z},1}, T_{\mathrm{w},1}, T_{\mathrm{z},2}, T_{\mathrm{w},2}, T_{\mathrm{z},3}, T_{\mathrm{w},3}, T_{\mathrm{z},4}, T_{\mathrm{w},4}, T_{\mathrm{z},5}, T_{\mathrm{w},5}, T_{\mathrm{z},6}, T_{\mathrm{w},6}\} \\
  S^\mathrm{base} &> 0 \\
  K_\mathrm{p}, K_\mathrm{i}, T_\mathrm{ft}, V^\mathrm{frz}, D_\mathrm{bd2}, K_\mathrm{pg}, K_\mathrm{ig}, D_\mathrm{bd2}^f, D_\mathrm{dn}, D_\mathrm{up}, V^\mathrm{freq}, S_{1}, K_{\mathrm{z},1}, S_{2}, K_{\mathrm{z},2}, S_{3}, K_{\mathrm{z},3}, S_{4}, K_{\mathrm{z},4}, S_{5}, K_{\mathrm{z},5}, S_{6}, K_{\mathrm{z},6} &\ge 0 \\
  s_\mathrm{comp}, s_\mathrm{freq}, s_\mathrm{PE}, s_\mathrm{FF}, s_\mathrm{QV} &\in \{0, 1\} \\
  M_\mathrm{ref} &\in \{0, 1, 2\} \\
  M_\mathrm{MSS} &= 0 \\
  T_\mathrm{frz} &= 0 \\
  s_\mathrm{PE} = 0 &\Rightarrow K_\mathrm{ig} = 0 < K_\mathrm{pg} \\
  s_\mathrm{FF} = 1 &\Rightarrow s_\mathrm{PE} = 1, K_\mathrm{ig} > 0 \\
  e^{\min} &< 0 < e^{\max} \\
  D_\mathrm{bd1} &\le 0 \\
  V^\mathrm{frz} &< V^\mathrm{frzh} \\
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
  0 &< |\mathrm{pf}^{\max}|, |\mathrm{pf}^{\min}| \le 1, \quad r^{\min} < r^{\max} \\
  S_k = 0 &\Rightarrow K_{\mathrm{w},k} = K_{\mathrm{z},k} = 0 \\
  K_{\mathrm{w},k} &\ge 0 \quad \text{for all } k, \text{ or } K_{\mathrm{w},k} < 0 \quad \text{for all } S_k > 0 \\
  s_\mathrm{QV} = 1 &\Rightarrow \sum_k |K_{\mathrm{w},k}| > 0 \\
  s_\mathrm{freq} = 1 &\Rightarrow \sum_k K_{\mathrm{z},k} > 0 \\
  Q_k^{\min} &\le Q_k^{\max}, \quad P_k^{\min} \le P_k^{\max}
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
  (0, K_\mathrm{ig}) & K_\mathrm{pg} = 0 \end{cases} \\
  s_\mathrm{volt} &= \begin{cases} 1 & \sum_k K_{\mathrm{w},k} < 0 \\
  0 & \text{otherwise} \end{cases} \\
  w_{\mathrm{Q},k} &= \begin{cases} \dfrac{K_{\mathrm{w},k}S_k}{\sum_j K_{\mathrm{w},j}S_j} & s_\mathrm{volt} = 0 \\
  1 & s_\mathrm{volt} = 1, S_k > 0 \\
  0 & s_\mathrm{volt} = 1, S_k = 0 \end{cases} \\
  w_{\mathrm{P},k} &= \dfrac{K_{\mathrm{z},k}S_k}{\sum_j K_{\mathrm{z},j}S_j} \\
  (L_{\mathrm{Q},k}^{\min}, L_{\mathrm{Q},k}^{\max}) &= \begin{cases} \dfrac{S_k}{S^\mathrm{sys}}(Q_k^{\min}, Q_k^{\max}) & s_\mathrm{volt} = 0 \\
  (-1000, 1000) & s_\mathrm{volt} = 1 \end{cases} \\
  (L_{\mathrm{P},k}^{\min}, L_{\mathrm{P},k}^{\max}) &= \dfrac{S_k}{S^\mathrm{sys}}(P_k^{\min}, P_k^{\max}) \\
  C_\mathrm{Q} &= \begin{cases} \dfrac{1}{k_\mathrm{base}} & s_\mathrm{volt} = 0 \\
  1 & s_\mathrm{volt} = 1 \end{cases}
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
`qref1`   | Input  | Unknown | Reactive-command reference of device 1
`qref2`   | Input  | Unknown | Reactive-command reference of device 2
`qref3`   | Input  | Unknown | Reactive-command reference of device 3
`qref4`   | Input  | Unknown | Reactive-command reference of device 4
`qref5`   | Input  | Unknown | Reactive-command reference of device 5
`qref6`   | Input  | Unknown | Reactive-command reference of device 6
`pref1`   | Input  | Unknown | Active-command reference of device 1
`pref2`   | Input  | Unknown | Active-command reference of device 2
`pref3`   | Input  | Unknown | Active-command reference of device 3
`pref4`   | Input  | Unknown | Active-command reference of device 4
`pref5`   | Input  | Unknown | Active-command reference of device 5
`pref6`   | Input  | Unknown | Active-command reference of device 6
`qo1`     | Output | Known   | Reactive-power command of device 1
`qo2`     | Output | Known   | Reactive-power command of device 2
`qo3`     | Output | Known   | Reactive-power command of device 3
`qo4`     | Output | Known   | Reactive-power command of device 4
`qo5`     | Output | Known   | Reactive-power command of device 5
`qo6`     | Output | Known   | Reactive-power command of device 6
`po1`     | Output | Known   | Active-power command of device 1
`po2`     | Output | Known   | Active-power command of device 2
`po3`     | Output | Known   | Active-power command of device 3
`po4`     | Output | Known   | Active-power command of device 4
`po5`     | Output | Known   | Active-power command of device 5
`po6`     | Output | Known   | Active-power command of device 6

## Model Variables

### Internal Variables

#### Differential

Symbol                         | Units  | Description                               | Note
-------------------------------|--------|-------------------------------------------|-------------------------------------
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
$Q_{\mathrm{o},1}$             | [p.u.] | Reactive-power command of device 1        | System base; published through `qo1`
$Q_{\mathrm{o},2}$             | [p.u.] | Reactive-power command of device 2        | System base; published through `qo2`
$Q_{\mathrm{o},3}$             | [p.u.] | Reactive-power command of device 3        | System base; published through `qo3`
$Q_{\mathrm{o},4}$             | [p.u.] | Reactive-power command of device 4        | System base; published through `qo4`
$Q_{\mathrm{o},5}$             | [p.u.] | Reactive-power command of device 5        | System base; published through `qo5`
$Q_{\mathrm{o},6}$             | [p.u.] | Reactive-power command of device 6        | System base; published through `qo6`
$P_{\mathrm{o},1}$             | [p.u.] | Active-power command of device 1          | System base; published through `po1`
$P_{\mathrm{o},2}$             | [p.u.] | Active-power command of device 2          | System base; published through `po2`
$P_{\mathrm{o},3}$             | [p.u.] | Active-power command of device 3          | System base; published through `po3`
$P_{\mathrm{o},4}$             | [p.u.] | Active-power command of device 4          | System base; published through `po4`
$P_{\mathrm{o},5}$             | [p.u.] | Active-power command of device 5          | System base; published through `po5`
$P_{\mathrm{o},6}$             | [p.u.] | Active-power command of device 6          | System base; published through `po6`

#### Algebraic

Symbol           | Units  | Description                  | Note
-----------------|--------|------------------------------|------------------------------------------------
$Q^\mathrm{PI}$  | [p.u.] | Reactive-loop control output | Component base
$P^\mathrm{PI}$  | [p.u.] | Active-loop control output   | Component base
$Q^\mathrm{ext}$ | [p.u.] | Plant reactive-power command | System base; voltage with $s_\mathrm{volt} = 1$
$P^\mathrm{ext}$ | [p.u.] | Plant active-power command   | System base

### External Variables

#### Differential

None.

#### Algebraic

Symbol                          | Units  | Description                            | Note
--------------------------------|--------|----------------------------------------|-----------------------------------------------------------------
$V_r$                           | [p.u.] | Terminal voltage, real component       | Bus input
$V_i$                           | [p.u.] | Terminal voltage, imaginary component  | Bus input
$I_r$                           | [p.u.] | Branch current, real component         | Signal port `ir`; system base
$I_i$                           | [p.u.] | Branch current, imaginary component    | Signal port `ii`; system base
$P$                             | [p.u.] | Branch active power                    | Signal port `p`; system base
$Q$                             | [p.u.] | Branch reactive power                  | Signal port `q`; system base
$f$                             | [p.u.] | Bus frequency                          | Signal port `freq`
$V^\mathrm{aux}$                | [p.u.] | Auxiliary voltage signal               | Signal port `vaux`
$Q^\mathrm{aux}$                | [p.u.] | Auxiliary reactive-power signal        | Signal port `qaux`; system base
$P^\mathrm{aux}$                | [p.u.] | Auxiliary active-power signal          | Signal port `paux`; system base
$V^\mathrm{ref}$                | [p.u.] | Voltage reference                      | Signal port `vref`
$Q^\mathrm{ref}$                | [p.u.] | Reactive-power reference               | Signal port `qref`; system base
$\rho^\mathrm{ref}$             | [-]    | Ratio of reactive to active power      | Signal port `qpratio`; $\mathrm{QPRatio}_\mathrm{ref}$ in Fig. 1
$P_\mathrm{plant}^\mathrm{ref}$ | [p.u.] | Plant active-power reference           | Signal port `pref`; system base
$f^\mathrm{ref}$                | [p.u.] | Frequency reference                    | Signal port `freqref`
$Q_{\mathrm{ref},1}$            | [p.u.] | Reactive-command reference of device 1 | Signal port `qref1`; System base
$Q_{\mathrm{ref},2}$            | [p.u.] | Reactive-command reference of device 2 | Signal port `qref2`; System base
$Q_{\mathrm{ref},3}$            | [p.u.] | Reactive-command reference of device 3 | Signal port `qref3`; System base
$Q_{\mathrm{ref},4}$            | [p.u.] | Reactive-command reference of device 4 | Signal port `qref4`; System base
$Q_{\mathrm{ref},5}$            | [p.u.] | Reactive-command reference of device 5 | Signal port `qref5`; System base
$Q_{\mathrm{ref},6}$            | [p.u.] | Reactive-command reference of device 6 | Signal port `qref6`; System base
$P_{\mathrm{ref},1}$            | [p.u.] | Active-command reference of device 1   | Signal port `pref1`; System base
$P_{\mathrm{ref},2}$            | [p.u.] | Active-command reference of device 2   | Signal port `pref2`; System base
$P_{\mathrm{ref},3}$            | [p.u.] | Active-command reference of device 3   | Signal port `pref3`; System base
$P_{\mathrm{ref},4}$            | [p.u.] | Active-command reference of device 4   | Signal port `pref4`; System base
$P_{\mathrm{ref},5}$            | [p.u.] | Active-command reference of device 5   | Signal port `pref5`; System base
$P_{\mathrm{ref},6}$            | [p.u.] | Active-command reference of device 6   | Signal port `pref6`; System base

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`inside`](../../../../CommonMath.md#inside), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V^\mathrm{ldc} &= \sqrt{(V_r - R_c k_\mathrm{base}I_r + X_c k_\mathrm{base}I_i)^2 + (V_i - R_c k_\mathrm{base}I_i - X_c k_\mathrm{base}I_r)^2} \\
  s_\mathrm{frz} &= \text{inside}(V_\mathrm{reg};\, V^\mathrm{frz}, V^\mathrm{frzh}) \\
  V^\mathrm{ctrl} &= s_\mathrm{comp}V^\mathrm{meas} + (1 - s_\mathrm{comp})(V_\mathrm{reg} + Q_\mathrm{comp}) \\
  e_Q &= s_\mathrm{V}\left[\text{clamp}(V^\mathrm{ref};\, V_\mathrm{ref}^{\min}, V_\mathrm{ref}^{\max}) + V^\mathrm{aux} - V^\mathrm{ctrl}\right] + s_\mathrm{Q}(Q_\mathrm{ref}^\mathrm{rl} + k_\mathrm{base}Q^\mathrm{aux} - Q^\mathrm{meas}) + s_\mathrm{PF}\left[\text{clamp}(\rho^\mathrm{ref};\, r^{\min}, r^{\max})|P^\mathrm{meas}| - Q^\mathrm{meas}\right] \\
  e_Q^\mathrm{lim} &= s_\mathrm{QV}\,\text{clamp}\left(\text{deadband2}(e_Q;\, D_\mathrm{bd1}, D_\mathrm{bd2});\, e^{\min}, e^{\max}\right) \\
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
  0 &= -\dot{Q}^\mathrm{rl} + s_\mathrm{QV}\,\text{clamp}\left(\dfrac{1}{T_\mathrm{rl}}(Q^\mathrm{LL} - Q^\mathrm{rl});\, R_\mathrm{Q}^{\min}, R_\mathrm{Q}^{\max}\right) \\
  0 &= -\dot{Q}_{\mathrm{o},1} + \text{antiwindup}\left(Q_{\mathrm{o},1}, \dfrac{1}{T_{\mathrm{w},1}}\left[Q_{\mathrm{ref},1} + w_{\mathrm{Q},1}(Q^\mathrm{ext} - Q_\mathrm{ref0}) - Q_{\mathrm{o},1}\right];\, L_{\mathrm{Q},1}^{\min}, L_{\mathrm{Q},1}^{\max}\right) \\
  0 &= -\dot{Q}_{\mathrm{o},2} + \text{antiwindup}\left(Q_{\mathrm{o},2}, \dfrac{1}{T_{\mathrm{w},2}}\left[Q_{\mathrm{ref},2} + w_{\mathrm{Q},2}(Q^\mathrm{ext} - Q_\mathrm{ref0}) - Q_{\mathrm{o},2}\right];\, L_{\mathrm{Q},2}^{\min}, L_{\mathrm{Q},2}^{\max}\right) \\
  0 &= -\dot{Q}_{\mathrm{o},3} + \text{antiwindup}\left(Q_{\mathrm{o},3}, \dfrac{1}{T_{\mathrm{w},3}}\left[Q_{\mathrm{ref},3} + w_{\mathrm{Q},3}(Q^\mathrm{ext} - Q_\mathrm{ref0}) - Q_{\mathrm{o},3}\right];\, L_{\mathrm{Q},3}^{\min}, L_{\mathrm{Q},3}^{\max}\right) \\
  0 &= -\dot{Q}_{\mathrm{o},4} + \text{antiwindup}\left(Q_{\mathrm{o},4}, \dfrac{1}{T_{\mathrm{w},4}}\left[Q_{\mathrm{ref},4} + w_{\mathrm{Q},4}(Q^\mathrm{ext} - Q_\mathrm{ref0}) - Q_{\mathrm{o},4}\right];\, L_{\mathrm{Q},4}^{\min}, L_{\mathrm{Q},4}^{\max}\right) \\
  0 &= -\dot{Q}_{\mathrm{o},5} + \text{antiwindup}\left(Q_{\mathrm{o},5}, \dfrac{1}{T_{\mathrm{w},5}}\left[Q_{\mathrm{ref},5} + w_{\mathrm{Q},5}(Q^\mathrm{ext} - Q_\mathrm{ref0}) - Q_{\mathrm{o},5}\right];\, L_{\mathrm{Q},5}^{\min}, L_{\mathrm{Q},5}^{\max}\right) \\
  0 &= -\dot{Q}_{\mathrm{o},6} + \text{antiwindup}\left(Q_{\mathrm{o},6}, \dfrac{1}{T_{\mathrm{w},6}}\left[Q_{\mathrm{ref},6} + w_{\mathrm{Q},6}(Q^\mathrm{ext} - Q_\mathrm{ref0}) - Q_{\mathrm{o},6}\right];\, L_{\mathrm{Q},6}^{\min}, L_{\mathrm{Q},6}^{\max}\right) \\
  0 &= -\dot{P}_{\mathrm{o},1} + \text{antiwindup}\left(P_{\mathrm{o},1}, \dfrac{1}{T_{\mathrm{z},1}}\left[P_{\mathrm{ref},1} + w_{\mathrm{P},1}(P^\mathrm{ext} - P_\mathrm{ref0}) - P_{\mathrm{o},1}\right];\, L_{\mathrm{P},1}^{\min}, L_{\mathrm{P},1}^{\max}\right) \\
  0 &= -\dot{P}_{\mathrm{o},2} + \text{antiwindup}\left(P_{\mathrm{o},2}, \dfrac{1}{T_{\mathrm{z},2}}\left[P_{\mathrm{ref},2} + w_{\mathrm{P},2}(P^\mathrm{ext} - P_\mathrm{ref0}) - P_{\mathrm{o},2}\right];\, L_{\mathrm{P},2}^{\min}, L_{\mathrm{P},2}^{\max}\right) \\
  0 &= -\dot{P}_{\mathrm{o},3} + \text{antiwindup}\left(P_{\mathrm{o},3}, \dfrac{1}{T_{\mathrm{z},3}}\left[P_{\mathrm{ref},3} + w_{\mathrm{P},3}(P^\mathrm{ext} - P_\mathrm{ref0}) - P_{\mathrm{o},3}\right];\, L_{\mathrm{P},3}^{\min}, L_{\mathrm{P},3}^{\max}\right) \\
  0 &= -\dot{P}_{\mathrm{o},4} + \text{antiwindup}\left(P_{\mathrm{o},4}, \dfrac{1}{T_{\mathrm{z},4}}\left[P_{\mathrm{ref},4} + w_{\mathrm{P},4}(P^\mathrm{ext} - P_\mathrm{ref0}) - P_{\mathrm{o},4}\right];\, L_{\mathrm{P},4}^{\min}, L_{\mathrm{P},4}^{\max}\right) \\
  0 &= -\dot{P}_{\mathrm{o},5} + \text{antiwindup}\left(P_{\mathrm{o},5}, \dfrac{1}{T_{\mathrm{z},5}}\left[P_{\mathrm{ref},5} + w_{\mathrm{P},5}(P^\mathrm{ext} - P_\mathrm{ref0}) - P_{\mathrm{o},5}\right];\, L_{\mathrm{P},5}^{\min}, L_{\mathrm{P},5}^{\max}\right) \\
  0 &= -\dot{P}_{\mathrm{o},6} + \text{antiwindup}\left(P_{\mathrm{o},6}, \dfrac{1}{T_{\mathrm{z},6}}\left[P_{\mathrm{ref},6} + w_{\mathrm{P},6}(P^\mathrm{ext} - P_\mathrm{ref0}) - P_{\mathrm{o},6}\right];\, L_{\mathrm{P},6}^{\min}, L_{\mathrm{P},6}^{\max}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -Q^\mathrm{PI} + \text{clamp}(K_\mathrm{p}e_Q^\mathrm{lim} + x_Q^\mathrm{PI};\, Q_v^{\min}, Q_v^{\max}) \\
  0 &= -P^\mathrm{PI} + \text{clamp}(K_\mathrm{pg}e_P^\mathrm{lim} + x_P^\mathrm{PI};\, L_\mathrm{PI}^{\min}, L_\mathrm{PI}^{\max}) \\
  0 &= -Q^\mathrm{ext} + C_\mathrm{Q}Q^\mathrm{rl} \\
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
  Q_{\mathrm{o},1} &\leftarrow \text{reactive-power command of device 1} \\
  Q_{\mathrm{o},2} &\leftarrow \text{reactive-power command of device 2} \\
  Q_{\mathrm{o},3} &\leftarrow \text{reactive-power command of device 3} \\
  Q_{\mathrm{o},4} &\leftarrow \text{reactive-power command of device 4} \\
  Q_{\mathrm{o},5} &\leftarrow \text{reactive-power command of device 5} \\
  Q_{\mathrm{o},6} &\leftarrow \text{reactive-power command of device 6} \\
  P_{\mathrm{o},1} &\leftarrow \text{active-power command of device 1} \\
  P_{\mathrm{o},2} &\leftarrow \text{active-power command of device 2} \\
  P_{\mathrm{o},3} &\leftarrow \text{active-power command of device 3} \\
  P_{\mathrm{o},4} &\leftarrow \text{active-power command of device 4} \\
  P_{\mathrm{o},5} &\leftarrow \text{active-power command of device 5} \\
  P_{\mathrm{o},6} &\leftarrow \text{active-power command of device 6} \\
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
  Q^\mathrm{ext} &\leftarrow \begin{cases} \sum_k Q_{\mathrm{o},k} & s_\mathrm{volt} = 0 \\ \dfrac{\sum_k Q_{\mathrm{o},k}}{\sum_k w_{\mathrm{Q},k}} & s_\mathrm{volt} = 1 \end{cases} \\
  P^\mathrm{ext} &\leftarrow \sum_k P_{\mathrm{o},k} \\
  Q_\mathrm{ref0}, P_\mathrm{ref0} &\leftarrow Q^\mathrm{ext}, P^\mathrm{ext} \\
  Q^\mathrm{rl} &\leftarrow \dfrac{Q^\mathrm{ext}}{C_\mathrm{Q}} \\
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
  e_Q &\leftarrow \text{deadband2}^{-1}\left(\text{clamp}^{-1}(0;\, e^{\min}, e^{\max});\, D_\mathrm{bd1}, D_\mathrm{bd2}\right) \\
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
e_P^{\max})$ with $s_\mathrm{freq} = 1$, and a device command outside the
limits of the device.

### Output Initialization

```math
\begin{aligned}
  V^\mathrm{ref} &\leftarrow \begin{cases} \text{clamp}^{-1}(V^\mathrm{set};\, V_\mathrm{ref}^{\min}, V_\mathrm{ref}^{\max}) & s_\mathrm{V}s_\mathrm{QV} = 1 \\ V^\mathrm{ctrl} & \text{otherwise} \end{cases} \\
  Q^\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}\begin{cases} \text{clamp}^{-1}(Q^\mathrm{set};\, Q_\mathrm{ref}^{\min}, Q_\mathrm{ref}^{\max}) & s_\mathrm{Q}s_\mathrm{QV} = 1 \\ Q^\mathrm{set} & \text{otherwise} \end{cases} \\
  \rho^\mathrm{ref} &\leftarrow \begin{cases} \text{clamp}^{-1}(\rho^\mathrm{set};\, r^{\min}, r^{\max}) & s_\mathrm{PF}s_\mathrm{QV} = 1 \\ \rho^\mathrm{set} & \text{otherwise} \end{cases} \\
  P_\mathrm{plant}^\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}\left[P_\mathrm{plant}^\mathrm{rl} + T_\mathrm{rl}\,\text{clamp}^{-1}(0;\, R_\mathrm{Pref}^{\min}, R_\mathrm{Pref}^{\max})\right] \\
  f^\mathrm{ref} &\leftarrow f^\mathrm{meas} + \Delta f \\
  Q_{\mathrm{ref},1} &\leftarrow Q_{\mathrm{o},1} \\
  Q_{\mathrm{ref},2} &\leftarrow Q_{\mathrm{o},2} \\
  Q_{\mathrm{ref},3} &\leftarrow Q_{\mathrm{o},3} \\
  Q_{\mathrm{ref},4} &\leftarrow Q_{\mathrm{o},4} \\
  Q_{\mathrm{ref},5} &\leftarrow Q_{\mathrm{o},5} \\
  Q_{\mathrm{ref},6} &\leftarrow Q_{\mathrm{o},6} \\
  P_{\mathrm{ref},1} &\leftarrow P_{\mathrm{o},1} \\
  P_{\mathrm{ref},2} &\leftarrow P_{\mathrm{o},2} \\
  P_{\mathrm{ref},3} &\leftarrow P_{\mathrm{o},3} \\
  P_{\mathrm{ref},4} &\leftarrow P_{\mathrm{o},4} \\
  P_{\mathrm{ref},5} &\leftarrow P_{\mathrm{o},5} \\
  P_{\mathrm{ref},6} &\leftarrow P_{\mathrm{o},6}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor | Units  | Description                        | Note
--------|--------|------------------------------------|-------------------------------------------------------------------
`qext`  | [p.u.] | Plant reactive-power command       | $Q^\mathrm{ext}$ (system base; voltage with $s_\mathrm{volt} = 1$)
`pext`  | [p.u.] | Plant active-power command         | $P^\mathrm{ext}$ (system base)
`vmeas` | [p.u.] | Filtered compensated voltage       | $V^\mathrm{meas}$
`vreg`  | [p.u.] | Filtered regulated-bus voltage     | $V_\mathrm{reg}$
`qmeas` | [p.u.] | Filtered reactive power            | $Q^\mathrm{meas}$ (component base)
`pmeas` | [p.u.] | Filtered active power              | $P^\mathrm{meas}$ (component base)
`fmeas` | [p.u.] | Filtered frequency                 | $f^\mathrm{meas}$
`qo1`   | [p.u.] | Reactive-power command of device 1 | $Q_{\mathrm{o},1}$ (system base)
`qo2`   | [p.u.] | Reactive-power command of device 2 | $Q_{\mathrm{o},2}$ (system base)
`qo3`   | [p.u.] | Reactive-power command of device 3 | $Q_{\mathrm{o},3}$ (system base)
`qo4`   | [p.u.] | Reactive-power command of device 4 | $Q_{\mathrm{o},4}$ (system base)
`qo5`   | [p.u.] | Reactive-power command of device 5 | $Q_{\mathrm{o},5}$ (system base)
`qo6`   | [p.u.] | Reactive-power command of device 6 | $Q_{\mathrm{o},6}$ (system base)
`po1`   | [p.u.] | Active-power command of device 1   | $P_{\mathrm{o},1}$ (system base)
`po2`   | [p.u.] | Active-power command of device 2   | $P_{\mathrm{o},2}$ (system base)
`po3`   | [p.u.] | Active-power command of device 3   | $P_{\mathrm{o},3}$ (system base)
`po4`   | [p.u.] | Active-power command of device 4   | $P_{\mathrm{o},4}$ (system base)
`po5`   | [p.u.] | Active-power command of device 5   | $P_{\mathrm{o},5}$ (system base)
`po6`   | [p.u.] | Active-power command of device 6   | $P_{\mathrm{o},6}$ (system base)
