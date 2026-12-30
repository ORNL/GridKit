# REPCE

REPCE is the WECC renewable energy plant-control model REPC_E. It extends
[REPCD](../REPCD/README.md) with a secondary frequency response, two more
reactive-power control modes, a reactive-power feedforward, and a loss estimate.

## Notes

- The model drives 6 devices. `qo1` and `po1` connect to `qext` and `pref` of
  the electrical control of the first device. An unused device has a zero rating
  and unassigned outputs.
- `MSSFlag` and `Tfrz` must be 0: the switching of shunts and the delayed
  release of the control states need timers. The shunt parameters `Qdn1` to
  `TOUT` are omitted.
- `bus` is the regulated bus, and `ir`, `ii`, `p` and `q` are measured on the
  monitored branch, positive toward the grid.
- With `Freqflag` = 0 the active-power loop stays on without the frequency
  response, unlike REPCD. With `QVFlag` = 0 the reactive command keeps its
  initial value.
- REPC_E clears `Qffwrd_flag`, `Rloss` and `Xloss` in the modes that do not
  allow them, and takes the sum of the device ratings for a zero `MVABase`. The
  model rejects such values.
- The base-load flag of a device is not read. Set its `Pmax` and `Pmin` to the
  initial power instead.
- `freq` and `freqref` are absolute per unit. The frequency deadbands and droops
  are evaluated in rad/s with the [`droop`](../REPCA/README.md#appendix-a-droop)
  of the REPCA README.

## Block Diagram

![REPCE plant control block diagram](../../../../../docs/Figures/PhasorDynamics/REPCE/diagram.png)

Figure 1: REPCE plant control model. Figure courtesy of the
[WECC REPC_E model specification](https://www.wecc.org/sites/default/files/documents/progress_report/2026/Memo_RES_Proposed_New_REPC_E_PPC_Model_061226_Clean.pdf).

## Model Parameters

Symbol                   | Units     | JSON          | Description                                        | Typical Value | Note
-------------------------|-----------|---------------|----------------------------------------------------|---------------|--------------------------------------------------------------------------
$s_\mathrm{comp}$        | [boolean] | `VcompFlag`   | Voltage compensation selector                      | `true`        | 0 reactive droop; 1 line-drop compensation
$M_\mathrm{ref}$         | [integer] | `RefFlag`     | Reactive-loop reference selector                   | 1             | 0 reactive power; 1 voltage; 2 power factor; 3 voltage droop; 4 double PI
$s_\mathrm{freq}$        | [boolean] | `Freqflag`    | Frequency response flag                            | `false`       | 0 off; 1 on
$s_\mathrm{sfr}$         | [boolean] | `SFRflag`     | Secondary frequency response flag                  | `false`       | 0 off; 1 on
$s_\mathrm{PE}$          | [boolean] | `Pefd_Flag`   | Active-power feedback flag                         | `true`        | 0 off; 1 on
$s_\mathrm{FF}$          | [boolean] | `Ffwrd_Flag`  | Active-power feedforward flag                      | `false`       | 0 off; 1 on
$s_\mathrm{fb}$          | [boolean] | `Pfdbk_Flag`  | Active power of the power-factor control           | `false`       | 0 branch power; 1 active-power setpoint
$M_\mathrm{MSS}$         | [integer] | `MSSFlag`     | Shunt switching flag                               | 0             | Must be 0
$s_\mathrm{QV}$          | [boolean] | `QVFlag`      | Reactive loop flag                                 | `true`        | 0 constant command; 1 on
$s_\mathrm{volt}$        | [boolean] | `QVCntrlMode` | Reactive command mode                              | `false`       | 0 reactive power; 1 voltage
$s_\mathrm{pf}$          | [boolean] | `PFlimFlag`   | Reactive setpoint limit selector                   | `false`       | 0 `Qmaxpom`, `Qminpom`; 1 from `pfmax`, `pfmin`
$s_\mathrm{QF}$          | [boolean] | `Qffwrd_flag` | Reactive-power feedforward flag                    | `false`       | 0 off; 1 on
$T_\mathrm{fltr}$        | [s]       | `Tfltr`       | Voltage filter time constant                       | 0.05          |
$T_\mathrm{q}$           | [s]       | `Tq`          | Reactive-power filter time constant                | 0.05          |
$K_\mathrm{pq}$          | [p.u.]    | `Kpq`         | Reactive-loop proportional gain                    | 1.0           | `RefFlag` other than 1
$K_\mathrm{iq}$          | [p.u./s]  | `Kiq`         | Reactive-loop integral gain                        | 0.5           | `RefFlag` other than 1
$K_\mathrm{pv}$          | [p.u.]    | `Kpv`         | Reactive-loop proportional gain                    | 1.0           | `RefFlag` = 1
$K_\mathrm{iv}$          | [p.u./s]  | `Kiv`         | Reactive-loop integral gain                        | 0.5           | `RefFlag` = 1
$K_\mathrm{dqdv}$        | [p.u.]    | `Kdqdv`       | Voltage droop gain                                 | 10.0          | Component base
$D_\mathrm{bd}^{qv}$     | [p.u.]    | `Dbdqv`       | Voltage droop deadband                             | 0.0           | Symmetrical
$K_\mathrm{pqv}$         | [p.u.]    | `Kpqv`        | Proportional gain of the voltage PI                | 1.0           | `RefFlag` = 4
$K_\mathrm{iqv}$         | [p.u./s]  | `Kiqv`        | Integral gain of the voltage PI                    | 0.5           | `RefFlag` = 4
$e_{QV}^{\max}$          | [p.u.]    | `Eqvmax`      | Maximum error of the voltage PI                    | 1.0           |
$e_{QV}^{\min}$          | [p.u.]    | `Eqvmin`      | Minimum error of the voltage PI                    | -1.0          |
$T_\mathrm{qv}$          | [s]       | `Tqv`         | Lag time constant of the voltage PI                | 0.05          |
$T_\mathrm{fv}$          | [s]       | `Tfv`         | Reactive-command lag time constant                 | 0.1           |
$V^\mathrm{frz}$         | [p.u.]    | `Vfrz`        | Voltage below which the control states freeze      | 0.7           |
$R_c$                    | [p.u.]    | `Rc`          | Line-drop compensation resistance                  | 0.0           |
$X_c$                    | [p.u.]    | `Xc`          | Line-drop compensation reactance                   | 0.0           |
$K_c$                    | [p.u.]    | `Kc`          | Reactive droop gain                                | 0.02          |
$D_\mathrm{bd1}^v$       | [p.u.]    | `dbd1v`       | Lower voltage deadband threshold                   | 0.0           | Not positive
$D_\mathrm{bd2}^v$       | [p.u.]    | `dbd2v`       | Upper voltage deadband threshold                   | 0.0           |
$e_V^{\max}$             | [p.u.]    | `Vemax`       | Maximum voltage error                              | 1.0           |
$e_V^{\min}$             | [p.u.]    | `Vemin`       | Minimum voltage error                              | -1.0          |
$D_\mathrm{bd1}^q$       | [p.u.]    | `dbd1q`       | Lower reactive-power deadband threshold            | 0.0           | Not positive
$D_\mathrm{bd2}^q$       | [p.u.]    | `dbd2q`       | Upper reactive-power deadband threshold            | 0.0           |
$e_Q^{\max}$             | [p.u.]    | `Qemax`       | Maximum reactive-power error                       | 1.0           |
$e_Q^{\min}$             | [p.u.]    | `Qemin`       | Minimum reactive-power error                       | -1.0          |
$Q_\mathrm{pom}^{\max}$  | [p.u.]    | `Qmaxpom`     | Maximum reactive-power setpoint                    | 999.0         | Component base
$Q_\mathrm{pom}^{\min}$  | [p.u.]    | `Qminpom`     | Minimum reactive-power setpoint                    | -999.0        | Component base
$Q_\mathrm{PI}^{\max}$   | [p.u.]    | `Qimax`       | Maximum reactive-loop output                       | 0.436         | Component base; used with $s_\mathrm{QF} = 1$
$Q_\mathrm{PI}^{\min}$   | [p.u.]    | `Qimin`       | Minimum reactive-loop output                       | -0.436        | Component base; used with $s_\mathrm{QF} = 1$
$Q^{\max}$               | [p.u.]    | `Qmax`        | Maximum reactive-power command                     | 0.436         | Component base; used with $s_\mathrm{volt} = 0$
$Q^{\min}$               | [p.u.]    | `Qmin`        | Minimum reactive-power command                     | -0.436        | Component base; used with $s_\mathrm{volt} = 0$
$R_\mathrm{Q}^{\max}$    | [p.u./s]  | `Qrmax`       | Maximum rate of the reactive-power command         | 99.0          |
$R_\mathrm{Q}^{\min}$    | [p.u./s]  | `Qrmin`       | Minimum rate of the reactive-power command         | -99.0         |
$V^{\max}$               | [p.u.]    | `Vmax`        | Maximum voltage command                            | 1.1           | Used with $s_\mathrm{volt} = 1$
$V^{\min}$               | [p.u.]    | `Vmin`        | Minimum voltage command                            | 0.9           | Used with $s_\mathrm{volt} = 1$
$R_\mathrm{V}^{\max}$    | [p.u./s]  | `Vrmax`       | Maximum rate of the voltage command                | 99.0          |
$R_\mathrm{V}^{\min}$    | [p.u./s]  | `Vrmin`       | Minimum rate of the voltage command                | -99.0         |
$K_\mathrm{pg}$          | [p.u.]    | `Kpg`         | Active-loop proportional gain                      | 0.1           |
$K_\mathrm{ig}$          | [p.u./s]  | `Kig`         | Active-loop integral gain                          | 0.05          |
$T_\mathrm{p}$           | [s]       | `Tp`          | Active-power filter time constant                  | 0.25          |
$D_\mathrm{bd1}^f$       | [p.u.]    | `fdbd1`       | Lower frequency deadband threshold                 | -0.0006       | Not positive
$D_\mathrm{bd2}^f$       | [p.u.]    | `fdbd2`       | Upper frequency deadband threshold                 | 0.0006        |
$D_\mathrm{bd3}^f$       | [p.u.]    | `fdbd3`       | Lower secondary frequency deadband threshold       | -0.0017       | Not positive
$D_\mathrm{bd4}^f$       | [p.u.]    | `fdbd4`       | Upper secondary frequency deadband threshold       | 0.0017        |
$e_P^{\max}$             | [p.u.]    | `femax`       | Maximum active-loop error                          | 99.0          |
$e_P^{\min}$             | [p.u.]    | `femin`       | Minimum active-loop error                          | -99.0         |
$P^{\max}$               | [p.u.]    | `Pmax`        | Maximum active-power command                       | 1.0           | Component base
$P^{\min}$               | [p.u.]    | `Pmin`        | Minimum active-power command                       | 0.0           | Component base
$T_\mathrm{lag}$         | [s]       | `Tlag`        | Active-power command lag time constant             | 0.1           |
$D_\mathrm{dn}$          | [p.u.]    | `Ddn`         | Droop gain above the reference frequency           | 20.0          |
$D_\mathrm{up}$          | [p.u.]    | `Dup`         | Droop gain below the reference frequency           | 0.0           |
$D_\mathrm{dn1}$         | [p.u.]    | `Ddn1`        | Secondary droop gain above the reference frequency | 30.0          |
$D_\mathrm{up1}$         | [p.u.]    | `Dup1`        | Secondary droop gain below the reference frequency | 0.0           |
$T_\mathrm{pfr}$         | [s]       | `Tpfr`        | Primary frequency response time constant           | 0.0           |
$T_\mathrm{sfr}$         | [s]       | `Tsfr`        | Secondary frequency response time constant         | 0.0           |
$V_\mathrm{ref}^{\max}$  | [p.u.]    | `Vrefmax`     | Maximum voltage reference                          | 1.1           |
$V_\mathrm{ref}^{\min}$  | [p.u.]    | `Vrefmin`     | Minimum voltage reference                          | 0.9           |
$Q_\mathrm{ref}^{\max}$  | [p.u.]    | `Qrefmax`     | Maximum reactive-power reference                   | 0.436         | Component base
$Q_\mathrm{ref}^{\min}$  | [p.u.]    | `Qrefmin`     | Minimum reactive-power reference                   | -0.436        | Component base
$R_\mathrm{Qref}^{\max}$ | [p.u./s]  | `dqrefmax`    | Maximum rate of the reactive-power reference       | 99.0          |
$R_\mathrm{Qref}^{\min}$ | [p.u./s]  | `dqrefmin`    | Minimum rate of the reactive-power reference       | -99.0         |
$R_\mathrm{Pref}^{\max}$ | [p.u./s]  | `dprmax`      | Maximum rate of the plant active-power reference   | 99.0          |
$R_\mathrm{Pref}^{\min}$ | [p.u./s]  | `dprmin`      | Minimum rate of the plant active-power reference   | -99.0         |
$P_\mathrm{ref}^{\max}$  | [p.u.]    | `Prefmax`     | Maximum active-power setpoint                      | 1.0           | Component base
$P_\mathrm{ref}^{\min}$  | [p.u.]    | `Prefmin`     | Minimum active-power setpoint                      | -1.0          | Component base
$\mathrm{pf}^{\max}$     | [p.u.]    | `pfmax`       | Smallest power factor at positive reactive power   | 0.9           |
$\mathrm{pf}^{\min}$     | [p.u.]    | `pfmin`       | Smallest power factor at negative reactive power   | 0.9           |
$R_\mathrm{P}^{\max}$    | [p.u./s]  | `Prmax`       | Maximum rate of the active-power command           | 99.0          |
$R_\mathrm{P}^{\min}$    | [p.u./s]  | `Prmin`       | Minimum rate of the active-power command           | -99.0         |
$P_\mathrm{PI}^{\max}$   | [p.u.]    | `PImax`       | Maximum active-loop output                         | 1.0           | Component base; used with $s_\mathrm{FF} = 1$
$P_\mathrm{PI}^{\min}$   | [p.u.]    | `PImin`       | Minimum active-loop output                         | -1.0          | Component base; used with $s_\mathrm{FF} = 1$
$R_\mathrm{loss}$        | [p.u.]    | `Rloss`       | Active loss coefficient                            | 0.0           | Component base
$X_\mathrm{loss}$        | [p.u.]    | `Xloss`       | Reactive loss coefficient                          | 0.0           | Component base
$T_\mathrm{c}$           | [s]       | `Tc`          | Reactive droop time constant                       | 0.05          |
$T_\mathrm{frz}$         | [s]       | `Tfrz`        | Release delay of the control states                | 0.0           | Must be 0
$T_\mathrm{frq}$         | [s]       | `Tfrq`        | Frequency filter time constant                     | 0.05          |
$V^\mathrm{freq}$        | [p.u.]    | `Vfreq`       | Voltage below which the frequency error is zero    | 0.3           |
$\Delta f^{\max}$        | [p.u.]    | `dfmax`       | Maximum frequency error                            | 99.0          |
$\Delta f^{\min}$        | [p.u.]    | `dfmin`       | Minimum frequency error                            | -99.0         |
$\Delta f_1^{\max}$      | [p.u.]    | `dfmax1`      | Maximum secondary frequency error                  | 99.0          |
$\Delta f_1^{\min}$      | [p.u.]    | `dfmin1`      | Minimum secondary frequency error                  | -99.0         |
$S^\mathrm{base}$        | [MVA]     | `MVABase`     | Component power base                               | 100.0         |
$R_f^{\max}$             | [p.u./s]  | `frmax`       | Maximum rate of the measured frequency             | 99.0          |
$R_f^{\min}$             | [p.u./s]  | `frmin`       | Minimum rate of the measured frequency             | -99.0         |
$V^\mathrm{frzh}$        | [p.u.]    | `Vfrzhigh`    | Voltage above which the control states freeze      | 1.3           |
$S_{1}$                  | [MVA]     | `MVABase1`    | Power base of device 1                             | 100.0         | 0 without a device
$K_{\mathrm{z},1}$       | [p.u.]    | `Kz1`         | Active-command weight of device 1                  | 1.0           |
$T_{\mathrm{z},1}$       | [s]       | `Tz1`         | Active-command lag time constant of device 1       | 0.05          |
$P_{1}^{\max}$           | [p.u.]    | `Pmax1`       | Maximum active-power command of device 1           | 1.0           | Device base
$P_{1}^{\min}$           | [p.u.]    | `Pmin1`       | Minimum active-power command of device 1           | 0.0           | Device base
$K_{\mathrm{w},1}$       | [p.u.]    | `Kw1`         | Reactive-command weight of device 1                | 1.0           | Used with $s_\mathrm{volt} = 0$
$T_{\mathrm{w},1}$       | [s]       | `Tw1`         | Reactive-command lag time constant of device 1     | 0.05          |
$Q_{1}^{\max}$           | [p.u.]    | `Qmax1`       | Maximum reactive-power command of device 1         | 0.436         | Device base
$Q_{1}^{\min}$           | [p.u.]    | `Qmin1`       | Minimum reactive-power command of device 1         | -0.436        | Device base
$S_{2}$                  | [MVA]     | `MVABase2`    | Power base of device 2                             | 0.0           | 0 without a device
$K_{\mathrm{z},2}$       | [p.u.]    | `Kz2`         | Active-command weight of device 2                  | 0.0           |
$T_{\mathrm{z},2}$       | [s]       | `Tz2`         | Active-command lag time constant of device 2       | 0.05          |
$P_{2}^{\max}$           | [p.u.]    | `Pmax2`       | Maximum active-power command of device 2           | 1.0           | Device base
$P_{2}^{\min}$           | [p.u.]    | `Pmin2`       | Minimum active-power command of device 2           | 0.0           | Device base
$K_{\mathrm{w},2}$       | [p.u.]    | `Kw2`         | Reactive-command weight of device 2                | 0.0           | Used with $s_\mathrm{volt} = 0$
$T_{\mathrm{w},2}$       | [s]       | `Tw2`         | Reactive-command lag time constant of device 2     | 0.05          |
$Q_{2}^{\max}$           | [p.u.]    | `Qmax2`       | Maximum reactive-power command of device 2         | 0.436         | Device base
$Q_{2}^{\min}$           | [p.u.]    | `Qmin2`       | Minimum reactive-power command of device 2         | -0.436        | Device base
$S_{3}$                  | [MVA]     | `MVABase3`    | Power base of device 3                             | 0.0           | 0 without a device
$K_{\mathrm{z},3}$       | [p.u.]    | `Kz3`         | Active-command weight of device 3                  | 0.0           |
$T_{\mathrm{z},3}$       | [s]       | `Tz3`         | Active-command lag time constant of device 3       | 0.05          |
$P_{3}^{\max}$           | [p.u.]    | `Pmax3`       | Maximum active-power command of device 3           | 1.0           | Device base
$P_{3}^{\min}$           | [p.u.]    | `Pmin3`       | Minimum active-power command of device 3           | 0.0           | Device base
$K_{\mathrm{w},3}$       | [p.u.]    | `Kw3`         | Reactive-command weight of device 3                | 0.0           | Used with $s_\mathrm{volt} = 0$
$T_{\mathrm{w},3}$       | [s]       | `Tw3`         | Reactive-command lag time constant of device 3     | 0.05          |
$Q_{3}^{\max}$           | [p.u.]    | `Qmax3`       | Maximum reactive-power command of device 3         | 0.436         | Device base
$Q_{3}^{\min}$           | [p.u.]    | `Qmin3`       | Minimum reactive-power command of device 3         | -0.436        | Device base
$S_{4}$                  | [MVA]     | `MVABase4`    | Power base of device 4                             | 0.0           | 0 without a device
$K_{\mathrm{z},4}$       | [p.u.]    | `Kz4`         | Active-command weight of device 4                  | 0.0           |
$T_{\mathrm{z},4}$       | [s]       | `Tz4`         | Active-command lag time constant of device 4       | 0.05          |
$P_{4}^{\max}$           | [p.u.]    | `Pmax4`       | Maximum active-power command of device 4           | 1.0           | Device base
$P_{4}^{\min}$           | [p.u.]    | `Pmin4`       | Minimum active-power command of device 4           | 0.0           | Device base
$K_{\mathrm{w},4}$       | [p.u.]    | `Kw4`         | Reactive-command weight of device 4                | 0.0           | Used with $s_\mathrm{volt} = 0$
$T_{\mathrm{w},4}$       | [s]       | `Tw4`         | Reactive-command lag time constant of device 4     | 0.05          |
$Q_{4}^{\max}$           | [p.u.]    | `Qmax4`       | Maximum reactive-power command of device 4         | 0.436         | Device base
$Q_{4}^{\min}$           | [p.u.]    | `Qmin4`       | Minimum reactive-power command of device 4         | -0.436        | Device base
$S_{5}$                  | [MVA]     | `MVABase5`    | Power base of device 5                             | 0.0           | 0 without a device
$K_{\mathrm{z},5}$       | [p.u.]    | `Kz5`         | Active-command weight of device 5                  | 0.0           |
$T_{\mathrm{z},5}$       | [s]       | `Tz5`         | Active-command lag time constant of device 5       | 0.05          |
$P_{5}^{\max}$           | [p.u.]    | `Pmax5`       | Maximum active-power command of device 5           | 1.0           | Device base
$P_{5}^{\min}$           | [p.u.]    | `Pmin5`       | Minimum active-power command of device 5           | 0.0           | Device base
$K_{\mathrm{w},5}$       | [p.u.]    | `Kw5`         | Reactive-command weight of device 5                | 0.0           | Used with $s_\mathrm{volt} = 0$
$T_{\mathrm{w},5}$       | [s]       | `Tw5`         | Reactive-command lag time constant of device 5     | 0.05          |
$Q_{5}^{\max}$           | [p.u.]    | `Qmax5`       | Maximum reactive-power command of device 5         | 0.436         | Device base
$Q_{5}^{\min}$           | [p.u.]    | `Qmin5`       | Minimum reactive-power command of device 5         | -0.436        | Device base
$S_{6}$                  | [MVA]     | `MVABase6`    | Power base of device 6                             | 0.0           | 0 without a device
$K_{\mathrm{z},6}$       | [p.u.]    | `Kz6`         | Active-command weight of device 6                  | 0.0           |
$T_{\mathrm{z},6}$       | [s]       | `Tz6`         | Active-command lag time constant of device 6       | 0.05          |
$P_{6}^{\max}$           | [p.u.]    | `Pmax6`       | Maximum active-power command of device 6           | 1.0           | Device base
$P_{6}^{\min}$           | [p.u.]    | `Pmin6`       | Minimum active-power command of device 6           | 0.0           | Device base
$K_{\mathrm{w},6}$       | [p.u.]    | `Kw6`         | Reactive-command weight of device 6                | 0.0           | Used with $s_\mathrm{volt} = 0$
$T_{\mathrm{w},6}$       | [s]       | `Tw6`         | Reactive-command lag time constant of device 6     | 0.05          |
$Q_{6}^{\max}$           | [p.u.]    | `Qmax6`       | Maximum reactive-power command of device 6         | 0.436         | Device base
$Q_{6}^{\min}$           | [p.u.]    | `Qmin6`       | Minimum reactive-power command of device 6         | -0.436        | Device base

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{fltr}, T_\mathrm{q}, T_\mathrm{fv}, T_\mathrm{qv}, T_\mathrm{p}, T_\mathrm{lag}, T_\mathrm{c}, T_\mathrm{frq}, T_\mathrm{pfr}, T_\mathrm{sfr}, T_{\mathrm{z},1}, T_{\mathrm{w},1}, T_{\mathrm{z},2}, T_{\mathrm{w},2}, T_{\mathrm{z},3}, T_{\mathrm{w},3}, T_{\mathrm{z},4}, T_{\mathrm{w},4}, T_{\mathrm{z},5}, T_{\mathrm{w},5}, T_{\mathrm{z},6}, T_{\mathrm{w},6}\} \\
  S^\mathrm{base} &> 0 \\
  K_\mathrm{pq}, K_\mathrm{iq}, K_\mathrm{pv}, K_\mathrm{iv}, K_\mathrm{dqdv}, K_\mathrm{pqv}, K_\mathrm{iqv}, K_\mathrm{pg}, K_\mathrm{ig}, V^\mathrm{frz}, V^\mathrm{freq}, D_\mathrm{bd}^{qv}, D_\mathrm{bd2}^q, D_\mathrm{bd2}^v, D_\mathrm{bd2}^f, D_\mathrm{bd4}^f &\ge 0 \\
  D_\mathrm{dn}, D_\mathrm{up}, D_\mathrm{dn1}, D_\mathrm{up1}, R_\mathrm{loss}, X_\mathrm{loss}, S_{1}, K_{\mathrm{z},1}, K_{\mathrm{w},1}, S_{2}, K_{\mathrm{z},2}, K_{\mathrm{w},2}, S_{3}, K_{\mathrm{z},3}, K_{\mathrm{w},3}, S_{4}, K_{\mathrm{z},4}, K_{\mathrm{w},4}, S_{5}, K_{\mathrm{z},5}, K_{\mathrm{w},5}, S_{6}, K_{\mathrm{z},6}, K_{\mathrm{w},6} &\ge 0 \\
  s_\mathrm{comp}, s_\mathrm{freq}, s_\mathrm{sfr}, s_\mathrm{PE}, s_\mathrm{FF}, s_\mathrm{fb}, s_\mathrm{QV}, s_\mathrm{volt}, s_\mathrm{pf}, s_\mathrm{QF} &\in \{0, 1\} \\
  M_\mathrm{ref} &\in \{0, 1, 2, 3, 4\} \\
  M_\mathrm{MSS} &= 0 \\
  T_\mathrm{frz} &= 0 \\
  s_\mathrm{PE} = 0 &\Rightarrow K_\mathrm{ig} = 0 < K_\mathrm{pg}, s_\mathrm{fb} = 0 \\
  s_\mathrm{FF} = 1 &\Rightarrow s_\mathrm{PE} = 1, K_\mathrm{ig} > 0 \\
  s_\mathrm{QF} = 1 &\Rightarrow s_\mathrm{volt} = 0, M_\mathrm{ref} \ne 1, K_\mathrm{iq} > 0 \\
  s_\mathrm{volt} = 1 &\Rightarrow K_\mathrm{i} > 0 \\
  R_\mathrm{loss} + X_\mathrm{loss} > 0 &\Rightarrow s_\mathrm{volt} = 0, M_\mathrm{ref} \ne 1, K_\mathrm{iq} > 0, K_\mathrm{ig} > 0 \\
  e_Q^{\min} &< 0 < e_Q^{\max} \\
  e_V^{\min} &< 0 < e_V^{\max} \\
  e_{QV}^{\min} &< 0 < e_{QV}^{\max} \\
  e_P^{\min} &< 0 < e_P^{\max} \\
  D_\mathrm{bd1}^q, D_\mathrm{bd1}^v, D_\mathrm{bd1}^f, D_\mathrm{bd3}^f &\le 0 \\
  V^\mathrm{frz} &< V^\mathrm{frzh} \\
  Q_\mathrm{pom}^{\min} &< Q_\mathrm{pom}^{\max} \\
  Q_\mathrm{PI}^{\min} &< Q_\mathrm{PI}^{\max} \\
  Q^{\min} &< Q^{\max} \\
  V^{\min} &< V^{\max} \\
  P^{\min} &< P^{\max} \\
  P_\mathrm{PI}^{\min} &< P_\mathrm{PI}^{\max} \\
  V_\mathrm{ref}^{\min} &< V_\mathrm{ref}^{\max} \\
  Q_\mathrm{ref}^{\min} &< Q_\mathrm{ref}^{\max} \\
  P_\mathrm{ref}^{\min} &< P_\mathrm{ref}^{\max} \\
  R_\mathrm{Qref}^{\min} &< 0 < R_\mathrm{Qref}^{\max} \\
  R_\mathrm{Q}^{\min} &< 0 < R_\mathrm{Q}^{\max} \\
  R_\mathrm{V}^{\min} &< 0 < R_\mathrm{V}^{\max} \\
  R_\mathrm{Pref}^{\min} &< 0 < R_\mathrm{Pref}^{\max} \\
  R_\mathrm{P}^{\min} &< 0 < R_\mathrm{P}^{\max} \\
  R_f^{\min} &< 0 < R_f^{\max} \\
  \Delta f^{\min} &< 0 < \Delta f^{\max} \\
  \Delta f_1^{\min} &< 0 < \Delta f_1^{\max} \\
  0 &< |\mathrm{pf}^{\max}|, |\mathrm{pf}^{\min}| \le 1, \quad r^{\min} < r^{\max} \\
  S_k = 0 &\Rightarrow K_{\mathrm{w},k} = K_{\mathrm{z},k} = 0 \\
  s_\mathrm{volt} = 0 &\Rightarrow \sum_k K_{\mathrm{w},k} > 0 \\
  \sum_k K_{\mathrm{z},k} &> 0 \\
  Q_k^{\min} &\le Q_k^{\max}, \quad P_k^{\min} \le P_k^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  s_\mathrm{Q} &= \begin{cases} 1 & M_\mathrm{ref} = 0 \\
  0 & \text{otherwise} \end{cases} \\
  s_\mathrm{V} &= \begin{cases} 1 & M_\mathrm{ref} = 1 \\
  0 & \text{otherwise} \end{cases} \\
  s_\mathrm{PF} &= \begin{cases} 1 & M_\mathrm{ref} = 2 \\
  0 & \text{otherwise} \end{cases} \\
  s_\mathrm{VQ} &= \begin{cases} 1 & M_\mathrm{ref} = 3 \\
  0 & \text{otherwise} \end{cases} \\
  s_\mathrm{PI} &= \begin{cases} 1 & M_\mathrm{ref} = 4 \\
  0 & \text{otherwise} \end{cases} \\
  (K_\mathrm{p}, K_\mathrm{i}) &= \begin{cases} (K_\mathrm{pv}, K_\mathrm{iv}) & s_\mathrm{V} = 1 \\
  (K_\mathrm{pq}, K_\mathrm{iq}) & s_\mathrm{V} = 0 \end{cases} \\
  (D_\mathrm{bd1}, D_\mathrm{bd2}) &= \begin{cases} (D_\mathrm{bd1}^v, D_\mathrm{bd2}^v) & s_\mathrm{V} = 1 \\
  (D_\mathrm{bd1}^q, D_\mathrm{bd2}^q) & s_\mathrm{V} = 0 \end{cases} \\
  (e^{\min}, e^{\max}) &= \begin{cases} (e_V^{\min}, e_V^{\max}) & s_\mathrm{V} = 1 \\
  (e_Q^{\min}, e_Q^{\max}) & s_\mathrm{V} = 0 \end{cases} \\
  (L_\mathrm{X}^{\min}, L_\mathrm{X}^{\max}) &= \begin{cases} (V^{\min}, V^{\max}) & s_\mathrm{volt} = 1 \\
  (Q^{\min}, Q^{\max}) & s_\mathrm{volt} = 0 \end{cases} \\
  (L_\mathrm{XI}^{\min}, L_\mathrm{XI}^{\max}) &= \begin{cases} (Q_\mathrm{PI}^{\min}, Q_\mathrm{PI}^{\max}) & s_\mathrm{QF} = 1 \\
  (L_\mathrm{X}^{\min}, L_\mathrm{X}^{\max}) & s_\mathrm{QF} = 0 \end{cases} \\
  (R_\mathrm{X}^{\min}, R_\mathrm{X}^{\max}) &= \begin{cases} (R_\mathrm{V}^{\min}, R_\mathrm{V}^{\max}) & s_\mathrm{volt} = 1 \\
  (R_\mathrm{Q}^{\min}, R_\mathrm{Q}^{\max}) & s_\mathrm{volt} = 0 \end{cases} \\
  (L_\mathrm{PI}^{\min}, L_\mathrm{PI}^{\max}) &= \begin{cases} (P_\mathrm{PI}^{\min}, P_\mathrm{PI}^{\max}) & s_\mathrm{FF} = 1 \\
  (P^{\min}, P^{\max}) & s_\mathrm{FF} = 0 \end{cases} \\
  s_{\Sigma\mathrm{Q}} &= \begin{cases} 1 & s_\mathrm{QF} = 1 \text{ or } X_\mathrm{loss} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  s_{\Sigma\mathrm{P}} &= \begin{cases} 1 & s_\mathrm{FF} = 1 \text{ or } R_\mathrm{loss} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  T_\mathrm{rl} &= 0.01 \\
  r^{\max} &= \dfrac{\sqrt{1 - (\mathrm{pf}^{\max})^2}}{|\mathrm{pf}^{\max}|} \\
  r^{\min} &= -\dfrac{\sqrt{1 - (\mathrm{pf}^{\min})^2}}{|\mathrm{pf}^{\min}|} \\
  \omega_0 &= 2\pi f^\mathrm{base} \\
  (r_Q, k_Q) &= \begin{cases} \left(\dfrac{K_\mathrm{i}}{K_\mathrm{p}}, 0\right) & K_\mathrm{p} > 0 \\
  (0, K_\mathrm{i}) & K_\mathrm{p} = 0 \end{cases} \\
  (r_{QV}, k_{QV}) &= \begin{cases} \left(\dfrac{K_\mathrm{iqv}}{K_\mathrm{pqv}}, 0\right) & K_\mathrm{pqv} > 0 \\
  (0, K_\mathrm{iqv}) & K_\mathrm{pqv} = 0 \end{cases} \\
  (r_P, k_P) &= \begin{cases} \left(\dfrac{K_\mathrm{ig}}{K_\mathrm{pg}}, 0\right) & K_\mathrm{pg} > 0 \\
  (0, K_\mathrm{ig}) & K_\mathrm{pg} = 0 \end{cases} \\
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

Name      | Port   | Init  | Description
----------|--------|-------|----------------------------------------------
`bus`     | Bus    | Known | Terminal bus voltage
`ir`      | Input  | Known | Branch current, real component; required
`ii`      | Input  | Known | Branch current, imaginary component; required
`p`       | Input  | Known | Branch active power; required
`q`       | Input  | Known | Branch reactive power; required
`freq`    | Input  | Known | Bus frequency
`vaux`    | Input  | Known | Auxiliary voltage signal
`qaux`    | Input  | Known | Auxiliary reactive-power signal
`paux`    | Input  | Known | Auxiliary active-power signal
`vref`    | Input  | Known | Voltage reference
`qref`    | Input  | Known | Reactive-power reference
`qpratio` | Input  | Known | Ratio of reactive to active power
`pref`    | Input  | Known | Plant active-power reference
`freqref` | Input  | Known | Frequency reference
`qref1`   | Input  | Known | Reactive-command reference of device 1
`qref2`   | Input  | Known | Reactive-command reference of device 2
`qref3`   | Input  | Known | Reactive-command reference of device 3
`qref4`   | Input  | Known | Reactive-command reference of device 4
`qref5`   | Input  | Known | Reactive-command reference of device 5
`qref6`   | Input  | Known | Reactive-command reference of device 6
`pref1`   | Input  | Known | Active-command reference of device 1
`pref2`   | Input  | Known | Active-command reference of device 2
`pref3`   | Input  | Known | Active-command reference of device 3
`pref4`   | Input  | Known | Active-command reference of device 4
`pref5`   | Input  | Known | Active-command reference of device 5
`pref6`   | Input  | Known | Active-command reference of device 6
`qo1`     | Output | Known | Reactive-power command of device 1
`qo2`     | Output | Known | Reactive-power command of device 2
`qo3`     | Output | Known | Reactive-power command of device 3
`qo4`     | Output | Known | Reactive-power command of device 4
`qo5`     | Output | Known | Reactive-power command of device 5
`qo6`     | Output | Known | Reactive-power command of device 6
`po1`     | Output | Known | Active-power command of device 1
`po2`     | Output | Known | Active-power command of device 2
`po3`     | Output | Known | Active-power command of device 3
`po4`     | Output | Known | Active-power command of device 4
`po5`     | Output | Known | Active-power command of device 5
`po6`     | Output | Known | Active-power command of device 6

## Model Variables

### Internal Variables

#### Differential

Symbol                         | Units  | Description                               | Note
-------------------------------|--------|-------------------------------------------|-----------------------------------------------------------------------
$V^\mathrm{meas}$              | [p.u.] | Filtered compensated voltage              | State s0 in Fig. 1
$Q^\mathrm{meas}$              | [p.u.] | Filtered reactive power                   | State s1 in Fig. 1; component base
$x_Q^\mathrm{PI}$              | [p.u.] | Reactive-loop integrator                  | State s2 in Fig. 1; component base; voltage with $s_\mathrm{volt} = 1$
$Q^\mathrm{lag}$               | [p.u.] | Reactive command                          | State s3 in Fig. 1; component base; voltage with $s_\mathrm{volt} = 1$
$P^\mathrm{meas}$              | [p.u.] | Filtered active power                     | State s4 in Fig. 1; component base
$x_P^\mathrm{PI}$              | [p.u.] | Active-loop integrator                    | State s5 in Fig. 1; component base
$P^\mathrm{lag}$               | [p.u.] | Active-power command                      | State s6 in Fig. 1; component base
$V_\mathrm{reg}$               | [p.u.] | Filtered regulated-bus voltage            | State s7 in Fig. 1
$Q_\mathrm{comp}$              | [p.u.] | Reactive droop voltage                    | State s8 in Fig. 1
$f^\mathrm{meas}$              | [p.u.] | Filtered frequency                        | State s9 in Fig. 1
$P_\mathrm{plant}^\mathrm{rl}$ | [p.u.] | Rate-limited plant active-power reference | State s10 in Fig. 1; component base
$Q_\mathrm{ref}^\mathrm{rl}$   | [p.u.] | Rate-limited reactive-power reference     | State s11 in Fig. 1; component base
$x_{QV}^\mathrm{PI}$           | [p.u.] | Voltage PI integrator                     | State s12 in Fig. 1; component base
$Q_{\mathrm{t}4}$              | [p.u.] | Reactive-power setpoint of the voltage PI | State s13 in Fig. 1; component base
$P_\mathrm{pfr}$               | [p.u.] | Primary frequency response                | State s14 in Fig. 1; component base
$P_\mathrm{sfr}$               | [p.u.] | Secondary frequency response              | State s15 in Fig. 1; component base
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

Symbol               | Units  | Description                  | Note
---------------------|--------|------------------------------|---------------------------------------------------
$Q_{QV}^\mathrm{PI}$ | [p.u.] | Voltage PI output            | Component base
$Q^\mathrm{PI}$      | [p.u.] | Reactive-loop control output | Component base; voltage with $s_\mathrm{volt} = 1$
$P^\mathrm{PI}$      | [p.u.] | Active-loop control output   | Component base
$Q^\mathrm{ext}$     | [p.u.] | Plant reactive-power command | System base; voltage with $s_\mathrm{volt} = 1$
$P^\mathrm{ext}$     | [p.u.] | Plant active-power command   | System base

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
$\rho^\mathrm{ref}$             | [-]    | Ratio of reactive to active power      | Signal port `qpratio`; tangent of $\cos^{-1}$ of pfref in Fig. 1
$P_\mathrm{plant}^\mathrm{ref}$ | [p.u.] | Plant active-power reference           | Signal port `pref`; system base
$f^\mathrm{ref}$                | [p.u.] | Frequency reference                    | Signal port `freqref`
$Q_{\mathrm{ref},1}$            | [p.u.] | Reactive-command reference of device 1 | Signal port `qref1`; system base
$Q_{\mathrm{ref},2}$            | [p.u.] | Reactive-command reference of device 2 | Signal port `qref2`; system base
$Q_{\mathrm{ref},3}$            | [p.u.] | Reactive-command reference of device 3 | Signal port `qref3`; system base
$Q_{\mathrm{ref},4}$            | [p.u.] | Reactive-command reference of device 4 | Signal port `qref4`; system base
$Q_{\mathrm{ref},5}$            | [p.u.] | Reactive-command reference of device 5 | Signal port `qref5`; system base
$Q_{\mathrm{ref},6}$            | [p.u.] | Reactive-command reference of device 6 | Signal port `qref6`; system base
$P_{\mathrm{ref},1}$            | [p.u.] | Active-command reference of device 1   | Signal port `pref1`; system base
$P_{\mathrm{ref},2}$            | [p.u.] | Active-command reference of device 2   | Signal port `pref2`; system base
$P_{\mathrm{ref},3}$            | [p.u.] | Active-command reference of device 3   | Signal port `pref3`; system base
$P_{\mathrm{ref},4}$            | [p.u.] | Active-command reference of device 4   | Signal port `pref4`; system base
$P_{\mathrm{ref},5}$            | [p.u.] | Active-command reference of device 5   | Signal port `pref5`; system base
$P_{\mathrm{ref},6}$            | [p.u.] | Active-command reference of device 6   | Signal port `pref6`; system base

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`inside`](../../../../CommonMath.md#inside).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V^\mathrm{ldc} &= \sqrt{(V_r - R_c k_\mathrm{base}I_r + X_c k_\mathrm{base}I_i)^2 + (V_i - R_c k_\mathrm{base}I_i - X_c k_\mathrm{base}I_r)^2} \\
  s_\mathrm{frz} &= \text{inside}(V_\mathrm{reg};\, V^\mathrm{frz}, V^\mathrm{frzh}) \\
  V^\mathrm{set} &= \text{clamp}(V^\mathrm{ref};\, V_\mathrm{ref}^{\min}, V_\mathrm{ref}^{\max}) + V^\mathrm{aux} \\
  V^\mathrm{ctrl} &= s_\mathrm{comp}V^\mathrm{meas} + (1 - s_\mathrm{comp})(V_\mathrm{reg} + Q_\mathrm{comp}) \\
  (L_\mathrm{pom}^{\min}, L_\mathrm{pom}^{\max}) &= \begin{cases} |P_0|(r^{\min}, r^{\max}) & s_\mathrm{pf} = 1 \\
  (Q_\mathrm{pom}^{\min}, Q_\mathrm{pom}^{\max}) & s_\mathrm{pf} = 0 \end{cases} \\
  e_f &= \text{above}(V_\mathrm{reg};\, V^\mathrm{freq})\,\text{clamp}\left(\text{deadband2}\left(\omega_0(f^\mathrm{ref} - f^\mathrm{meas});\, \omega_0 D_\mathrm{bd1}^f, \omega_0 D_\mathrm{bd2}^f\right);\, \omega_0\Delta f^{\min}, \omega_0\Delta f^{\max}\right) \\
  e_{f1} &= s_\mathrm{sfr}\,\text{above}(V_\mathrm{reg};\, V^\mathrm{freq})\,\text{clamp}\left(\text{deadband2}\left(\omega_0(f^\mathrm{ref} - f^\mathrm{meas});\, \omega_0 D_\mathrm{bd3}^f, \omega_0 D_\mathrm{bd4}^f\right);\, \omega_0\Delta f_1^{\min}, \omega_0\Delta f_1^{\max}\right) \\
  P_\Sigma &= \text{clamp}\left(P_\mathrm{plant}^\mathrm{rl} + k_\mathrm{base}P^\mathrm{aux} + s_\mathrm{freq}(P_\mathrm{pfr} + P_\mathrm{sfr});\, P_\mathrm{ref}^{\min}, P_\mathrm{ref}^{\max}\right) \\
  P_\mathrm{fb} &= s_\mathrm{fb}P_\Sigma + (1 - s_\mathrm{fb})P^\mathrm{meas} \\
  e_{\Delta V} &= \text{deadband2}(V^\mathrm{set} - V_\mathrm{reg};\, -D_\mathrm{bd}^{qv}, D_\mathrm{bd}^{qv}) \\
  e_{QV}^\mathrm{lim} &= s_\mathrm{PI}\,\text{clamp}(e_{\Delta V};\, e_{QV}^{\min}, e_{QV}^{\max}) \\
  Q_{\mathrm{t}0} &= \text{clamp}(Q_\mathrm{ref}^\mathrm{rl};\, L_\mathrm{pom}^{\min}, L_\mathrm{pom}^{\max}) \\
  Q_{\mathrm{t}2} &= \text{clamp}\left(\text{clamp}(\rho^\mathrm{ref};\, r^{\min}, r^{\max})|P_\mathrm{fb}|;\, L_\mathrm{pom}^{\min}, L_\mathrm{pom}^{\max}\right) \\
  Q_{\mathrm{t}3} &= \text{clamp}(K_\mathrm{dqdv}e_{\Delta V};\, L_\mathrm{pom}^{\min}, L_\mathrm{pom}^{\max}) \\
  Q^\mathrm{set} &= s_\mathrm{Q}Q_{\mathrm{t}0} + s_\mathrm{PF}Q_{\mathrm{t}2} + s_\mathrm{VQ}Q_{\mathrm{t}3} + s_\mathrm{PI}Q_{\mathrm{t}4} \\
  e_Q &= s_\mathrm{V}(V^\mathrm{set} - V^\mathrm{ctrl}) + (1 - s_\mathrm{V})(Q^\mathrm{set} - Q^\mathrm{meas}) + s_\mathrm{Q}k_\mathrm{base}Q^\mathrm{aux} \\
  e_Q^\mathrm{lim} &= s_\mathrm{QV}\,\text{clamp}\left(\text{deadband2}(e_Q;\, D_\mathrm{bd1}, D_\mathrm{bd2});\, e^{\min}, e^{\max}\right) \\
  Q^\mathrm{cmd} &= s_{\Sigma\mathrm{Q}}\,\text{clamp}\left(Q^\mathrm{PI} + s_\mathrm{QF}Q^\mathrm{set} + X_\mathrm{loss}\left[P_\Sigma^2 + (Q^\mathrm{set})^2\right];\, L_\mathrm{X}^{\min}, L_\mathrm{X}^{\max}\right) + (1 - s_{\Sigma\mathrm{Q}})Q^\mathrm{PI} \\
  e_P^\mathrm{lim} &= \text{clamp}(P_\Sigma - s_\mathrm{PE}P^\mathrm{meas};\, e_P^{\min}, e_P^{\max}) \\
  P^\mathrm{cmd} &= s_{\Sigma\mathrm{P}}\,\text{clamp}\left(P^\mathrm{PI} + s_\mathrm{FF}P_\Sigma + R_\mathrm{loss}\left[P_\Sigma^2 + (Q^\mathrm{set})^2\right];\, P^{\min}, P^{\max}\right) + (1 - s_{\Sigma\mathrm{P}})P^\mathrm{PI}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}^\mathrm{meas} + \dfrac{1}{T_\mathrm{fltr}}(V^\mathrm{ldc} - V^\mathrm{meas}) \\
  0 &= -\dot{Q}^\mathrm{meas} + \dfrac{1}{T_\mathrm{q}}(k_\mathrm{base}Q - Q^\mathrm{meas}) \\
  0 &= -\dot{x}_Q^\mathrm{PI} + s_\mathrm{frz}\left(r_Q\left[Q^\mathrm{PI} - \text{clamp}(x_Q^\mathrm{PI};\, L_\mathrm{XI}^{\min}, L_\mathrm{XI}^{\max})\right] + k_Q\,\text{antiwindup}(x_Q^\mathrm{PI}, e_Q^\mathrm{lim};\, L_\mathrm{XI}^{\min}, L_\mathrm{XI}^{\max})\right) \\
  0 &= -\dot{Q}^\mathrm{lag} + s_\mathrm{QV}s_\mathrm{frz}\,\text{clamp}\left(\dfrac{1}{T_\mathrm{fv}}(Q^\mathrm{cmd} - Q^\mathrm{lag});\, R_\mathrm{X}^{\min}, R_\mathrm{X}^{\max}\right) \\
  0 &= -\dot{P}^\mathrm{meas} + \dfrac{1}{T_\mathrm{p}}(k_\mathrm{base}P - P^\mathrm{meas}) \\
  0 &= -\dot{x}_P^\mathrm{PI} + s_\mathrm{frz}\left(r_P\left[P^\mathrm{PI} - \text{clamp}(x_P^\mathrm{PI};\, L_\mathrm{PI}^{\min}, L_\mathrm{PI}^{\max})\right] + k_P\,\text{antiwindup}(x_P^\mathrm{PI}, e_P^\mathrm{lim};\, L_\mathrm{PI}^{\min}, L_\mathrm{PI}^{\max})\right) \\
  0 &= -\dot{P}^\mathrm{lag} + s_\mathrm{frz}\,\text{clamp}\left(\dfrac{1}{T_\mathrm{lag}}(P^\mathrm{cmd} - P^\mathrm{lag});\, R_\mathrm{P}^{\min}, R_\mathrm{P}^{\max}\right) \\
  0 &= -\dot{V}_\mathrm{reg} + \dfrac{1}{T_\mathrm{fltr}}(E_C - V_\mathrm{reg}) \\
  0 &= -\dot{Q}_\mathrm{comp} + \dfrac{1}{T_\mathrm{c}}(K_c k_\mathrm{base}Q - Q_\mathrm{comp}) \\
  0 &= -\dot{f}^\mathrm{meas} + \dfrac{1}{\omega_0}\text{clamp}\left(\dfrac{\omega_0}{T_\mathrm{frq}}(f - f^\mathrm{meas});\, \omega_0 R_f^{\min}, \omega_0 R_f^{\max}\right) \\
  0 &= -\dot{P}_\mathrm{plant}^\mathrm{rl} + \text{clamp}\left(\dfrac{1}{T_\mathrm{rl}}(k_\mathrm{base}P_\mathrm{plant}^\mathrm{ref} - P_\mathrm{plant}^\mathrm{rl});\, R_\mathrm{Pref}^{\min}, R_\mathrm{Pref}^{\max}\right) \\
  0 &= -\dot{Q}_\mathrm{ref}^\mathrm{rl} + \text{clamp}\left(\dfrac{1}{T_\mathrm{rl}}\left[\text{clamp}(k_\mathrm{base}Q^\mathrm{ref};\, Q_\mathrm{ref}^{\min}, Q_\mathrm{ref}^{\max}) - Q_\mathrm{ref}^\mathrm{rl}\right];\, R_\mathrm{Qref}^{\min}, R_\mathrm{Qref}^{\max}\right) \\
  0 &= -\dot{x}_{QV}^\mathrm{PI} + s_\mathrm{frz}\left(r_{QV}\left[Q_{QV}^\mathrm{PI} - \text{clamp}(x_{QV}^\mathrm{PI};\, L_\mathrm{pom}^{\min}, L_\mathrm{pom}^{\max})\right] + k_{QV}\,\text{antiwindup}(x_{QV}^\mathrm{PI}, e_{QV}^\mathrm{lim};\, L_\mathrm{pom}^{\min}, L_\mathrm{pom}^{\max})\right) \\
  0 &= -\dot{Q}_{\mathrm{t}4} + \dfrac{1}{T_\mathrm{qv}}s_\mathrm{frz}(Q_{QV}^\mathrm{PI} - Q_{\mathrm{t}4}) \\
  0 &= -\dot{P}_\mathrm{pfr} + \dfrac{1}{T_\mathrm{pfr}}\left[\dfrac{1}{\omega_0}\text{droop}(e_f; D_\mathrm{dn}, D_\mathrm{up}) - P_\mathrm{pfr}\right] \\
  0 &= -\dot{P}_\mathrm{sfr} + \dfrac{1}{T_\mathrm{sfr}}\left[\dfrac{1}{\omega_0}\text{droop}(e_{f1}; D_\mathrm{dn1}, D_\mathrm{up1}) - P_\mathrm{sfr}\right] \\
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
  0 &= -Q_{QV}^\mathrm{PI} + \text{clamp}(K_\mathrm{pqv}e_{QV}^\mathrm{lim} + x_{QV}^\mathrm{PI};\, L_\mathrm{pom}^{\min}, L_\mathrm{pom}^{\max}) \\
  0 &= -Q^\mathrm{PI} + \text{clamp}(K_\mathrm{p}e_Q^\mathrm{lim} + x_Q^\mathrm{PI};\, L_\mathrm{XI}^{\min}, L_\mathrm{XI}^{\max}) \\
  0 &= -P^\mathrm{PI} + \text{clamp}(K_\mathrm{pg}e_P^\mathrm{lim} + x_P^\mathrm{PI};\, L_\mathrm{PI}^{\min}, L_\mathrm{PI}^{\max}) \\
  0 &= -Q^\mathrm{ext} + C_\mathrm{Q}Q^\mathrm{lag} \\
  0 &= -k_\mathrm{base} P^\mathrm{ext} + P^\mathrm{lag}
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol                          | Units  | JSON      | Description                            | Default
--------------------------------|--------|-----------|----------------------------------------|--------
$Q_{\mathrm{o},1}$              | [p.u.] | `qo1`     | Reactive-power command of device 1     |
$Q_{\mathrm{o},2}$              | [p.u.] | `qo2`     | Reactive-power command of device 2     |
$Q_{\mathrm{o},3}$              | [p.u.] | `qo3`     | Reactive-power command of device 3     |
$Q_{\mathrm{o},4}$              | [p.u.] | `qo4`     | Reactive-power command of device 4     |
$Q_{\mathrm{o},5}$              | [p.u.] | `qo5`     | Reactive-power command of device 5     |
$Q_{\mathrm{o},6}$              | [p.u.] | `qo6`     | Reactive-power command of device 6     |
$P_{\mathrm{o},1}$              | [p.u.] | `po1`     | Active-power command of device 1       |
$P_{\mathrm{o},2}$              | [p.u.] | `po2`     | Active-power command of device 2       |
$P_{\mathrm{o},3}$              | [p.u.] | `po3`     | Active-power command of device 3       |
$P_{\mathrm{o},4}$              | [p.u.] | `po4`     | Active-power command of device 4       |
$P_{\mathrm{o},5}$              | [p.u.] | `po5`     | Active-power command of device 5       |
$P_{\mathrm{o},6}$              | [p.u.] | `po6`     | Active-power command of device 6       |
$I_r$                           | [p.u.] | `ir`      | Branch current, real component         | 0.0
$I_i$                           | [p.u.] | `ii`      | Branch current, imaginary component    | 0.0
$P$                             | [p.u.] | `p`       | Branch active power                    | 0.0
$Q$                             | [p.u.] | `q`       | Branch reactive power                  | 0.0
$f$                             | [p.u.] | `freq`    | Bus frequency                          | 1.0
$V^\mathrm{aux}$                | [p.u.] | `vaux`    | Auxiliary voltage signal               | 0.0
$Q^\mathrm{aux}$                | [p.u.] | `qaux`    | Auxiliary reactive-power signal        | 0.0
$P^\mathrm{aux}$                | [p.u.] | `paux`    | Auxiliary active-power signal          | 0.0
$V^\mathrm{ref}$                | [p.u.] | `vref`    | Voltage reference                      | 0.0
$Q^\mathrm{ref}$                | [p.u.] | `qref`    | Reactive-power reference               | 0.0
$\rho^\mathrm{ref}$             | [-]    | `qpratio` | Ratio of reactive to active power      | 0.0
$P_\mathrm{plant}^\mathrm{ref}$ | [p.u.] | `pref`    | Plant active-power reference           | 0.0
$f^\mathrm{ref}$                | [p.u.] | `freqref` | Frequency reference                    | 0.0
$Q_{\mathrm{ref},1}$            | [p.u.] | `qref1`   | Reactive-command reference of device 1 | 0.0
$Q_{\mathrm{ref},2}$            | [p.u.] | `qref2`   | Reactive-command reference of device 2 | 0.0
$Q_{\mathrm{ref},3}$            | [p.u.] | `qref3`   | Reactive-command reference of device 3 | 0.0
$Q_{\mathrm{ref},4}$            | [p.u.] | `qref4`   | Reactive-command reference of device 4 | 0.0
$Q_{\mathrm{ref},5}$            | [p.u.] | `qref5`   | Reactive-command reference of device 5 | 0.0
$Q_{\mathrm{ref},6}$            | [p.u.] | `qref6`   | Reactive-command reference of device 6 | 0.0
$P_{\mathrm{ref},1}$            | [p.u.] | `pref1`   | Active-command reference of device 1   | 0.0
$P_{\mathrm{ref},2}$            | [p.u.] | `pref2`   | Active-command reference of device 2   | 0.0
$P_{\mathrm{ref},3}$            | [p.u.] | `pref3`   | Active-command reference of device 3   | 0.0
$P_{\mathrm{ref},4}$            | [p.u.] | `pref4`   | Active-command reference of device 4   | 0.0
$P_{\mathrm{ref},5}$            | [p.u.] | `pref5`   | Active-command reference of device 5   | 0.0
$P_{\mathrm{ref},6}$            | [p.u.] | `pref6`   | Active-command reference of device 6   | 0.0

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
  V^\mathrm{meas} &\leftarrow V^\mathrm{ldc} \\
  V_\mathrm{reg} &\leftarrow E_C \\
  Q_\mathrm{comp} &\leftarrow K_c k_\mathrm{base}Q \\
  Q^\mathrm{meas} &\leftarrow k_\mathrm{base}Q \\
  P^\mathrm{meas} &\leftarrow k_\mathrm{base}P \\
  P_0 &\leftarrow P^\mathrm{meas} \\
  f^\mathrm{meas} &\leftarrow f \\
  Q_\mathrm{ref}^\mathrm{rl} &\leftarrow \text{clamp}(k_\mathrm{base}Q^\mathrm{ref};\, Q_\mathrm{ref}^{\min}, Q_\mathrm{ref}^{\max}) \\
  P_\mathrm{plant}^\mathrm{rl} &\leftarrow k_\mathrm{base}P_\mathrm{plant}^\mathrm{ref} \\
  P_\mathrm{pfr} &\leftarrow \dfrac{1}{\omega_0}\text{droop}(e_f; D_\mathrm{dn}, D_\mathrm{up}) \\
  P_\mathrm{sfr} &\leftarrow \dfrac{1}{\omega_0}\text{droop}(e_{f1}; D_\mathrm{dn1}, D_\mathrm{up1}) \\
  x_{QV}^\mathrm{PI} &\leftarrow Q^\mathrm{meas} - K_\mathrm{pqv}e_{QV}^\mathrm{lim} \\
  Q_{QV}^\mathrm{PI} &\leftarrow \text{clamp}(K_\mathrm{pqv}e_{QV}^\mathrm{lim} + x_{QV}^\mathrm{PI};\, L_\mathrm{pom}^{\min}, L_\mathrm{pom}^{\max}) \\
  Q_{\mathrm{t}4} &\leftarrow Q_{QV}^\mathrm{PI} \\
  Q^\mathrm{ext} &\leftarrow \begin{cases} \sum_k Q_{\mathrm{o},k} & s_\mathrm{volt} = 0 \\ \dfrac{\sum_k Q_{\mathrm{o},k}}{\sum_k w_{\mathrm{Q},k}} & s_\mathrm{volt} = 1 \end{cases} \\
  P^\mathrm{ext} &\leftarrow \sum_k P_{\mathrm{o},k} \\
  Q_\mathrm{ref0}, P_\mathrm{ref0} &\leftarrow Q^\mathrm{ext}, P^\mathrm{ext} \\
  Q^\mathrm{lag} &\leftarrow \dfrac{Q^\mathrm{ext}}{C_\mathrm{Q}} \\
  P^\mathrm{lag} &\leftarrow k_\mathrm{base}P^\mathrm{ext} \\
  x_Q^\mathrm{PI} &\leftarrow Q^\mathrm{lag} - s_\mathrm{QF}Q^\mathrm{set} - X_\mathrm{loss}\left[P_\Sigma^2 + (Q^\mathrm{set})^2\right] - K_\mathrm{p}e_Q^\mathrm{lim} \\
  Q^\mathrm{PI} &\leftarrow \text{clamp}(K_\mathrm{p}e_Q^\mathrm{lim} + x_Q^\mathrm{PI};\, L_\mathrm{XI}^{\min}, L_\mathrm{XI}^{\max}) \\
  x_P^\mathrm{PI} &\leftarrow P^\mathrm{lag} - s_\mathrm{FF}P_\Sigma - R_\mathrm{loss}\left[P_\Sigma^2 + (Q^\mathrm{set})^2\right] - K_\mathrm{pg}e_P^\mathrm{lim} \\
  P^\mathrm{PI} &\leftarrow \text{clamp}(K_\mathrm{pg}e_P^\mathrm{lim} + x_P^\mathrm{PI};\, L_\mathrm{PI}^{\min}, L_\mathrm{PI}^{\max})
\end{aligned}
```

A limited state starts within its limits.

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
`ppfr`  | [p.u.] | Primary frequency response         | $P_\mathrm{pfr}$ (component base)
`psfr`  | [p.u.] | Secondary frequency response       | $P_\mathrm{sfr}$ (component base)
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
