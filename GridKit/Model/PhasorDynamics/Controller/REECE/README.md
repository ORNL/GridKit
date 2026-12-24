# REECE

REECE is the WECC renewable energy electrical-control model REEC_E. It extends
[REECD](../REECD/README.md) with a local active-power control, a reactive-power
control that sets the current directly, and a separate current priority during
a voltage dip.

## Notes

- $T_\mathrm{hld}$, $T_\mathrm{hld2}$ and $T_\mathrm{blk}$ must be zero: the
  actions they time after a dip or a block are not modeled.
  $I_\mathrm{q}^\mathrm{frz}$ is then unused.
- With `QFlag` = 1 and `VFlag` = 0, `qext` is a terminal-voltage reference and
  takes no power-base conversion. `QVmin` and `QVmax` limit it and must then
  enclose the voltage. With `PfFlag` = 1, `qext` is the ratio of reactive to
  active power.
- The dip and block logic uses the filtered voltage $V_\mathrm{meas}$.
- The ramp limits act on $P_\mathrm{ref}$ through a tracking lag with the time
  constant $T_\mathrm{rl}$, ahead of the speed multiplier and the active-power
  control.
- Table points after the first with zero voltage and zero current are not used,
  and the last used current applies beyond them. A table of zeros leaves
  $I^{\max}$ as the limit.
- A negative current in the reactive table forces the reactive current to that
  value.
- The Governor Response Limits settings `Down Only` and `Fixed` are not
  applied.
- The rule $\text{sqrtramp}$ is defined in [Appendix A](#appendix-a-sqrtramp).
- The rating `MVABase` is not inherited from the converter.

## Block Diagram

![REECE electrical control block diagram](../../../../../docs/Figures/PhasorDynamics/REECE/diagram.png)

Figure 1: REECE electrical control model. Figure courtesy of the
[PowerWorld REECE model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20REEC_E.htm).

## Model Parameters

Symbol                       | Units     | JSON        | Description                                                   | Typical Value | Note
-----------------------------|-----------|-------------|---------------------------------------------------------------|---------------|--------------------------------------------------------------------------
$s_\mathrm{cmp}$             | [boolean] | `Vcmpflag`  | Voltage compensation flag                                     | `false`       | 0 reactive droop; 1 current compensation
$s_\mathrm{pf}$              | [boolean] | `PfFlag`    | Power-factor control flag                                     | `false`       | 0 `qext`; 1 power-factor control
$s_V$                        | [boolean] | `VFlag`     | Voltage control flag                                          | `false`       | 0 direct voltage reference; 1 reactive-power control
$M_Q$                        | [integer] | `QFlag`     | Reactive control selector                                     | 0             | 0 current lag; 1 voltage control; 2 reactive-power control of the current
$s_\mathrm{PE}$              | [boolean] | `PEflag`    | Active-power control flag                                     | `false`       | 0 open loop; 1 local control of the active power
$s_P$                        | [boolean] | `Pflag`     | Speed multiplier flag of the active-power reference           | `false`       | 1 multiplies by the generator speed
$s_\mathrm{PQ}$              | [boolean] | `Pqflag`    | Current priority flag                                         | `false`       | 0 reactive-current priority; 1 active-current priority
$s_\mathrm{PQ}^\mathrm{FRT}$ | [boolean] | `PqflagFRT` | Current priority flag during a voltage dip                    | `false`       | 0 reactive-current priority; 1 active-current priority
$S^\mathrm{base}$            | [MVA]     | `MVABase`   | Component power base                                          | 100.0         |
$V_\mathrm{dip}$             | [p.u.]    | `Vdip`      | Voltage below which the dip logic acts                        | 0.85          |
$V_\mathrm{up}$              | [p.u.]    | `Vup`       | Voltage above which the dip logic acts                        | 1.15          |
$T_\mathrm{rv}$              | [s]       | `Trv`       | Voltage filter time constant                                  | 0.02          |
$D_\mathrm{bd1}$             | [p.u.]    | `dbd1`      | Overvoltage deadband of the reactive-current injection        | -0.05         |
$D_\mathrm{bd2}$             | [p.u.]    | `dbd2`      | Undervoltage deadband of the reactive-current injection       | 0.05          |
$K_\mathrm{qv}$              | [p.u.]    | `kqv`       | Reactive-current injection gain                               | 2.0           |
$I_\mathrm{qinj}^{\max}$     | [p.u.]    | `Iqh1`      | Maximum reactive-current injection                            | 1.05          |
$I_\mathrm{qinj}^{\min}$     | [p.u.]    | `Iql1`      | Minimum reactive-current injection                            | -1.05         |
$V_\mathrm{ref0}$            | [p.u.]    | `Vref0`     | Voltage reference of the reactive-current injection           | 0.0           | 0 takes the initial terminal voltage
$I_\mathrm{q}^\mathrm{frz}$  | [p.u.]    | `Iqfrz`     | Reactive-current command after a dip                          | 0.0           | Unused with $T_\mathrm{hld} = 0$
$T_\mathrm{hld}$             | [s]       | `Thld`      | Duration of the constant reactive-current command after a dip | 0.0           | Must be 0
$T_\mathrm{hld2}$            | [s]       | `Thld2`     | Duration of the constant active-current limit after a dip     | 0.0           | Must be 0
$T_\mathrm{p}$               | [s]       | `Tp`        | Power filter time constant                                    | 0.05          |
$Q_V^{\max}$                 | [p.u.]    | `QVmax`     | Maximum reactive-power or voltage reference                   | 0.436         |
$Q_V^{\min}$                 | [p.u.]    | `QVmin`     | Minimum reactive-power or voltage reference                   | -0.436        |
$V^{\max}$                   | [p.u.]    | `Vmax`      | Maximum voltage reference                                     | 1.1           |
$V^{\min}$                   | [p.u.]    | `Vmin`      | Minimum voltage reference                                     | 0.9           |
$K_\mathrm{qp}$              | [p.u.]    | `Kqp`       | Reactive-power control proportional gain                      | 0.0           |
$K_\mathrm{qi}$              | [p.u./s]  | `Kqi`       | Reactive-power control integral gain                          | 0.1           |
$K_\mathrm{pp}$              | [p.u.]    | `Kpp`       | Active-power control proportional gain                        | 0.0           |
$K_\mathrm{pi}$              | [p.u./s]  | `Kpi`       | Active-power control integral gain                            | 1.0           |
$K_\mathrm{vp}$              | [p.u.]    | `Kvp`       | Voltage control proportional gain                             | 1.0           |
$K_\mathrm{vi}$              | [p.u./s]  | `Kvi`       | Voltage control integral gain                                 | 40.0          |
$V_\mathrm{ref1}$            | [p.u.]    | `Vref1`     | Bias of the direct voltage reference                          | 0.0           |
$T_\mathrm{iq}$              | [s]       | `Tiq`       | Reactive-current lag time constant                            | 0.02          |
$R_P^{\max}$                 | [p.u./s]  | `dPmax`     | Maximum active-power reference ramp rate                      | 99.0          | Component base
$R_P^{\min}$                 | [p.u./s]  | `dPmin`     | Minimum active-power reference ramp rate                      | -99.0         | Component base
$P^{\max}$                   | [p.u.]    | `Pmax`      | Maximum active-power order                                    | 1.12          |
$P^{\min}$                   | [p.u.]    | `Pmin`      | Minimum active-power order                                    | 0.0           |
$I^{\max}$                   | [p.u.]    | `Imax`      | Maximum converter current                                     | 1.3           |
$T_\mathrm{pord}$            | [s]       | `Tpord`     | Active-power order time constant                              | 0.02          |
$R_c$                        | [p.u.]    | `Rc`        | Current compensation resistance                               | 0.0           |
$X_c$                        | [p.u.]    | `Xc`        | Current compensation reactance                                | 0.0           |
$T_{r1}$                     | [s]       | `Tr1`       | Compensated voltage filter time constant                      | 0.02          |
$K_c$                        | [p.u.]    | `Kc`        | Reactive droop gain                                           | 0.0           |
$K_e$                        | [p.u.]    | `Ke`        | Scale of the negative active-current limit                    | 0.0           | 0 generator; up to 1 storage
$V_\mathrm{blkh}$            | [p.u.]    | `Vblkh`     | Voltage above which the converter is blocked                  | 2.0           |
$V_\mathrm{blkl}$            | [p.u.]    | `Vblkl`     | Voltage below which the converter is blocked                  | 0.0           | 0 disables the block
$T_\mathrm{blk}$             | [s]       | `Tblkdelay` | Release delay after a block                                   | 0.0           | Must be 0
$V_{\mathrm{q},1}$           | [p.u.]    | `Vq1`       | Voltage 1 of the reactive-current limit table                 | 0.0           |
$I_{\mathrm{q},1}^{\max}$    | [p.u.]    | `Iq1`       | Current 1 of the reactive-current limit table                 | 0.75          |
$V_{\mathrm{q},2}$           | [p.u.]    | `Vq2`       | Voltage 2 of the reactive-current limit table                 | 0.2           |
$I_{\mathrm{q},2}^{\max}$    | [p.u.]    | `Iq2`       | Current 2 of the reactive-current limit table                 | 0.75          |
$V_{\mathrm{q},3}$           | [p.u.]    | `Vq3`       | Voltage 3 of the reactive-current limit table                 | 0.5           |
$I_{\mathrm{q},3}^{\max}$    | [p.u.]    | `Iq3`       | Current 3 of the reactive-current limit table                 | 0.75          |
$V_{\mathrm{q},4}$           | [p.u.]    | `Vq4`       | Voltage 4 of the reactive-current limit table                 | 1.0           |
$I_{\mathrm{q},4}^{\max}$    | [p.u.]    | `Iq4`       | Current 4 of the reactive-current limit table                 | 0.75          |
$V_{\mathrm{q},5}$           | [p.u.]    | `Vq5`       | Voltage 5 of the reactive-current limit table                 | 0.0           |
$I_{\mathrm{q},5}^{\max}$    | [p.u.]    | `Iq5`       | Current 5 of the reactive-current limit table                 | 0.0           |
$V_{\mathrm{q},6}$           | [p.u.]    | `Vq6`       | Voltage 6 of the reactive-current limit table                 | 0.0           |
$I_{\mathrm{q},6}^{\max}$    | [p.u.]    | `Iq6`       | Current 6 of the reactive-current limit table                 | 0.0           |
$V_{\mathrm{q},7}$           | [p.u.]    | `Vq7`       | Voltage 7 of the reactive-current limit table                 | 0.0           |
$I_{\mathrm{q},7}^{\max}$    | [p.u.]    | `Iq7`       | Current 7 of the reactive-current limit table                 | 0.0           |
$V_{\mathrm{q},8}$           | [p.u.]    | `Vq8`       | Voltage 8 of the reactive-current limit table                 | 0.0           |
$I_{\mathrm{q},8}^{\max}$    | [p.u.]    | `Iq8`       | Current 8 of the reactive-current limit table                 | 0.0           |
$V_{\mathrm{q},9}$           | [p.u.]    | `Vq9`       | Voltage 9 of the reactive-current limit table                 | 0.0           |
$I_{\mathrm{q},9}^{\max}$    | [p.u.]    | `Iq9`       | Current 9 of the reactive-current limit table                 | 0.0           |
$V_{\mathrm{q},10}$          | [p.u.]    | `Vq10`      | Voltage 10 of the reactive-current limit table                | 0.0           |
$I_{\mathrm{q},10}^{\max}$   | [p.u.]    | `Iq10`      | Current 10 of the reactive-current limit table                | 0.0           |
$V_{\mathrm{p},1}$           | [p.u.]    | `Vp1`       | Voltage 1 of the active-current limit table                   | 0.2           |
$I_{\mathrm{p},1}^{\max}$    | [p.u.]    | `Ip1`       | Current 1 of the active-current limit table                   | 1.11          |
$V_{\mathrm{p},2}$           | [p.u.]    | `Vp2`       | Voltage 2 of the active-current limit table                   | 0.5           |
$I_{\mathrm{p},2}^{\max}$    | [p.u.]    | `Ip2`       | Current 2 of the active-current limit table                   | 1.11          |
$V_{\mathrm{p},3}$           | [p.u.]    | `Vp3`       | Voltage 3 of the active-current limit table                   | 0.75          |
$I_{\mathrm{p},3}^{\max}$    | [p.u.]    | `Ip3`       | Current 3 of the active-current limit table                   | 1.11          |
$V_{\mathrm{p},4}$           | [p.u.]    | `Vp4`       | Voltage 4 of the active-current limit table                   | 1.0           |
$I_{\mathrm{p},4}^{\max}$    | [p.u.]    | `Ip4`       | Current 4 of the active-current limit table                   | 1.11          |
$V_{\mathrm{p},5}$           | [p.u.]    | `Vp5`       | Voltage 5 of the active-current limit table                   | 0.0           |
$I_{\mathrm{p},5}^{\max}$    | [p.u.]    | `Ip5`       | Current 5 of the active-current limit table                   | 0.0           |
$V_{\mathrm{p},6}$           | [p.u.]    | `Vp6`       | Voltage 6 of the active-current limit table                   | 0.0           |
$I_{\mathrm{p},6}^{\max}$    | [p.u.]    | `Ip6`       | Current 6 of the active-current limit table                   | 0.0           |
$V_{\mathrm{p},7}$           | [p.u.]    | `Vp7`       | Voltage 7 of the active-current limit table                   | 0.0           |
$I_{\mathrm{p},7}^{\max}$    | [p.u.]    | `Ip7`       | Current 7 of the active-current limit table                   | 0.0           |
$V_{\mathrm{p},8}$           | [p.u.]    | `Vp8`       | Voltage 8 of the active-current limit table                   | 0.0           |
$I_{\mathrm{p},8}^{\max}$    | [p.u.]    | `Ip8`       | Current 8 of the active-current limit table                   | 0.0           |
$V_{\mathrm{p},9}$           | [p.u.]    | `Vp9`       | Voltage 9 of the active-current limit table                   | 0.0           |
$I_{\mathrm{p},9}^{\max}$    | [p.u.]    | `Ip9`       | Current 9 of the active-current limit table                   | 0.0           |
$V_{\mathrm{p},10}$          | [p.u.]    | `Vp10`      | Voltage 10 of the active-current limit table                  | 0.0           |
$I_{\mathrm{p},10}^{\max}$   | [p.u.]    | `Ip10`      | Current 10 of the active-current limit table                  | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{rv}, T_\mathrm{p}, T_\mathrm{iq}, T_\mathrm{pord}, T_{r1}\} \\
  S^\mathrm{base} &> 0 \\
  V_\mathrm{dip}, K_\mathrm{qv}, V_\mathrm{ref0}, K_\mathrm{qp}, K_\mathrm{qi}, K_\mathrm{pp}, K_\mathrm{pi}, K_\mathrm{vp}, K_\mathrm{vi}, K_e, V_\mathrm{blkl} &\ge 0 \\
  s_\mathrm{cmp}, s_\mathrm{pf}, s_V, s_\mathrm{PE}, s_P, s_\mathrm{PQ}, s_\mathrm{PQ}^\mathrm{FRT} &\in \{0, 1\} \\
  M_Q &\in \{0, 1, 2\} \\
  V_\mathrm{dip} &< V_\mathrm{up} \\
  D_\mathrm{bd1} &\le 0 \le D_\mathrm{bd2} \\
  I_\mathrm{qinj}^{\min} &\le I_\mathrm{qinj}^{\max} \\
  V^{\min} &< V^{\max} \\
  R_P^{\min} &< 0 < R_P^{\max} \\
  P^{\min} &< P^{\max} \\
  I^{\max} &> 0 \\
  T_\mathrm{hld} &= T_\mathrm{hld2} = T_\mathrm{blk} = 0 \\
  Q_V^{\min} &< Q_V^{\max} \\
  K_e &\le 1 \\
  V_\mathrm{blkl} &< V_\mathrm{blkh} \\
  V_{\mathrm{q},k} &< V_{\mathrm{q},k+1} \quad k = 1, \ldots, 9 \\
  V_{\mathrm{p},k} &< V_{\mathrm{p},k+1} \quad k = 1, \ldots, 9 \\
  I_{\mathrm{p},k}^{\max} &\ge 0 \quad k = 1, \ldots, 10
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  s_{Q1} &= \begin{cases} 1 & M_Q = 1 \\
  0 & \text{otherwise} \end{cases} \\
  s_{Q2} &= \begin{cases} 1 & M_Q = 2 \\
  0 & \text{otherwise} \end{cases} \\
  s_{QV} &= s_{Q1}s_V + s_{Q2} \\
  s_\mathrm{dir} &= s_{Q1}(1 - s_V) \\
  V_\mathrm{low} &= \begin{cases} V_\mathrm{blkl} & V_\mathrm{blkl} > 0 \\
  -1 & V_\mathrm{blkl} = 0 \end{cases} \\
  \epsilon_I &= 10^{-6} \\
  V_\mathrm{div} &= 0.01 \\
  T_\mathrm{rl} &= 0.01
\end{aligned}
```

## Model Ports

Name    | Port   | Init    | Description
--------|--------|---------|-------------------------------------------------------
`bus`   | Bus    | Known   | Terminal bus voltage
`speed` | Input  | Known   | Generator speed deviation
`pe`    | Input  | Known   | Active power of the converter; required
`qgen`  | Input  | Known   | Reactive power of the converter; required
`ir`    | Input  | Known   | Terminal current of the converter, real component
`ii`    | Input  | Known   | Terminal current of the converter, imaginary component
`paux`  | Input  | Known   | Auxiliary active-power signal
`qext`  | Input  | Unknown | Reactive-power reference
`pref`  | Input  | Unknown | Active-power reference
`iqcmd` | Output | Known   | Reactive-current command output; required
`ipcmd` | Output | Known   | Active-current command output; required

## Model Variables

### Internal Variables

#### Differential

Symbol            | Units  | Description                         | Note
------------------|--------|-------------------------------------|------------------------------------------------------------
$V_\mathrm{meas}$ | [p.u.] | Filtered terminal voltage           | State 1 in Fig. 1
$P_\mathrm{meas}$ | [p.u.] | Filtered electrical power           | State 2 in Fig. 1; component base
$x_\mathrm{PIQ}$  | [p.u.] | Reactive-power control integrator   | State 3 in Fig. 1; current on component base with $M_Q = 2$
$x_\mathrm{PIV}$  | [p.u.] | Voltage control integrator          | State 4 in Fig. 1; component base
$Q_V$             | [p.u.] | Lagged reactive-current command     | State 5 in Fig. 1; component base
$P_\mathrm{ord}$  | [p.u.] | Active-power order                  | State 6 in Fig. 1; component base
$V_\mathrm{comp}$ | [p.u.] | Filtered compensated voltage        | State 7 in Fig. 1
$x_\mathrm{PIP}$  | [p.u.] | Active-power control integrator     | State 8 in Fig. 1; component base
$P_\mathrm{rl}$   | [p.u.] | Rate-limited active-power reference | Component base

#### Algebraic

Symbol                      | Units  | Description                              | Note
----------------------------|--------|------------------------------------------|--------------------------------------------------
$I_\mathrm{qinj}$           | [p.u.] | Reactive-current injection               | Component base
$Q_\mathrm{ref}$            | [p.u.] | Selected reactive-power reference        | Component base; voltage with $s_\mathrm{dir} = 1$
$V_\mathrm{PIQ}$            | [p.u.] | Reactive-power control output            | Current on component base with $M_Q = 2$
$I_\mathrm{q}^\mathrm{VDL}$ | [p.u.] | Voltage-dependent reactive-current limit | VDLq in Fig. 1; component base
$I_\mathrm{p}^\mathrm{VDL}$ | [p.u.] | Voltage-dependent active-current limit   | VDLp in Fig. 1; component base
$I_\mathrm{circ}$           | [p.u.] | Current left on the current circle       | Component base
$I_\mathrm{q}^{\max}$       | [p.u.] | Reactive-current limit                   | Component base
$I_\mathrm{p}^{\max}$       | [p.u.] | Active-current limit                     | Component base
$I_\mathrm{qbase}$          | [p.u.] | Voltage control output                   | Component base
$I_\mathrm{q}^\mathrm{raw}$ | [p.u.] | Reactive current before the limit        | $I_\mathrm{qdesired}$ in Fig. 1; component base
$I_\mathrm{q}^\mathrm{cmd}$ | [p.u.] | Reactive-current command                 | System base; published through `iqcmd`
$I_\mathrm{p}^\mathrm{cmd}$ | [p.u.] | Active-current command                   | System base; published through `ipcmd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                                            | Note
-----------------|--------|--------------------------------------------------------|--------------------------------------------------------------------------------------------------------------------------------------------------
$V_r$            | [p.u.] | Terminal voltage, real component                       | Bus input
$V_i$            | [p.u.] | Terminal voltage, imaginary component                  | Bus input
$\omega$         | [p.u.] | Generator speed deviation                              | Signal port `speed`; $\omega_g = 1 + \omega$ in Fig. 1; required with $s_P = 1$
$P_\mathrm{e}$   | [p.u.] | Active power of the converter                          | Signal port `pe`; system base
$Q_\mathrm{gen}$ | [p.u.] | Reactive power of the converter                        | Signal port `qgen`; system base
$I_r$            | [p.u.] | Terminal current of the converter, real component      | Signal port `ir`; system base; Positive into the bus; required with $s_\mathrm{cmp} = 1$ and a nonzero $R_c$ or $X_c$
$I_i$            | [p.u.] | Terminal current of the converter, imaginary component | Signal port `ii`; system base; Positive into the bus; required with $s_\mathrm{cmp} = 1$ and a nonzero $R_c$ or $X_c$
$P_\mathrm{aux}$ | [p.u.] | Auxiliary active-power signal                          | Signal port `paux`; system base
$Q_\mathrm{ext}$ | [p.u.] | Reactive-power reference                               | Signal port `qext`; System base; terminal-voltage reference with $s_\mathrm{dir} = 1$; ratio of reactive to active power with $s_\mathrm{pf} = 1$
$P_\mathrm{ref}$ | [p.u.] | Active-power reference                                 | Signal port `pref`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`inside`](../../../../CommonMath.md#inside), [`linseg`](../../../../CommonMath.md#linear-segment), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum), [`outside`](../../../../CommonMath.md#outside).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  s_\mathrm{dip} &= \text{outside}(V_\mathrm{meas};\, V_\mathrm{dip}, V_\mathrm{up}) \\
  s_\mathrm{blk} &= \text{inside}(V_\mathrm{meas};\, V_\mathrm{low}, V_\mathrm{blkh}) \\
  V_\mathrm{meas}^\mathrm{safe} &= \text{max}(V_\mathrm{meas}, V_\mathrm{div}) \\
  V_\mathrm{ldc} &= \sqrt{(V_r - R_c k_\mathrm{base}I_r + X_c k_\mathrm{base}I_i)^2 + (V_i - R_c k_\mathrm{base}I_i - X_c k_\mathrm{base}I_r)^2} \\
  s_\mathrm{PQ}^\mathrm{act} &= s_\mathrm{PQ} + s_\mathrm{dip}(s_\mathrm{PQ}^\mathrm{FRT} - s_\mathrm{PQ}) \\
  I_\mathrm{q}^{\min} &= -\sqrt{(I_\mathrm{q}^{\max})^2 + \epsilon_I^2} \\
  L_Q^{\min} &= V^{\min} + s_{Q2}(I_\mathrm{q}^{\min} - V^{\min}) \\
  L_Q^{\max} &= V^{\max} + s_{Q2}(I_\mathrm{q}^{\max} - V^{\max}) \\
  e_Q &= s_{QV}(Q_\mathrm{ref} - k_\mathrm{base}Q_\mathrm{gen}) \\
  u_Q &= K_\mathrm{qp}e_Q + x_\mathrm{PIQ} \\
  e_\mathrm{PIV} &= s_{Q1}s_{QV}V_\mathrm{PIQ} + s_\mathrm{dir}\,\text{clamp}(Q_\mathrm{ref} + V_\mathrm{ref1};\, V^{\min}, V^{\max}) - s_{Q1}V_\mathrm{comp} \\
  u_V &= K_\mathrm{vp}e_\mathrm{PIV} + x_\mathrm{PIV} \\
  I_\mathrm{h} &= s_\mathrm{PQ}^\mathrm{act}k_\mathrm{base}I_\mathrm{p}^\mathrm{cmd} + (1 - s_\mathrm{PQ}^\mathrm{act})k_\mathrm{base}I_\mathrm{q}^\mathrm{cmd} \\
  P_\mathrm{ref}^\omega &= (1 + s_P\omega)P_\mathrm{rl} \\
  e_P &= s_\mathrm{PE}(P_\mathrm{ref}^\omega - P_\mathrm{meas}) \\
  u_P &= K_\mathrm{pp}e_P + x_\mathrm{PIP} \\
  P_\mathrm{in} &= s_\mathrm{PE}\,\text{clamp}(u_P;\, P^{\min}, P^{\max}) + (1 - s_\mathrm{PE})P_\mathrm{ref}^\omega
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_\mathrm{meas} + \dfrac{1}{T_\mathrm{rv}}(E_C - V_\mathrm{meas}) \\
  0 &= -\dot{P}_\mathrm{meas} + \dfrac{1}{T_\mathrm{p}}(k_\mathrm{base}P_\mathrm{e} - P_\mathrm{meas}) \\
  0 &= -\dot{x}_\mathrm{PIQ} + (1 - s_\mathrm{dip})\,\text{antiwindup}(u_Q, K_\mathrm{qi}e_Q;\, L_Q^{\min}, L_Q^{\max}) \\
  0 &= -\dot{x}_\mathrm{PIV} + (1 - s_\mathrm{dip})\,\text{antiwindup}(u_V, K_\mathrm{vi}e_\mathrm{PIV};\, I_\mathrm{q}^{\min}, I_\mathrm{q}^{\max}) \\
  0 &= -\dot{Q}_V + \dfrac{1}{T_\mathrm{iq}}(1 - s_{Q1} - s_{Q2})(1 - s_\mathrm{dip})\left(\dfrac{Q_\mathrm{ref}}{V_\mathrm{meas}^\mathrm{safe}} - Q_V\right) \\
  0 &= -\dot{P}_\mathrm{ord} + (1 - s_\mathrm{dip})\,\text{antiwindup}\left(P_\mathrm{ord}, \dfrac{1}{T_\mathrm{pord}}(P_\mathrm{in} - P_\mathrm{ord});\, P^{\min}, P^{\max}\right) \\
  0 &= -\dot{V}_\mathrm{comp} + \dfrac{1}{T_{r1}}\left[s_\mathrm{cmp}V_\mathrm{ldc} + (1 - s_\mathrm{cmp})(E_C + K_c k_\mathrm{base}Q_\mathrm{gen}) - V_\mathrm{comp}\right] \\
  0 &= -\dot{x}_\mathrm{PIP} + K_\mathrm{pi}\,\text{antiwindup}(u_P, e_P;\, P^{\min}, P^{\max}) \\
  0 &= -\dot{P}_\mathrm{rl} + \text{clamp}\left(\dfrac{1}{T_\mathrm{rl}}(k_\mathrm{base}P_\mathrm{ref} - P_\mathrm{rl});\, R_P^{\min}, R_P^{\max}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -I_\mathrm{qinj} + \text{clamp}\left(K_\mathrm{qv}\,\text{deadband2}(V_\mathrm{ref0} - V_\mathrm{meas};\, D_\mathrm{bd1}, D_\mathrm{bd2});\, I_\mathrm{qinj}^{\min}, I_\mathrm{qinj}^{\max}\right) \\
  0 &= -Q_\mathrm{ref} + \text{clamp}\left(\left(s_\mathrm{pf}P_\mathrm{meas} + (1 - s_\mathrm{pf})\left[s_\mathrm{dir} + (1 - s_\mathrm{dir})k_\mathrm{base}\right]\right)Q_\mathrm{ext};\, Q_V^{\min}, Q_V^{\max}\right) \\
  0 &= -V_\mathrm{PIQ} + \text{clamp}(u_Q;\, L_Q^{\min}, L_Q^{\max}) \\
  0 &= -I_\mathrm{q}^\mathrm{VDL} + I_{\mathrm{q},1}^{\max} + \sum_{k=1}^{9} \text{linseg}\left(V_\mathrm{meas};\, V_{\mathrm{q},k}, V_{\mathrm{q},k+1}, I_{\mathrm{q},k+1}^{\max} - I_{\mathrm{q},k}^{\max}\right) \\
  0 &= -I_\mathrm{p}^\mathrm{VDL} + I_{\mathrm{p},1}^{\max} + \sum_{k=1}^{9} \text{linseg}\left(V_\mathrm{meas};\, V_{\mathrm{p},k}, V_{\mathrm{p},k+1}, I_{\mathrm{p},k+1}^{\max} - I_{\mathrm{p},k}^{\max}\right) \\
  0 &= -I_\mathrm{circ} + \text{sqrtramp}\left((I^{\max} - I_\mathrm{h})(I^{\max} + I_\mathrm{h})\right) \\
  0 &= -I_\mathrm{q}^{\max} + s_\mathrm{blk}\,\text{min}\left(s_\mathrm{PQ}^\mathrm{act}I_\mathrm{circ} + (1 - s_\mathrm{PQ}^\mathrm{act})I^{\max}, I_\mathrm{q}^\mathrm{VDL}\right) \\
  0 &= -I_\mathrm{p}^{\max} + s_\mathrm{blk}\,\text{min}\left(s_\mathrm{PQ}^\mathrm{act}I^{\max} + (1 - s_\mathrm{PQ}^\mathrm{act})I_\mathrm{circ}, I_\mathrm{p}^\mathrm{VDL}\right) \\
  0 &= -I_\mathrm{qbase} + \text{clamp}(u_V;\, I_\mathrm{q}^{\min}, I_\mathrm{q}^{\max}) \\
  0 &= -I_\mathrm{q}^\mathrm{raw} + s_{Q1}I_\mathrm{qbase} + s_{Q2}V_\mathrm{PIQ} + (1 - s_{Q1} - s_{Q2})Q_V + I_\mathrm{qinj} \\
  0 &= -k_\mathrm{base} I_\mathrm{q}^\mathrm{cmd} + \text{clamp}(I_\mathrm{q}^\mathrm{raw};\, I_\mathrm{q}^{\min}, I_\mathrm{q}^{\max}) \\
  0 &= -k_\mathrm{base} I_\mathrm{p}^\mathrm{cmd} + \text{clamp}\left(\dfrac{1}{V_\mathrm{meas}^\mathrm{safe}}(P_\mathrm{ord} + k_\mathrm{base}P_\mathrm{aux});\, -K_e I_\mathrm{p}^{\max}, I_\mathrm{p}^{\max}\right)
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  V_r, V_i &\leftarrow \text{terminal bus voltage} \\
  I_\mathrm{q}^\mathrm{cmd} &\leftarrow \text{reactive-current command} \\
  I_\mathrm{p}^\mathrm{cmd} &\leftarrow \text{active-current command} \\
  \omega &\leftarrow \text{generator speed deviation or 0} \\
  P_\mathrm{e} &\leftarrow \text{active power of the converter} \\
  Q_\mathrm{gen} &\leftarrow \text{reactive power of the converter} \\
  I_r &\leftarrow \text{terminal current of the converter, real component or 0} \\
  I_i &\leftarrow \text{terminal current of the converter, imaginary component or 0} \\
  P_\mathrm{aux} &\leftarrow \text{auxiliary active-power signal or 0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  V_\mathrm{meas} &\leftarrow E_C \\
  P_\mathrm{meas} &\leftarrow k_\mathrm{base}P_\mathrm{e} \\
  V_\mathrm{ldc} &\leftarrow \sqrt{(V_r - R_c k_\mathrm{base}I_r + X_c k_\mathrm{base}I_i)^2 + (V_i - R_c k_\mathrm{base}I_i - X_c k_\mathrm{base}I_r)^2} \\
  V_\mathrm{comp} &\leftarrow s_\mathrm{cmp}V_\mathrm{ldc} + (1 - s_\mathrm{cmp})(E_C + K_c k_\mathrm{base}Q_\mathrm{gen}) \\
  V_\mathrm{ref0} &\leftarrow E_C \quad \text{if } V_\mathrm{ref0} = 0 \\
  I_\mathrm{qinj} &\leftarrow \text{clamp}\left(K_\mathrm{qv}\,\text{deadband2}(V_\mathrm{ref0} - V_\mathrm{meas};\, D_\mathrm{bd1}, D_\mathrm{bd2});\, I_\mathrm{qinj}^{\min}, I_\mathrm{qinj}^{\max}\right) \\
  s_\mathrm{blk} &\leftarrow \text{inside}(V_\mathrm{meas};\, V_\mathrm{low}, V_\mathrm{blkh}) \\
  I_\mathrm{h} &\leftarrow s_\mathrm{PQ}^\mathrm{act}k_\mathrm{base}I_\mathrm{p}^\mathrm{cmd} + (1 - s_\mathrm{PQ}^\mathrm{act})k_\mathrm{base}I_\mathrm{q}^\mathrm{cmd} \\
  I_\mathrm{circ} &\leftarrow \text{sqrtramp}\left((I^{\max} - I_\mathrm{h})(I^{\max} + I_\mathrm{h})\right) \\
  I_\mathrm{q}^\mathrm{VDL} &\leftarrow I_{\mathrm{q},1}^{\max} + \sum_{k=1}^{9} \text{linseg}\left(V_\mathrm{meas};\, V_{\mathrm{q},k}, V_{\mathrm{q},k+1}, I_{\mathrm{q},k+1}^{\max} - I_{\mathrm{q},k}^{\max}\right) \\
  I_\mathrm{p}^\mathrm{VDL} &\leftarrow I_{\mathrm{p},1}^{\max} + \sum_{k=1}^{9} \text{linseg}\left(V_\mathrm{meas};\, V_{\mathrm{p},k}, V_{\mathrm{p},k+1}, I_{\mathrm{p},k+1}^{\max} - I_{\mathrm{p},k}^{\max}\right) \\
  I_\mathrm{q}^{\max} &\leftarrow s_\mathrm{blk}\,\text{min}\left(s_\mathrm{PQ}^\mathrm{act}I_\mathrm{circ} + (1 - s_\mathrm{PQ}^\mathrm{act})I^{\max}, I_\mathrm{q}^\mathrm{VDL}\right) \\
  I_\mathrm{p}^{\max} &\leftarrow s_\mathrm{blk}\,\text{min}\left(s_\mathrm{PQ}^\mathrm{act}I^{\max} + (1 - s_\mathrm{PQ}^\mathrm{act})I_\mathrm{circ}, I_\mathrm{p}^\mathrm{VDL}\right) \\
  I_\mathrm{q}^{\min} &\leftarrow -\sqrt{(I_\mathrm{q}^{\max})^2 + \epsilon_I^2} \\
  I_\mathrm{q}^\mathrm{raw} &\leftarrow \text{clamp}^{-1}(k_\mathrm{base}I_\mathrm{q}^\mathrm{cmd};\, I_\mathrm{q}^{\min}, I_\mathrm{q}^{\max}) \\
  P_\mathrm{ord} &\leftarrow V_\mathrm{meas}^\mathrm{safe}\,\text{clamp}^{-1}(k_\mathrm{base}I_\mathrm{p}^\mathrm{cmd};\, -K_e I_\mathrm{p}^{\max}, I_\mathrm{p}^{\max}) - k_\mathrm{base}P_\mathrm{aux} \\
  I_\mathrm{q}^\mathrm{ctl} &\leftarrow I_\mathrm{q}^\mathrm{raw} - I_\mathrm{qinj} \\
  Q_\mathrm{ref} &\leftarrow \begin{cases} \text{clamp}^{-1}(V_\mathrm{comp};\, V^{\min}, V^{\max}) - V_\mathrm{ref1} & s_\mathrm{dir} = 1 \\ k_\mathrm{base}Q_\mathrm{gen} & s_{QV} = 1 \\ V_\mathrm{meas}^\mathrm{safe}I_\mathrm{q}^\mathrm{ctl} & \text{otherwise} \end{cases} \\
  Q_\mathrm{ref}^\mathrm{u} &\leftarrow \text{clamp}^{-1}(Q_\mathrm{ref};\, Q_V^{\min}, Q_V^{\max}) \\
  Q_V &\leftarrow (1 - s_{Q1} - s_{Q2})I_\mathrm{q}^\mathrm{ctl} \\
  x_\mathrm{PIQ} &\leftarrow \begin{cases} \text{clamp}^{-1}(I_\mathrm{q}^\mathrm{ctl};\, I_\mathrm{q}^{\min}, I_\mathrm{q}^{\max}) & s_{Q2} = 1 \\ \text{clamp}^{-1}(V_\mathrm{comp};\, V^{\min}, V^{\max}) & s_{Q1}s_{QV} = 1 \\ \text{clamp}(V_\mathrm{comp};\, V^{\min}, V^{\max}) & \text{otherwise} \end{cases} \\
  x_\mathrm{PIV} &\leftarrow s_{Q1}\,\text{clamp}^{-1}(I_\mathrm{q}^\mathrm{ctl};\, I_\mathrm{q}^{\min}, I_\mathrm{q}^{\max}) \\
  V_\mathrm{PIQ} &\leftarrow \text{clamp}(x_\mathrm{PIQ};\, L_Q^{\min}, L_Q^{\max}) \\
  I_\mathrm{qbase} &\leftarrow \text{clamp}(x_\mathrm{PIV};\, I_\mathrm{q}^{\min}, I_\mathrm{q}^{\max}) \\
  k_P &\leftarrow 1 + s_P\omega \\
  P_\mathrm{in} &\leftarrow P_\mathrm{ord} \\
  x_\mathrm{PIP} &\leftarrow \begin{cases} \text{clamp}^{-1}(P_\mathrm{in};\, P^{\min}, P^{\max}) & s_\mathrm{PE} = 1 \\ \text{clamp}(P_\mathrm{in};\, P^{\min}, P^{\max}) & s_\mathrm{PE} = 0 \end{cases} \\
  P_\mathrm{rl} &\leftarrow \dfrac{1}{k_P}\left[s_\mathrm{PE}P_\mathrm{meas} + (1 - s_\mathrm{PE})P_\mathrm{in}\right]
\end{aligned}
```

Initialization rejects a current command at or beyond its limit,
$P_\mathrm{ord}$ outside $[P^{\min}, P^{\max}]$ or $P_\mathrm{in}$ outside
$(P^{\min}, P^{\max})$ with $s_\mathrm{PE} = 1$, $Q_\mathrm{ref}$ outside
$(Q_V^{\min}, Q_V^{\max})$, $V_\mathrm{comp}$ outside $(V^{\min}, V^{\max})$
with $s_{Q1} = 1$, $I_\mathrm{q}^\mathrm{ctl}$ at or beyond its limits with
$M_Q > 0$, zero $P_\mathrm{e}$ with $s_\mathrm{pf} = 1$ and nonzero
$Q_\mathrm{ref}$, and nonpositive $k_P$.

### Output Initialization

```math
\begin{aligned}
  Q_\mathrm{ext} &\leftarrow \begin{cases} \dfrac{Q_\mathrm{ref}^\mathrm{u}}{P_\mathrm{meas}} & s_\mathrm{pf} = 1 \\ \dfrac{Q_\mathrm{ref}^\mathrm{u}}{s_\mathrm{dir} + (1 - s_\mathrm{dir})k_\mathrm{base}} & s_\mathrm{pf} = 0 \end{cases} \\
  P_\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}\left[P_\mathrm{rl} + T_\mathrm{rl}\,\text{clamp}^{-1}(0;\, R_P^{\min}, R_P^{\max})\right]
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor  | Units  | Description                       | Note
---------|--------|-----------------------------------|------------------------------------------------------------
`iqcmd`  | [p.u.] | Reactive-current command output   | $I_\mathrm{q}^\mathrm{cmd}$ (system base)
`ipcmd`  | [p.u.] | Active-current command output     | $I_\mathrm{p}^\mathrm{cmd}$ (system base)
`vmeas`  | [p.u.] | Filtered terminal voltage         | $V_\mathrm{meas}$
`pmeas`  | [p.u.] | Filtered electrical power         | $P_\mathrm{meas}$ (component base)
`vcomp`  | [p.u.] | Filtered compensated voltage      | $V_\mathrm{comp}$
`pord`   | [p.u.] | Active-power order                | $P_\mathrm{ord}$ (component base)
`qref`   | [p.u.] | Selected reactive-power reference | $Q_\mathrm{ref}$ (component base)
`sdip`   | [-]    | Voltage dip indicator             | $s_\mathrm{dip}$
`iqmax`  | [p.u.] | Reactive-current limit            | $I_\mathrm{q}^{\max}$ (component base)
`ipmax`  | [p.u.] | Active-current limit              | $I_\mathrm{p}^{\max}$ (component base)
`iqv`    | [p.u.] | Reactive-current injection        | $I_\mathrm{qinj}$ (component base)
`vqctrl` | [p.u.] | Reactive-power control output     | $V_\mathrm{PIQ}$ (current on component base with $M_Q = 2$)
`iqbase` | [p.u.] | Voltage control output            | $I_\mathrm{qbase}$ (component base)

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
