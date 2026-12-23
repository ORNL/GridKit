# REECC

REECC is the WECC renewable energy electrical-control model REEC_C for battery
energy storage. It sets the current commands of a generator/converter model
from reactive-power, voltage, and active-power references, and blocks charging
and discharging at the limits of the state of charge.

## Notes

- With `QFlag` = 1 and `VFlag` = 0, `qext` is a terminal-voltage reference and
  takes no power-base conversion.
- The state of charge changes from the start when $P_\mathrm{gen}$ is nonzero.
  It has no other effect until it reaches a limit.
- A VDL table with eight zeros is empty and leaves $I^{\max}$ as the limit.
  Other tables are constant beyond their end points.
- $V_\mathrm{ref1}$ of Fig. 1 is 0, as in PowerWorld.
- The Governor Response Limits settings `Down Only` and `Fixed` are not
  applied.
- The rule $\text{sqrtramp}$ is defined in [Appendix A](#appendix-a-sqrtramp).
- The rating `MVABase` is not inherited from the converter.

## Block Diagram

![REECC electrical control block diagram](../../../../../docs/Figures/PhasorDynamics/REECC/diagram.png)

Figure 1: REECC electrical control model. Figure courtesy of the
[PowerWorld REECC model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20REEC_C.htm).

## Model Parameters

Symbol                      | Units     | JSON      | Description                                         | Typical Value | Note
----------------------------|-----------|-----------|-----------------------------------------------------|---------------|-------------------------------------------------------
$s_\mathrm{pf}$             | [boolean] | `PfFlag`  | Power-factor control flag                           | `false`       | 0 `qext`; 1 power-factor control
$s_V$                       | [boolean] | `VFlag`   | Voltage control flag                                | `false`       | 0 direct voltage reference; 1 reactive-power control
$s_Q$                       | [boolean] | `QFlag`   | Reactive control flag                               | `false`       | 0 current lag; 1 voltage control
$s_\mathrm{pq}$             | [boolean] | `Pqflag`  | Current priority flag                               | `false`       | 0 reactive-current priority; 1 active-current priority
$V_\mathrm{dip}$            | [p.u.]    | `Vdip`    | Voltage below which the control states are frozen   | 0.85          |
$V_\mathrm{up}$             | [p.u.]    | `Vup`     | Voltage above which the control states are frozen   | 1.15          |
$T_\mathrm{rv}$             | [s]       | `Trv`     | Voltage filter time constant                        | 0.02          |
$D_1$                       | [p.u.]    | `dbd1`    | Lower deadband of the reactive-current injection    | -0.05         | Overvoltage side
$D_2$                       | [p.u.]    | `dbd2`    | Upper deadband of the reactive-current injection    | 0.05          | Undervoltage side
$K_\mathrm{qv}$             | [p.u.]    | `kqv`     | Reactive-current injection gain                     | 5.0           |
$I_{qh1}$                   | [p.u.]    | `Iqh1`    | Maximum reactive-current injection                  | 0.75          |
$I_{ql1}$                   | [p.u.]    | `Iql1`    | Minimum reactive-current injection                  | -0.75         |
$V_\mathrm{ref0}$           | [p.u.]    | `Vref0`   | Voltage reference of the reactive-current injection | 0.0           | 0 takes the initial terminal voltage
$T_\mathrm{p}$              | [s]       | `Tp`      | Power filter time constant                          | 0.02          |
$Q^{\max}$                  | [p.u.]    | `Qmax`    | Maximum reactive power                              | 0.436         |
$Q^{\min}$                  | [p.u.]    | `Qmin`    | Minimum reactive power                              | -0.436        |
$V^{\max}$                  | [p.u.]    | `Vmax`    | Maximum voltage reference                           | 1.1           |
$V^{\min}$                  | [p.u.]    | `Vmin`    | Minimum voltage reference                           | 0.9           |
$K_\mathrm{qp}$             | [p.u.]    | `Kqp`     | Reactive-power control proportional gain            | 0.0           |
$K_\mathrm{qi}$             | [p.u./s]  | `Kqi`     | Reactive-power control integral gain                | 0.1           |
$K_\mathrm{vp}$             | [p.u.]    | `Kvp`     | Voltage control proportional gain                   | 18.0          |
$K_\mathrm{vi}$             | [p.u./s]  | `Kvi`     | Voltage control integral gain                       | 5.0           |
$T_\mathrm{iq}$             | [s]       | `Tiq`     | Reactive-current lag time constant                  | 0.02          |
$R_P^{\max}$                | [p.u./s]  | `dPmax`   | Maximum active-power order ramp rate                | 99.0          |
$R_P^{\min}$                | [p.u./s]  | `dPmin`   | Minimum active-power order ramp rate                | -99.0         |
$P^{\max}$                  | [p.u.]    | `Pmax`    | Maximum active-power order                          | 1.0           |
$P^{\min}$                  | [p.u.]    | `Pmin`    | Minimum active-power order                          | -1.0          |
$T_\mathrm{pord}$           | [s]       | `Tpord`   | Active-power order time constant                    | 0.02          |
$I^{\max}$                  | [p.u.]    | `Imax`    | Maximum converter current                           | 1.3           |
$T_\mathrm{SOC}$            | [s]       | `T`       | Time from full to empty at rated power              | 3600.0        | 0 keeps the initial state of charge
$\mathrm{SOC}_\mathrm{ini}$ | [p.u.]    | `SOCini`  | Initial state of charge                             | 0.5           |
$\mathrm{SOC}^{\max}$       | [p.u.]    | `SOCmax`  | Maximum state of charge                             | 0.8           |
$\mathrm{SOC}^{\min}$       | [p.u.]    | `SOCmin`  | Minimum state of charge                             | 0.2           |
$V_{q1}$                    | [p.u.]    | `vq1`     | Voltage 1 of the reactive-current limit table       | 0.0           |
$I_{q1}$                    | [p.u.]    | `lq1`     | Current 1 of the reactive-current limit table       | 0.75          |
$V_{q2}$                    | [p.u.]    | `vq2`     | Voltage 2 of the reactive-current limit table       | 0.2           |
$I_{q2}$                    | [p.u.]    | `lq2`     | Current 2 of the reactive-current limit table       | 0.75          |
$V_{q3}$                    | [p.u.]    | `vq3`     | Voltage 3 of the reactive-current limit table       | 0.5           |
$I_{q3}$                    | [p.u.]    | `lq3`     | Current 3 of the reactive-current limit table       | 0.75          |
$V_{q4}$                    | [p.u.]    | `vq4`     | Voltage 4 of the reactive-current limit table       | 1.0           |
$I_{q4}$                    | [p.u.]    | `lq4`     | Current 4 of the reactive-current limit table       | 0.75          |
$V_{p1}$                    | [p.u.]    | `vp1`     | Voltage 1 of the active-current limit table         | 0.2           |
$I_{p1}$                    | [p.u.]    | `lp1`     | Current 1 of the active-current limit table         | 1.11          |
$V_{p2}$                    | [p.u.]    | `vp2`     | Voltage 2 of the active-current limit table         | 0.5           |
$I_{p2}$                    | [p.u.]    | `lp2`     | Current 2 of the active-current limit table         | 1.11          |
$V_{p3}$                    | [p.u.]    | `vp3`     | Voltage 3 of the active-current limit table         | 0.75          |
$I_{p3}$                    | [p.u.]    | `lp3`     | Current 3 of the active-current limit table         | 1.11          |
$V_{p4}$                    | [p.u.]    | `vp4`     | Voltage 4 of the active-current limit table         | 1.0           |
$I_{p4}$                    | [p.u.]    | `lp4`     | Current 4 of the active-current limit table         | 1.11          |
$S^\mathrm{base}$           | [MVA]     | `MVABase` | Component power base                                | 100.0         |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{rv}, T_\mathrm{p}, T_\mathrm{iq}, T_\mathrm{pord}\} \\
  S^\mathrm{base} &> 0 \\
  K_\mathrm{qv}, V_\mathrm{ref0}, K_\mathrm{qp}, K_\mathrm{qi}, K_\mathrm{vp}, K_\mathrm{vi}, T_\mathrm{SOC}, \mathrm{SOC}_\mathrm{ini}, \mathrm{SOC}^{\min}, I_{q1}, I_{q2}, I_{q3}, I_{q4}, I_{p1}, I_{p2}, I_{p3}, I_{p4} &\ge 0 \\
  s_\mathrm{pf}, s_V, s_Q, s_\mathrm{pq} &\in \{0, 1\} \\
  V_\mathrm{dip} &< V_\mathrm{up} \\
  D_1 &\le 0 \le D_2 \\
  I_{ql1} &\le I_{qh1} \\
  Q^{\min} &< Q^{\max} \\
  V^{\min} &< V^{\max} \\
  R_P^{\min} &< 0 < R_P^{\max} \\
  P^{\min} &< P^{\max} \\
  I^{\max} &> 0 \\
  \mathrm{SOC}^{\min} &\le \mathrm{SOC}_\mathrm{ini} \le \mathrm{SOC}^{\max}, \quad \mathrm{SOC}^{\min} < \mathrm{SOC}^{\max} \\
  V_{q1} &< V_{q2} < V_{q3} < V_{q4} \\
  V_{p1} &< V_{p2} < V_{p3} < V_{p4}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  s_{QV} &= s_Q s_V \\
  s_\mathrm{dir} &= s_Q(1 - s_V) \\
  k_\mathrm{SOC} &= \begin{cases} \dfrac{1}{T_\mathrm{SOC}} & T_\mathrm{SOC} > 0 \\
  0 & T_\mathrm{SOC} = 0 \end{cases} \\
  V_\mathrm{div} &= 0.01 \\
  (V_{qk}, I_{qk}) &\leftarrow (k - 1, I^{\max} + 1) \quad \text{for an empty table} \\
  (V_{pk}, I_{pk}) &\leftarrow (k - 1, I^{\max} + 1) \quad \text{for an empty table}
\end{aligned}
```

## Model Ports

Name     | Port   | Init    | Description
---------|--------|---------|--------------------------------------------
`bus`    | Bus    | Known   | Terminal bus voltage
`pe`     | Input  | Known   | Electrical power of the converter; required
`qgen`   | Input  | Known   | Reactive power of the converter; required
`paux`   | Input  | Known   | Auxiliary active-power signal
`qext`   | Input  | Unknown | Reactive-power reference
`pfaref` | Input  | Unknown | Power-factor angle reference
`pref`   | Input  | Unknown | Active-power reference
`iqcmd`  | Output | Known   | Reactive-current command output; required
`ipcmd`  | Output | Known   | Active-current command output; required

## Model Variables

### Internal Variables

#### Differential

Symbol           | Units  | Description                       | Note
-----------------|--------|-----------------------------------|----------------------------------
$V_M$            | [p.u.] | Filtered terminal voltage         | State 1 in Fig. 1
$P_M$            | [p.u.] | Filtered electrical power         | State 2 in Fig. 1; component base
$x_Q$            | [p.u.] | Reactive-power control integrator | State 3 in Fig. 1
$x_V$            | [p.u.] | Voltage control integrator        | State 4 in Fig. 1; component base
$I_{QV}$         | [p.u.] | Lagged reactive current           | State 5 in Fig. 1; component base
$P_\mathrm{ord}$ | [p.u.] | Active-power order                | State 6 in Fig. 1; component base
$x_\mathrm{SOC}$ | [p.u.] | Reduction of the state of charge  | State 7 in Fig. 1

#### Algebraic

Symbol              | Units  | Description                              | Note
--------------------|--------|------------------------------------------|--------------------------------------------------
$I_{q\mathrm{inj}}$ | [p.u.] | Reactive-current injection               | Component base
$Q_\mathrm{sel}$    | [p.u.] | Selected reactive-power reference        | Component base; voltage with $s_\mathrm{dir} = 1$
$e_Q$               | [p.u.] | Reactive-power error                     | Component base
$V_\mathrm{PI}$     | [p.u.] | Reactive-power control output            |
$e_V$               | [p.u.] | Voltage error                            |
$I_q^\mathrm{VDL}$  | [p.u.] | Voltage-dependent reactive-current limit | VDL1 in Fig. 1; component base
$I_p^\mathrm{VDL}$  | [p.u.] | Voltage-dependent active-current limit   | VDL2 in Fig. 1; component base
$I_\mathrm{circ}$   | [p.u.] | Current left on the current circle       | Component base
$I_q^{\max}$        | [p.u.] | Reactive-current limit                   | Component base
$I_p^{\max}$        | [p.u.] | Active-current limit                     | Component base
$I_q^\mathrm{raw}$  | [p.u.] | Reactive current before the limit        | Component base
$I_q^\mathrm{cmd}$  | [p.u.] | Reactive-current command                 | System base; published through `iqcmd`
$I_p^\mathrm{cmd}$  | [p.u.] | Active-current command                   | System base; published through `ipcmd`
$\mathrm{SOC}$      | [p.u.] | State of charge                          |

### External Variables

#### Differential

None.

#### Algebraic

Symbol              | Units  | Description                           | Note
--------------------|--------|---------------------------------------|--------------------------------------------------------------------------------------
$V_r$               | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$               | [p.u.] | Terminal voltage, imaginary component | Bus input
$P_\mathrm{e}$      | [p.u.] | Electrical power of the converter     | Signal port `pe`; system base; $P_\mathrm{gen}$ in Fig. 1
$Q_\mathrm{gen}$    | [p.u.] | Reactive power of the converter       | Signal port `qgen`; system base
$P^\mathrm{aux}$    | [p.u.] | Auxiliary active-power signal         | Signal port `paux`; system base
$Q_\mathrm{ext}$    | [p.u.] | Reactive-power reference              | Signal port `qext`; System base; terminal-voltage reference with $s_\mathrm{dir} = 1$
$\phi_\mathrm{ref}$ | [rad]  | Power-factor angle reference          | Signal port `pfaref`
$P^\mathrm{ref}$    | [p.u.] | Active-power reference                | Signal port `pref`; system base

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`below`](../../../../CommonMath.md#below), [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`inside`](../../../../CommonMath.md#inside), [`linseg`](../../../../CommonMath.md#linear-segment), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  s_\mathrm{dip} &= \text{inside}(E_C;\, V_\mathrm{dip}, V_\mathrm{up}) \\
  V_M^\mathrm{div} &= \text{max}(V_M, V_\mathrm{div}) \\
  u_Q &= K_\mathrm{qp}e_Q + x_Q \\
  u_V &= K_\mathrm{vp}e_V + x_V \\
  I_\mathrm{h} &= s_\mathrm{pq}k_\mathrm{base}I_p^\mathrm{cmd} + (1 - s_\mathrm{pq})k_\mathrm{base}I_q^\mathrm{cmd} \\
  c &= \mathrm{SOC}_\mathrm{ini} - x_\mathrm{SOC}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_M + \dfrac{1}{T_\mathrm{rv}}(E_C - V_M) \\
  0 &= -\dot{P}_M + \dfrac{1}{T_\mathrm{p}}(k_\mathrm{base}P_\mathrm{e} - P_M) \\
  0 &= -\dot{x}_Q + s_{QV}s_\mathrm{dip}K_\mathrm{qi}\,\text{antiwindup}(u_Q, e_Q;\, V^{\min}, V^{\max}) \\
  0 &= -\dot{x}_V + s_Q s_\mathrm{dip}\,\text{antiwindup}(u_V, K_\mathrm{vi}e_V;\, -I_q^{\max}, I_q^{\max}) \\
  0 &= -\dot{I}_{QV} + \dfrac{1}{T_\mathrm{iq}}(1 - s_Q)s_\mathrm{dip}\left(\dfrac{Q_\mathrm{sel}}{V_M^\mathrm{div}} - I_{QV}\right) \\
  0 &= -\dot{P}_\mathrm{ord} + s_\mathrm{dip}\,\text{antiwindup}\left(P_\mathrm{ord}, \text{clamp}\left(\dfrac{1}{T_\mathrm{pord}}(k_\mathrm{base}P^\mathrm{ref} - P_\mathrm{ord});\, R_P^{\min}, R_P^{\max}\right);\, P^{\min}, P^{\max}\right) \\
  0 &= -\dot{x}_\mathrm{SOC} + k_\mathrm{SOC}k_\mathrm{base}P_\mathrm{e}
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -I_{q\mathrm{inj}} + \text{clamp}\left(K_\mathrm{qv}\,\text{deadband2}(V_\mathrm{ref0} - V_M;\, D_1, D_2);\, I_{ql1}, I_{qh1}\right) \\
  0 &= -Q_\mathrm{sel} + s_\mathrm{pf}P_M\tan\phi_\mathrm{ref} + (1 - s_\mathrm{pf})\left[s_\mathrm{dir} + (1 - s_\mathrm{dir})k_\mathrm{base}\right]Q_\mathrm{ext} \\
  0 &= -e_Q + s_{QV}\left[\text{clamp}(Q_\mathrm{sel};\, Q^{\min}, Q^{\max}) - k_\mathrm{base}Q_\mathrm{gen}\right] \\
  0 &= -V_\mathrm{PI} + \text{clamp}(u_Q;\, V^{\min}, V^{\max}) \\
  0 &= -e_V + s_{QV}V_\mathrm{PI} + s_\mathrm{dir}\,\text{clamp}(Q_\mathrm{sel};\, V^{\min}, V^{\max}) - s_Q V_M \\
  0 &= -I_q^\mathrm{VDL} + I_{q1} + \sum_{k=1}^{3} \text{linseg}(V_M;\, V_{qk}, V_{q,k+1}, I_{q,k+1} - I_{qk}) \\
  0 &= -I_p^\mathrm{VDL} + I_{p1} + \sum_{k=1}^{3} \text{linseg}(V_M;\, V_{pk}, V_{p,k+1}, I_{p,k+1} - I_{pk}) \\
  0 &= -I_\mathrm{circ} + \text{sqrtramp}\left((I^{\max} - I_\mathrm{h})(I^{\max} + I_\mathrm{h})\right) \\
  0 &= -I_q^{\max} + \text{min}\left(s_\mathrm{pq}I_\mathrm{circ} + (1 - s_\mathrm{pq})I^{\max}, I_q^\mathrm{VDL}\right) \\
  0 &= -I_p^{\max} + \text{min}\left(s_\mathrm{pq}I^{\max} + (1 - s_\mathrm{pq})I_\mathrm{circ}, I_p^\mathrm{VDL}\right) \\
  0 &= -I_q^\mathrm{raw} + s_Q\,\text{clamp}(u_V;\, -I_q^{\max}, I_q^{\max}) + (1 - s_Q)I_{QV} + I_{q\mathrm{inj}} \\
  0 &= -k_\mathrm{base} I_q^\mathrm{cmd} + \text{clamp}(I_q^\mathrm{raw};\, -I_q^{\max}, I_q^{\max}) \\
  0 &= -k_\mathrm{base} I_p^\mathrm{cmd} + \text{clamp}\left(\dfrac{1}{V_M^\mathrm{div}}(P_\mathrm{ord} + k_\mathrm{base}P^\mathrm{aux});\, -I_p^{\max}\,\text{below}(c;\, \mathrm{SOC}^{\max}), I_p^{\max}\,\text{above}(c;\, \mathrm{SOC}^{\min})\right) \\
  0 &= -\mathrm{SOC} + \text{clamp}(c;\, \mathrm{SOC}^{\min}, \mathrm{SOC}^{\max})
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  V_r, V_i &\leftarrow \text{terminal bus voltage} \\
  I_q^\mathrm{cmd} &\leftarrow \text{reactive-current command} \\
  I_p^\mathrm{cmd} &\leftarrow \text{active-current command} \\
  P_\mathrm{e} &\leftarrow \text{electrical power of the converter} \\
  Q_\mathrm{gen} &\leftarrow \text{reactive power of the converter} \\
  P^\mathrm{aux} &\leftarrow \text{auxiliary active-power signal or 0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  V_M &\leftarrow E_C \\
  P_M &\leftarrow k_\mathrm{base}P_\mathrm{e} \\
  x_\mathrm{SOC} &\leftarrow 0 \\
  \mathrm{SOC} &\leftarrow \text{clamp}(\mathrm{SOC}_\mathrm{ini};\, \mathrm{SOC}^{\min}, \mathrm{SOC}^{\max}) \\
  V_\mathrm{ref0} &\leftarrow E_C \quad \text{if } V_\mathrm{ref0} = 0 \\
  I_{q\mathrm{inj}} &\leftarrow \text{clamp}\left(K_\mathrm{qv}\,\text{deadband2}(V_\mathrm{ref0} - V_M;\, D_1, D_2);\, I_{ql1}, I_{qh1}\right) \\
  I_\mathrm{h} &\leftarrow s_\mathrm{pq}k_\mathrm{base}I_p^\mathrm{cmd} + (1 - s_\mathrm{pq})k_\mathrm{base}I_q^\mathrm{cmd} \\
  I_\mathrm{circ} &\leftarrow \text{sqrtramp}\left((I^{\max} - I_\mathrm{h})(I^{\max} + I_\mathrm{h})\right) \\
  I_q^\mathrm{VDL} &\leftarrow I_{q1} + \sum_{k=1}^{3} \text{linseg}(V_M;\, V_{qk}, V_{q,k+1}, I_{q,k+1} - I_{qk}) \\
  I_p^\mathrm{VDL} &\leftarrow I_{p1} + \sum_{k=1}^{3} \text{linseg}(V_M;\, V_{pk}, V_{p,k+1}, I_{p,k+1} - I_{pk}) \\
  I_q^{\max} &\leftarrow \text{min}\left(s_\mathrm{pq}I_\mathrm{circ} + (1 - s_\mathrm{pq})I^{\max}, I_q^\mathrm{VDL}\right) \\
  I_p^{\max} &\leftarrow \text{min}\left(s_\mathrm{pq}I^{\max} + (1 - s_\mathrm{pq})I_\mathrm{circ}, I_p^\mathrm{VDL}\right) \\
  I_q^\mathrm{raw} &\leftarrow \text{clamp}^{-1}(k_\mathrm{base}I_q^\mathrm{cmd};\, -I_q^{\max}, I_q^{\max}) \\
  P_\mathrm{ord} &\leftarrow V_M^\mathrm{div}\,\text{clamp}^{-1}(k_\mathrm{base}I_p^\mathrm{cmd};\, I_p^\mathrm{lo}, I_p^\mathrm{hi}) - k_\mathrm{base}P^\mathrm{aux} \\
  I_q^\mathrm{ctl} &\leftarrow I_q^\mathrm{raw} - I_{q\mathrm{inj}} \\
  Q_\mathrm{sel} &\leftarrow \begin{cases} V_M^\mathrm{div}I_q^\mathrm{ctl} & s_Q = 0 \\ \text{clamp}^{-1}(V_M;\, V^{\min}, V^{\max}) & s_\mathrm{dir} = 1 \\ \text{clamp}^{-1}(k_\mathrm{base}Q_\mathrm{gen};\, Q^{\min}, Q^{\max}) & s_{QV} = 1 \end{cases} \\
  I_{QV} &\leftarrow (1 - s_Q)I_q^\mathrm{ctl} \\
  x_Q &\leftarrow s_{QV}\,\text{clamp}^{-1}(V_M;\, V^{\min}, V^{\max}) \\
  x_V &\leftarrow s_Q\,\text{clamp}^{-1}(I_q^\mathrm{ctl};\, -I_q^{\max}, I_q^{\max}) \\
  e_Q &\leftarrow 0 \\
  V_\mathrm{PI} &\leftarrow \text{clamp}(x_Q;\, V^{\min}, V^{\max}) \\
  e_V &\leftarrow 0
\end{aligned}
```

The limits $I_p^\mathrm{hi}$ and $I_p^\mathrm{lo}$ are the two active-current
limits of the $I_p^\mathrm{cmd}$ equation at $\mathrm{SOC}_\mathrm{ini}$.

Initialization rejects a current command at or beyond its limit,
$P_\mathrm{ord}$ outside $[P^{\min}, P^{\max}]$, $V_M$ outside $(V^{\min},
V^{\max})$ or $|I_q^\mathrm{ctl}|$ at or above $I_q^{\max}$ with $s_Q = 1$,
$Q_\mathrm{gen}$ outside $(Q^{\min}, Q^{\max})$ with $s_{QV} = 1$, and zero
$P_\mathrm{e}$ with $s_\mathrm{pf} = 1$ and nonzero $Q_\mathrm{sel}$.

### Output Initialization

```math
\begin{aligned}
  Q_\mathrm{ext} &\leftarrow \dfrac{Q_\mathrm{sel}}{s_\mathrm{dir} + (1 - s_\mathrm{dir})k_\mathrm{base}} \\
  \phi_\mathrm{ref} &\leftarrow \arctan\dfrac{Q_\mathrm{sel}}{P_M} \\
  P^\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}\left[P_\mathrm{ord} + T_\mathrm{pord}\,\text{clamp}^{-1}(0;\, R_P^{\min}, R_P^{\max})\right]
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor | Units  | Description                     | Note
--------|--------|---------------------------------|----------------------------------
`iqcmd` | [p.u.] | Reactive-current command output | $I_q^\mathrm{cmd}$ (system base)
`ipcmd` | [p.u.] | Active-current command output   | $I_p^\mathrm{cmd}$ (system base)
`pord`  | [p.u.] | Active-power order              | $P_\mathrm{ord}$ (component base)
`soc`   | [p.u.] | State of charge                 | $\mathrm{SOC}$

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
