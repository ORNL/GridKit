# REECA

REECA is the WECC renewable energy electrical-control model REEC_A for
inverter-coupled resources. It sets the active- and reactive-current commands
of a generator/converter model, with voltage-dependent current limits and
reactive-current injection during a voltage dip.

## Notes

- $T_\mathrm{hld}$ and $T_\mathrm{hld2}$ must be zero: the actions they time
  after a dip are not modeled. $I_\mathrm{qinj}^\mathrm{frz}$ is then unused,
  and $I_\mathrm{p}^{\max}$ always follows the VDL2 table and the current
  circle.
- The reactive-current injection switches on and off through a 1 ms lag.
- The ramp limits act on the rate of $P_\mathrm{ord}$, as in
  [REECB](../REECB/README.md), whereas Fig. 1 draws them on $P_\mathrm{ref}$.
  They then also limit the changes of $P_\mathrm{ord}$ caused by the speed with
  `Pflag` = 1.
- With `QFlag` = 1 and `VFlag` = 0, `qext` is a terminal-voltage reference and
  takes no power-base conversion.
- Table points after the first with zero voltage and zero current are not used,
  and the last used current applies beyond them. A table of zeros leaves
  $I^{\max}$ as the limit.
- The Governor Response Limits settings `Down Only` and `Fixed` are not
  applied.
- The rule $\text{sqrtramp}$ is defined in [Appendix A](#appendix-a-sqrtramp).
- The rating `MVABase` is not inherited from the converter.

## Block Diagram

![REECA electrical control block diagram](../../../../../docs/Figures/PhasorDynamics/REECA/diagram.png)

Figure 1: REECA electrical control model. Figure courtesy of the
[PowerWorld REECA model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20REEC_A.htm).

## Model Parameters

Symbol                         | Units     | JSON      | Description                                               | Typical Value | Note
-------------------------------|-----------|-----------|-----------------------------------------------------------|---------------|-------------------------------------------------------
$s_\mathrm{pf}$                | [boolean] | `PfFlag`  | Power-factor control flag                                 | `false`       | 0 `qext`; 1 power-factor control
$s_V$                          | [boolean] | `VFlag`   | Voltage control flag                                      | `false`       | 0 direct voltage reference; 1 reactive-power control
$s_Q$                          | [boolean] | `QFlag`   | Reactive control flag                                     | `false`       | 0 current lag; 1 voltage control
$s_\mathrm{PQ}$                | [boolean] | `Pqflag`  | Current priority flag                                     | `false`       | 0 reactive-current priority; 1 active-current priority
$s_P$                          | [boolean] | `Pflag`   | Speed multiplier flag of the active-power reference       | `false`       | 1 multiplies by the generator speed
$V_\mathrm{dip}$               | [p.u.]    | `Vdip`    | Voltage below which the dip logic acts                    | 0.85          |
$V_\mathrm{up}$                | [p.u.]    | `Vup`     | Voltage above which the dip logic acts                    | 1.15          |
$T_\mathrm{rv}$                | [s]       | `Trv`     | Voltage filter time constant                              | 0.02          |
$D_\mathrm{bd1}$               | [p.u.]    | `dbd1`    | Overvoltage deadband of the reactive-current injection    | -0.05         |
$D_\mathrm{bd2}$               | [p.u.]    | `dbd2`    | Undervoltage deadband of the reactive-current injection   | 0.05          |
$K_\mathrm{qv}$                | [p.u.]    | `kqv`     | Reactive-current injection gain                           | 2.0           |
$I_\mathrm{qinj}^{\max}$       | [p.u.]    | `Iqh1`    | Maximum reactive-current injection                        | 1.05          |
$I_\mathrm{qinj}^{\min}$       | [p.u.]    | `Iql1`    | Minimum reactive-current injection                        | -1.05         |
$V_\mathrm{ref0}$              | [p.u.]    | `Vref0`   | Voltage reference of the reactive-current injection       | 0.0           | 0 takes the initial terminal voltage
$I_\mathrm{qinj}^\mathrm{frz}$ | [p.u.]    | `Iqfrz`   | Reactive-current injection after a dip                    | 0.0           | Unused with $T_\mathrm{hld} = 0$
$T_\mathrm{hld}$               | [s]       | `Thld`    | Duration of the reactive-current injection after a dip    | 0.0           | Must be 0
$T_\mathrm{hld2}$              | [s]       | `Thld2`   | Duration of the constant active-current limit after a dip | 0.0           | Must be 0
$T_\mathrm{p}$                 | [s]       | `Tp`      | Power filter time constant                                | 0.05          |
$Q^{\max}$                     | [p.u.]    | `Qmax`    | Maximum reactive power                                    | 0.436         |
$Q^{\min}$                     | [p.u.]    | `Qmin`    | Minimum reactive power                                    | -0.436        |
$V^{\max}$                     | [p.u.]    | `Vmax`    | Maximum voltage reference                                 | 1.1           |
$V^{\min}$                     | [p.u.]    | `Vmin`    | Minimum voltage reference                                 | 0.9           |
$K_\mathrm{qp}$                | [p.u.]    | `Kqp`     | Reactive-power control proportional gain                  | 0.0           |
$K_\mathrm{qi}$                | [p.u./s]  | `Kqi`     | Reactive-power control integral gain                      | 0.1           |
$K_\mathrm{vp}$                | [p.u.]    | `Kvp`     | Voltage control proportional gain                         | 1.0           |
$K_\mathrm{vi}$                | [p.u./s]  | `Kvi`     | Voltage control integral gain                             | 40.0          |
$V_\mathrm{ref1}$              | [p.u.]    | `Vref1`   | Bias of the direct voltage reference                      | 0.0           |
$T_\mathrm{iq}$                | [s]       | `Tiq`     | Reactive-current lag time constant                        | 0.02          |
$R_P^{\max}$                   | [p.u./s]  | `dPmax`   | Maximum active-power order ramp rate                      | 99.0          |
$R_P^{\min}$                   | [p.u./s]  | `dPmin`   | Minimum active-power order ramp rate                      | -99.0         |
$P^{\max}$                     | [p.u.]    | `Pmax`    | Maximum active-power order                                | 1.12          |
$P^{\min}$                     | [p.u.]    | `Pmin`    | Minimum active-power order                                | 0.0           |
$T_\mathrm{pord}$              | [s]       | `Tpord`   | Active-power order time constant                          | 0.02          |
$I^{\max}$                     | [p.u.]    | `Imax`    | Maximum converter current                                 | 1.3           |
$V_{\mathrm{q},1}$             | [p.u.]    | `vq1`     | Voltage 1 of the reactive-current limit table             | 0.0           |
$I_{\mathrm{q},1}^{\max}$      | [p.u.]    | `lq1`     | Current 1 of the reactive-current limit table             | 0.75          |
$V_{\mathrm{q},2}$             | [p.u.]    | `vq2`     | Voltage 2 of the reactive-current limit table             | 0.2           |
$I_{\mathrm{q},2}^{\max}$      | [p.u.]    | `lq2`     | Current 2 of the reactive-current limit table             | 0.75          |
$V_{\mathrm{q},3}$             | [p.u.]    | `vq3`     | Voltage 3 of the reactive-current limit table             | 0.5           |
$I_{\mathrm{q},3}^{\max}$      | [p.u.]    | `lq3`     | Current 3 of the reactive-current limit table             | 0.75          |
$V_{\mathrm{q},4}$             | [p.u.]    | `vq4`     | Voltage 4 of the reactive-current limit table             | 1.0           |
$I_{\mathrm{q},4}^{\max}$      | [p.u.]    | `lq4`     | Current 4 of the reactive-current limit table             | 0.75          |
$V_{\mathrm{p},1}$             | [p.u.]    | `vp1`     | Voltage 1 of the active-current limit table               | 0.2           |
$I_{\mathrm{p},1}^{\max}$      | [p.u.]    | `lp1`     | Current 1 of the active-current limit table               | 1.11          |
$V_{\mathrm{p},2}$             | [p.u.]    | `vp2`     | Voltage 2 of the active-current limit table               | 0.5           |
$I_{\mathrm{p},2}^{\max}$      | [p.u.]    | `lp2`     | Current 2 of the active-current limit table               | 1.11          |
$V_{\mathrm{p},3}$             | [p.u.]    | `vp3`     | Voltage 3 of the active-current limit table               | 0.75          |
$I_{\mathrm{p},3}^{\max}$      | [p.u.]    | `lp3`     | Current 3 of the active-current limit table               | 1.11          |
$V_{\mathrm{p},4}$             | [p.u.]    | `vp4`     | Voltage 4 of the active-current limit table               | 1.0           |
$I_{\mathrm{p},4}^{\max}$      | [p.u.]    | `lp4`     | Current 4 of the active-current limit table               | 1.11          |
$S^\mathrm{base}$              | [MVA]     | `MVABase` | Component power base                                      | 100.0         |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{rv}, T_\mathrm{p}, T_\mathrm{iq}, T_\mathrm{pord}\} \\
  S^\mathrm{base} &> 0 \\
  V_\mathrm{dip}, K_\mathrm{qv}, V_\mathrm{ref0}, K_\mathrm{qp}, K_\mathrm{qi}, K_\mathrm{vp}, K_\mathrm{vi} &\ge 0 \\
  s_\mathrm{pf}, s_V, s_Q, s_\mathrm{PQ}, s_P &\in \{0, 1\} \\
  V_\mathrm{dip} &< V_\mathrm{up} \\
  D_\mathrm{bd1} &\le 0 \le D_\mathrm{bd2} \\
  I_\mathrm{qinj}^{\min} &\le I_\mathrm{qinj}^{\max} \\
  T_\mathrm{hld} &= T_\mathrm{hld2} = 0 \\
  Q^{\min} &< Q^{\max} \\
  V^{\min} &< V^{\max} \\
  R_P^{\min} &< 0 < R_P^{\max} \\
  P^{\min} &< P^{\max} \\
  I^{\max} &> 0 \\
  V_{\mathrm{q},k} &< V_{\mathrm{q},k+1} \quad k = 1, \ldots, 3 \\
  V_{\mathrm{p},k} &< V_{\mathrm{p},k+1} \quad k = 1, \ldots, 3 \\
  I_{\mathrm{q},k}^{\max} &\ge 0 \quad k = 1, \ldots, 4 \\
  I_{\mathrm{p},k}^{\max} &\ge 0 \quad k = 1, \ldots, 4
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
  V_\mathrm{div} &= 0.01
\end{aligned}
```

## Model Ports

Name     | Port   | Init    | Description
---------|--------|---------|------------------------------------------
`bus`    | Bus    | Known   | Terminal bus voltage
`speed`  | Input  | Known   | Generator speed deviation
`pe`     | Input  | Known   | Active power of the converter; required
`qgen`   | Input  | Known   | Reactive power of the converter; required
`qext`   | Input  | Unknown | Reactive-power reference
`pfaref` | Input  | Unknown | Power-factor angle reference
`pref`   | Input  | Unknown | Active-power reference
`iqcmd`  | Output | Known   | Reactive-current command output; required
`ipcmd`  | Output | Known   | Active-current command output; required

## Model Variables

### Internal Variables

#### Differential

Symbol            | Units  | Description                       | Note
------------------|--------|-----------------------------------|----------------------------------
$V_\mathrm{meas}$ | [p.u.] | Filtered terminal voltage         | State 1 in Fig. 1
$P_\mathrm{meas}$ | [p.u.] | Filtered electrical power         | State 2 in Fig. 1; component base
$x_\mathrm{PIQ}$  | [p.u.] | Reactive-power control integrator | State 3 in Fig. 1
$x_\mathrm{PIV}$  | [p.u.] | Voltage control integrator        | State 4 in Fig. 1; component base
$Q_V$             | [p.u.] | Lagged reactive-current command   | State 5 in Fig. 1; component base
$P_\mathrm{ord}$  | [p.u.] | Active-power order                | State 6 in Fig. 1; component base
$I_\mathrm{qinj}$ | [p.u.] | Reactive-current injection        | Component base; 1 ms lag

#### Algebraic

Symbol                      | Units  | Description                              | Note
----------------------------|--------|------------------------------------------|--------------------------------------------------
$I_\mathrm{qv}$             | [p.u.] | Reactive-current injection candidate     | Component base
$Q_\mathrm{ref}$            | [p.u.] | Selected reactive-power reference        | Component base; voltage with $s_\mathrm{dir} = 1$
$V_\mathrm{PIQ}$            | [p.u.] | Reactive-power control output            |
$I_\mathrm{q}^\mathrm{VDL}$ | [p.u.] | Voltage-dependent reactive-current limit | VDL1 in Fig. 1; component base
$I_\mathrm{p}^\mathrm{VDL}$ | [p.u.] | Voltage-dependent active-current limit   | VDL2 in Fig. 1; component base
$I_\mathrm{circ}$           | [p.u.] | Current left on the current circle       | Component base
$I_\mathrm{q}^{\max}$       | [p.u.] | Reactive-current limit                   | Component base
$I_\mathrm{p}^{\max}$       | [p.u.] | Active-current limit                     | Component base
$I_\mathrm{qbase}$          | [p.u.] | Voltage control output                   | Component base
$I_\mathrm{q}^\mathrm{raw}$ | [p.u.] | Reactive current before the limit        | Component base
$I_\mathrm{q}^\mathrm{cmd}$ | [p.u.] | Reactive-current command                 | System base; published through `iqcmd`
$I_\mathrm{p}^\mathrm{cmd}$ | [p.u.] | Active-current command                   | System base; published through `ipcmd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol                          | Units  | Description                           | Note
--------------------------------|--------|---------------------------------------|--------------------------------------------------------------------------------------
$V_r$                           | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$                           | [p.u.] | Terminal voltage, imaginary component | Bus input
$\omega$                        | [p.u.] | Generator speed deviation             | Signal port `speed`; $\omega_g = 1 + \omega$ in Fig. 1; required with $s_P = 1$
$P_\mathrm{e}$                  | [p.u.] | Active power of the converter         | Signal port `pe`; system base
$Q_\mathrm{gen}$                | [p.u.] | Reactive power of the converter       | Signal port `qgen`; system base
$Q_\mathrm{ext}$                | [p.u.] | Reactive-power reference              | Signal port `qext`; System base; terminal-voltage reference with $s_\mathrm{dir} = 1$
$\phi_\mathrm{pf}^\mathrm{ref}$ | [rad]  | Power-factor angle reference          | Signal port `pfaref`
$P_\mathrm{ref}$                | [p.u.] | Active-power reference                | Signal port `pref`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`linseg`](../../../../CommonMath.md#linear-segment), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum), [`outside`](../../../../CommonMath.md#outside).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  s_\mathrm{dip} &= \text{outside}(E_C;\, V_\mathrm{dip}, V_\mathrm{up}) \\
  V_\mathrm{meas}^\mathrm{safe} &= \text{max}(V_\mathrm{meas}, V_\mathrm{div}) \\
  e_Q &= s_{QV}\left[\text{clamp}(Q_\mathrm{ref};\, Q^{\min}, Q^{\max}) - k_\mathrm{base}Q_\mathrm{gen}\right] \\
  u_Q &= K_\mathrm{qp}e_Q + x_\mathrm{PIQ} \\
  e_\mathrm{PIV} &= s_{QV}V_\mathrm{PIQ} + s_\mathrm{dir}\,\text{clamp}(Q_\mathrm{ref} + V_\mathrm{ref1};\, V^{\min}, V^{\max}) - s_Q V_\mathrm{meas} \\
  u_V &= K_\mathrm{vp}e_\mathrm{PIV} + x_\mathrm{PIV} \\
  I_\mathrm{h} &= s_\mathrm{PQ}k_\mathrm{base}I_\mathrm{p}^\mathrm{cmd} + (1 - s_\mathrm{PQ})k_\mathrm{base}I_\mathrm{q}^\mathrm{cmd} \\
  P_\mathrm{ref}^\omega &= (1 + s_P\omega)k_\mathrm{base}P_\mathrm{ref}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_\mathrm{meas} + \dfrac{1}{T_\mathrm{rv}}(E_C - V_\mathrm{meas}) \\
  0 &= -\dot{P}_\mathrm{meas} + \dfrac{1}{T_\mathrm{p}}(k_\mathrm{base}P_\mathrm{e} - P_\mathrm{meas}) \\
  0 &= -\dot{x}_\mathrm{PIQ} + (1 - s_\mathrm{dip})K_\mathrm{qi}\,\text{antiwindup}(u_Q, e_Q;\, V^{\min}, V^{\max}) \\
  0 &= -\dot{x}_\mathrm{PIV} + (1 - s_\mathrm{dip})\,\text{antiwindup}(u_V, K_\mathrm{vi}e_\mathrm{PIV};\, -I_\mathrm{q}^{\max}, I_\mathrm{q}^{\max}) \\
  0 &= -\dot{Q}_V + \dfrac{1}{T_\mathrm{iq}}(1 - s_Q)(1 - s_\mathrm{dip})\left(\dfrac{Q_\mathrm{ref}}{V_\mathrm{meas}^\mathrm{safe}} - Q_V\right) \\
  0 &= -\dot{P}_\mathrm{ord} + (1 - s_\mathrm{dip})\,\text{antiwindup}\left(P_\mathrm{ord}, \text{clamp}\left(\dfrac{1}{T_\mathrm{pord}}(P_\mathrm{ref}^\omega - P_\mathrm{ord});\, R_P^{\min}, R_P^{\max}\right);\, P^{\min}, P^{\max}\right) \\
  0 &= -\dot{I}_\mathrm{qinj} + \dfrac{1}{\epsilon_T}(s_\mathrm{dip}I_\mathrm{qv} - I_\mathrm{qinj})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -I_\mathrm{qv} + \text{clamp}\left(K_\mathrm{qv}\,\text{deadband2}(V_\mathrm{ref0} - V_\mathrm{meas};\, D_\mathrm{bd1}, D_\mathrm{bd2});\, I_\mathrm{qinj}^{\min}, I_\mathrm{qinj}^{\max}\right) \\
  0 &= -Q_\mathrm{ref} + s_\mathrm{pf}P_\mathrm{meas}\tan\phi_\mathrm{pf}^\mathrm{ref} + (1 - s_\mathrm{pf})\left[s_\mathrm{dir} + (1 - s_\mathrm{dir})k_\mathrm{base}\right]Q_\mathrm{ext} \\
  0 &= -V_\mathrm{PIQ} + \text{clamp}(u_Q;\, V^{\min}, V^{\max}) \\
  0 &= -I_\mathrm{q}^\mathrm{VDL} + I_{\mathrm{q},1}^{\max} + \sum_{k=1}^{3} \text{linseg}\left(V_\mathrm{meas};\, V_{\mathrm{q},k}, V_{\mathrm{q},k+1}, I_{\mathrm{q},k+1}^{\max} - I_{\mathrm{q},k}^{\max}\right) \\
  0 &= -I_\mathrm{p}^\mathrm{VDL} + I_{\mathrm{p},1}^{\max} + \sum_{k=1}^{3} \text{linseg}\left(V_\mathrm{meas};\, V_{\mathrm{p},k}, V_{\mathrm{p},k+1}, I_{\mathrm{p},k+1}^{\max} - I_{\mathrm{p},k}^{\max}\right) \\
  0 &= -I_\mathrm{circ} + \text{sqrtramp}\left((I^{\max} - I_\mathrm{h})(I^{\max} + I_\mathrm{h})\right) \\
  0 &= -I_\mathrm{q}^{\max} + \text{min}\left(s_\mathrm{PQ}I_\mathrm{circ} + (1 - s_\mathrm{PQ})I^{\max}, I_\mathrm{q}^\mathrm{VDL}\right) \\
  0 &= -I_\mathrm{p}^{\max} + \text{min}\left(s_\mathrm{PQ}I^{\max} + (1 - s_\mathrm{PQ})I_\mathrm{circ}, I_\mathrm{p}^\mathrm{VDL}\right) \\
  0 &= -I_\mathrm{qbase} + \text{clamp}(u_V;\, -I_\mathrm{q}^{\max}, I_\mathrm{q}^{\max}) \\
  0 &= -I_\mathrm{q}^\mathrm{raw} + s_Q I_\mathrm{qbase} + (1 - s_Q)Q_V + I_\mathrm{qinj} \\
  0 &= -k_\mathrm{base} I_\mathrm{q}^\mathrm{cmd} + \text{clamp}(I_\mathrm{q}^\mathrm{raw};\, -I_\mathrm{q}^{\max}, I_\mathrm{q}^{\max}) \\
  0 &= -k_\mathrm{base} I_\mathrm{p}^\mathrm{cmd} + \text{clamp}\left(\dfrac{P_\mathrm{ord}}{V_\mathrm{meas}^\mathrm{safe}};\, 0, I_\mathrm{p}^{\max}\right)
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
  Q_\mathrm{gen} &\leftarrow \text{reactive power of the converter}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  V_\mathrm{meas} &\leftarrow E_C \\
  P_\mathrm{meas} &\leftarrow k_\mathrm{base}P_\mathrm{e} \\
  V_\mathrm{ref0} &\leftarrow E_C \quad \text{if } V_\mathrm{ref0} = 0 \\
  I_\mathrm{qv} &\leftarrow \text{clamp}\left(K_\mathrm{qv}\,\text{deadband2}(V_\mathrm{ref0} - V_\mathrm{meas};\, D_\mathrm{bd1}, D_\mathrm{bd2});\, I_\mathrm{qinj}^{\min}, I_\mathrm{qinj}^{\max}\right) \\
  I_\mathrm{qinj} &\leftarrow s_\mathrm{dip}I_\mathrm{qv} \\
  I_\mathrm{h} &\leftarrow s_\mathrm{PQ}k_\mathrm{base}I_\mathrm{p}^\mathrm{cmd} + (1 - s_\mathrm{PQ})k_\mathrm{base}I_\mathrm{q}^\mathrm{cmd} \\
  I_\mathrm{circ} &\leftarrow \text{sqrtramp}\left((I^{\max} - I_\mathrm{h})(I^{\max} + I_\mathrm{h})\right) \\
  I_\mathrm{q}^\mathrm{VDL} &\leftarrow I_{\mathrm{q},1}^{\max} + \sum_{k=1}^{3} \text{linseg}\left(V_\mathrm{meas};\, V_{\mathrm{q},k}, V_{\mathrm{q},k+1}, I_{\mathrm{q},k+1}^{\max} - I_{\mathrm{q},k}^{\max}\right) \\
  I_\mathrm{p}^\mathrm{VDL} &\leftarrow I_{\mathrm{p},1}^{\max} + \sum_{k=1}^{3} \text{linseg}\left(V_\mathrm{meas};\, V_{\mathrm{p},k}, V_{\mathrm{p},k+1}, I_{\mathrm{p},k+1}^{\max} - I_{\mathrm{p},k}^{\max}\right) \\
  I_\mathrm{q}^{\max} &\leftarrow \text{min}\left(s_\mathrm{PQ}I_\mathrm{circ} + (1 - s_\mathrm{PQ})I^{\max}, I_\mathrm{q}^\mathrm{VDL}\right) \\
  I_\mathrm{p}^{\max} &\leftarrow \text{min}\left(s_\mathrm{PQ}I^{\max} + (1 - s_\mathrm{PQ})I_\mathrm{circ}, I_\mathrm{p}^\mathrm{VDL}\right) \\
  I_\mathrm{q}^\mathrm{raw} &\leftarrow \text{clamp}^{-1}(k_\mathrm{base}I_\mathrm{q}^\mathrm{cmd};\, -I_\mathrm{q}^{\max}, I_\mathrm{q}^{\max}) \\
  P_\mathrm{ord} &\leftarrow V_\mathrm{meas}^\mathrm{safe}\,\text{clamp}^{-1}(k_\mathrm{base}I_\mathrm{p}^\mathrm{cmd};\, 0, I_\mathrm{p}^{\max}) \\
  I_\mathrm{q}^\mathrm{ctl} &\leftarrow I_\mathrm{q}^\mathrm{raw} - I_\mathrm{qinj} \\
  Q_\mathrm{ref} &\leftarrow \begin{cases} V_\mathrm{meas}^\mathrm{safe}I_\mathrm{q}^\mathrm{ctl} & s_Q = 0 \\ \text{clamp}^{-1}(V_\mathrm{meas};\, V^{\min}, V^{\max}) - V_\mathrm{ref1} & s_\mathrm{dir} = 1 \\ \text{clamp}^{-1}(k_\mathrm{base}Q_\mathrm{gen};\, Q^{\min}, Q^{\max}) & s_{QV} = 1 \end{cases} \\
  Q_V &\leftarrow (1 - s_Q)I_\mathrm{q}^\mathrm{ctl} \\
  x_\mathrm{PIQ} &\leftarrow \begin{cases} \text{clamp}^{-1}(V_\mathrm{meas};\, V^{\min}, V^{\max}) & s_{QV} = 1 \\ \text{clamp}(V_\mathrm{meas};\, V^{\min}, V^{\max}) & s_{QV} = 0 \end{cases} \\
  x_\mathrm{PIV} &\leftarrow s_Q\,\text{clamp}^{-1}(I_\mathrm{q}^\mathrm{ctl};\, -I_\mathrm{q}^{\max}, I_\mathrm{q}^{\max}) \\
  V_\mathrm{PIQ} &\leftarrow \text{clamp}(x_\mathrm{PIQ};\, V^{\min}, V^{\max}) \\
  I_\mathrm{qbase} &\leftarrow \text{clamp}(x_\mathrm{PIV};\, -I_\mathrm{q}^{\max}, I_\mathrm{q}^{\max}) \\
  k_P &\leftarrow 1 + s_P\omega
\end{aligned}
```

Initialization rejects a current command at or beyond its limit,
$P_\mathrm{ord}$ outside $[P^{\min}, P^{\max}]$, $V_\mathrm{meas}$ outside
$(V^{\min}, V^{\max})$ or $|I_\mathrm{q}^\mathrm{ctl}|$ at or above
$I_\mathrm{q}^{\max}$ with $s_Q = 1$, $Q_\mathrm{gen}$ outside $(Q^{\min},
Q^{\max})$ with $s_{QV} = 1$, zero $P_\mathrm{e}$ with $s_\mathrm{pf} = 1$ and
nonzero $Q_\mathrm{ref}$, and nonpositive $k_P$.

### Output Initialization

```math
\begin{aligned}
  Q_\mathrm{ext} &\leftarrow \dfrac{Q_\mathrm{ref}}{s_\mathrm{dir} + (1 - s_\mathrm{dir})k_\mathrm{base}} \\
  \phi_\mathrm{pf}^\mathrm{ref} &\leftarrow \arctan\dfrac{Q_\mathrm{ref}}{P_\mathrm{meas}} \\
  P_\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}k_P}\left[P_\mathrm{ord} + T_\mathrm{pord}\,\text{clamp}^{-1}(0;\, R_P^{\min}, R_P^{\max})\right]
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor  | Units  | Description                          | Note
---------|--------|--------------------------------------|------------------------------------------
`iqcmd`  | [p.u.] | Reactive-current command output      | $I_\mathrm{q}^\mathrm{cmd}$ (system base)
`ipcmd`  | [p.u.] | Active-current command output        | $I_\mathrm{p}^\mathrm{cmd}$ (system base)
`vmeas`  | [p.u.] | Filtered terminal voltage            | $V_\mathrm{meas}$
`pmeas`  | [p.u.] | Filtered electrical power            | $P_\mathrm{meas}$ (component base)
`piq`    | [p.u.] | Reactive-power control integrator    | $x_\mathrm{PIQ}$
`piv`    | [p.u.] | Voltage control integrator           | $x_\mathrm{PIV}$ (component base)
`qv`     | [p.u.] | Lagged reactive-current command      | $Q_V$ (component base)
`pord`   | [p.u.] | Active-power order                   | $P_\mathrm{ord}$ (component base)
`qref`   | [p.u.] | Selected reactive-power reference    | $Q_\mathrm{ref}$ (component base)
`sdip`   | [-]    | Voltage dip indicator                | $s_\mathrm{dip}$
`iqmax`  | [p.u.] | Reactive-current limit               | $I_\mathrm{q}^{\max}$ (component base)
`ipmax`  | [p.u.] | Active-current limit                 | $I_\mathrm{p}^{\max}$ (component base)
`iqv`    | [p.u.] | Reactive-current injection candidate | $I_\mathrm{qv}$ (component base)
`vqctrl` | [p.u.] | Reactive-power control output        | $V_\mathrm{PIQ}$
`iqbase` | [p.u.] | Voltage control output               | $I_\mathrm{qbase}$ (component base)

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
