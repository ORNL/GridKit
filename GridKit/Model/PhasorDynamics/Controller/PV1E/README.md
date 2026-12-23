# PV1E

PV1E is the electrical control of the [PV1G](../../Converter/PV1G/README.md)
photovoltaic converter, with a plant reactive-power controller, cascaded
reactive-power and voltage integrators, and a converter current limit.

## Notes

- Connect `ipcmd` and `iqcmd` to the PV1G inputs of the same name, and `pelec`
  and `qgen` to the PV1G outputs `pbranch` and `qbranch`. Set `mva` to the PV1G
  value.
- `qref` is $Q_\mathrm{ref}$ of Fig. 1 with `varflg` = 0 and the external
  $Q_\mathrm{ord}$ with `varflg` = -1. References that the flags do not select
  have no effect.
- The regulated voltage $V_\mathrm{reg}$ is the terminal voltage and
  $Q_\mathrm{input}$ is `qgen`. The compensating reactances `Xc` and `Xqd` are
  omitted.
- Fig. 1 does not give the sign of $V_\mathrm{qd}$. It is subtracted, so the
  voltage reference falls as the reactive power rises.
- `Viqlim` is applied as a constant limit because its voltage dependence is not
  published.
- The reactive-current state follows its moving limits through a 1 ms lag.

## Block Diagram

![PV1E electrical control block diagram](../../../../../docs/Figures/PhasorDynamics/PV1E/diagram.png)

Figure 1: PV1E electrical control model. Figure courtesy of the
[PowerWorld PV1E model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20PV1E.htm).

## Model Parameters

Symbol                 | Units     | JSON     | Description                                        | Typical Value | Note
-----------------------|-----------|----------|----------------------------------------------------|---------------|-------------------------------------------------------------------
$S^\mathrm{base}$      | [MVA]     | `mva`    | Component power base                               | 100.0         |
$M_\mathrm{var}$       | [integer] | `varflg` | Reactive-power order selector                      | 1             | 1 plant controller; 0 `pfaflg` selects; -1 external order
$K_\mathrm{qi}$        | [p.u./s]  | `Kqi`    | Reactive-power control integral gain               | 0.1           |
$K_\mathrm{vi}$        | [p.u./s]  | `Kvi`    | Voltage control integral gain                      | 40.0          |
$V^{\max}$             | [p.u.]    | `Vmax`   | Maximum voltage reference                          | 1.1           |
$V^{\min}$             | [p.u.]    | `Vmin`   | Minimum voltage reference                          | 0.9           |
$Q^{\max}$             | [p.u.]    | `Qmax`   | Maximum reactive-power command                     | 0.436         |
$Q^{\min}$             | [p.u.]    | `Qmin`   | Minimum reactive-power command                     | -0.436        |
$T_r$                  | [s]       | `Tr`     | Voltage measurement lag time constant              | 0.02          |
$T_c$                  | [s]       | `Tc`     | Reactive-power order lag time constant             | 0.15          |
$K_\mathrm{pv}$        | [p.u.]    | `Kpv`    | Regulator proportional gain                        | 18.0          |
$K_\mathrm{iv}$        | [p.u./s]  | `Kiv`    | Regulator integral gain                            | 5.0           |
$s_\mathrm{pfa}$       | [boolean] | `pfaflg` | Power-factor flag                                  | `false`       | 0 regulates the reactive power; 1 regulates the power-factor angle
$K_N$                  | [p.u.]    | `Fn`     | Scaling gain                                       | 1.0           |
$T_v$                  | [s]       | `Tv`     | Proportional-path time constant                    | 0.05          |
$T_p$                  | [s]       | `Tpwr`   | Power measurement time constant                    | 0.05          |
$I_p^\mathrm{hl}$      | [p.u.]    | `Iphl`   | Hard limit on active current                       | 1.11          |
$I_q^\mathrm{hl}$      | [p.u.]    | `Iqhl`   | Hard limit on reactive current                     | 1.11          |
$s_\mathrm{PQ}$        | [boolean] | `Pqflag` | Current priority flag                              | `false`       | 0 reactive-current priority; 1 active-current priority
$K_\mathrm{qd}$        | [p.u.]    | `Kqd`    | Reactive-power droop gain                          | 0.0           |
$T_\mathrm{lpqd}$      | [s]       | `Tlpqd`  | Reactive-power droop time constant                 | 5.0           |
$V_\mathrm{er}^{\min}$ | [p.u.]    | `VerMn`  | Minimum voltage error                              | -0.1          |
$V_\mathrm{er}^{\max}$ | [p.u.]    | `VerMx`  | Maximum voltage error                              | 0.1           |
$V_\mathrm{frz}$       | [p.u.]    | `Vfrz`   | Voltage below which the plant controller is frozen | 0.7           |
$I^{\max}$             | [p.u.]    | `ImaxTD` | Maximum temperature-dependent converter current    | 1.7           |
$I_q^\mathrm{v}$       | [p.u.]    | `Viqlim` | Maximum voltage-dependent reactive current         | 1.6           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_r, T_c, T_v, T_p, T_\mathrm{lpqd}\} \\
  S^\mathrm{base} &> 0 \\
  V_\mathrm{frz} &\ge 0 \\
  s_\mathrm{pfa}, s_\mathrm{PQ} &\in \{0, 1\} \\
  M_\mathrm{var} &\in \{-1, 0, 1\} \\
  V^{\min} &< V^{\max} \\
  Q^{\min} &< Q^{\max} \\
  V_\mathrm{er}^{\min} &< 0 < V_\mathrm{er}^{\max} \\
  I_p^\mathrm{hl}, I_q^\mathrm{hl}, I^{\max}, I_q^\mathrm{v} &> 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  s_\mathrm{var} &= \begin{cases} 1 & M_\mathrm{var} = 1 \\
  0 & \text{otherwise} \end{cases} \\
  s_\phi &= \begin{cases} s_\mathrm{pfa} & M_\mathrm{var} = 0 \\
  0 & \text{otherwise} \end{cases} \\
  s_Q &= 1 - s_\mathrm{var} - s_\phi \\
  I_q^\mathrm{fix} &= \min(I_q^\mathrm{hl}, I_q^\mathrm{v}, I^{\max}) \\
  I_p^\mathrm{fix} &= \min(I_p^\mathrm{hl}, I^{\max}) \\
  V_T^{\min} &= 0.01
\end{aligned}
```

## Model Ports

Name     | Port   | Init    | Description
---------|--------|---------|------------------------------------------
`bus`    | Bus    | Known   | Terminal bus voltage
`pelec`  | Input  | Known   | Active power of the converter; required
`qgen`   | Input  | Known   | Reactive power of the converter; required
`vref`   | Input  | Unknown | Plant voltage reference
`qref`   | Input  | Unknown | Reactive-power reference
`pfaref` | Input  | Unknown | Power-factor angle reference
`pref`   | Input  | Unknown | Active-power reference
`ipcmd`  | Output | Known   | Active-current command; required
`iqcmd`  | Output | Known   | Reactive-current command; required

## Model Variables

### Internal Variables

#### Differential

Symbol           | Units  | Description                                     | Note
-----------------|--------|-------------------------------------------------|----------------------------------
$V_\mathrm{ref}$ | [p.u.] | Voltage reference of the reactive-power control | State 1 in Fig. 1
$I_q$            | [p.u.] | Reactive-current integrator                     | State 2 in Fig. 1; component base
$x_P$            | [p.u.] | Regulator proportional path                     | State 3 in Fig. 1; component base
$V_M$            | [p.u.] | Filtered terminal voltage                       | State 4 in Fig. 1
$x_I$            | [p.u.] | Regulator integrator                            | State 5 in Fig. 1; component base
$Q_\mathrm{ord}$ | [p.u.] | Plant reactive-power order                      | State 6 in Fig. 1; component base
$P_M$            | [p.u.] | Filtered active power                           | State 7 in Fig. 1; component base
$V_\mathrm{qd}$  | [p.u.] | Reactive-power droop                            | State 8 in Fig. 1

#### Algebraic

Symbol             | Units  | Description                         | Note
-------------------|--------|-------------------------------------|---------------------------------------
$e_V$              | [p.u.] | Limited voltage error               |
$Q^\mathrm{cmd}$   | [p.u.] | Reactive-power command              | Component base
$I_\mathrm{rem}$   | [p.u.] | Remaining current on the other axis | Component base
$I_q^{\max}$       | [p.u.] | Maximum reactive current            | Component base
$I_p^{\max}$       | [p.u.] | Maximum active current              | Component base
$I_p^\mathrm{cmd}$ | [p.u.] | Active-current command              | System base; published through `ipcmd`
$I_q^\mathrm{cmd}$ | [p.u.] | Reactive-current command            | System base; published through `iqcmd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol              | Units  | Description                           | Note
--------------------|--------|---------------------------------------|------------------------------------------------------------
$V_r$               | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$               | [p.u.] | Terminal voltage, imaginary component | Bus input
$P_\mathrm{e}$      | [p.u.] | Active power of the converter         | Signal port `pelec`; system base
$Q^\mathrm{gen}$    | [p.u.] | Reactive power of the converter       | Signal port `qgen`; system base
$V_\mathrm{rfq}$    | [p.u.] | Plant voltage reference               | Signal port `vref`
$Q^\mathrm{ref}$    | [p.u.] | Reactive-power reference              | Signal port `qref`; system base
$\phi^\mathrm{ref}$ | [rad]  | Power-factor angle reference          | Signal port `pfaref`
$P^\mathrm{ref}$    | [p.u.] | Active-power reference                | Signal port `pref`; system base; $P_\mathrm{ord}$ in Fig. 1

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  I_p &= k_\mathrm{base} I_p^\mathrm{cmd} \\
  I_\mathrm{pr} &= \text{clamp}\left(I_q + s_\mathrm{PQ}(I_p - I_q);\, -I^{\max}, I^{\max}\right) \\
  s_\mathrm{frz} &= \text{above}(E_C;\, V_\mathrm{frz})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_\mathrm{ref} + \text{antiwindup}\left(V_\mathrm{ref}, K_\mathrm{qi}(Q^\mathrm{cmd} - k_\mathrm{base} Q^\mathrm{gen});\, V^{\min}, V^{\max}\right) \\
  0 &= -\dot{I}_q + \text{min}\left(\text{max}\left(K_\mathrm{vi}(V_\mathrm{ref} - E_C), -\dfrac{1}{\epsilon_T}(I_q^{\max} + I_q)\right), \dfrac{1}{\epsilon_T}(I_q^{\max} - I_q)\right) \\
  0 &= -\dot{x}_P + \dfrac{s_\mathrm{frz}}{T_v}(K_\mathrm{pv} K_N e_V - x_P) \\
  0 &= -\dot{V}_M + \dfrac{1}{T_r}(E_C - V_M) \\
  0 &= -\dot{x}_I + s_\mathrm{var} s_\mathrm{frz} K_\mathrm{iv} K_N e_V \\
  0 &= -\dot{Q}_\mathrm{ord} + \dfrac{1}{T_c}\left[\text{clamp}(x_I + x_P;\, Q^{\min}, Q^{\max}) - Q_\mathrm{ord}\right] \\
  0 &= -\dot{P}_M + \dfrac{1}{T_p}(k_\mathrm{base} P_\mathrm{e} - P_M) \\
  0 &= -\dot{V}_\mathrm{qd} + \dfrac{1}{T_\mathrm{lpqd}}(K_\mathrm{qd} k_\mathrm{base} Q^\mathrm{gen} - V_\mathrm{qd})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + \text{clamp}(V_\mathrm{rfq} - V_M - V_\mathrm{qd};\, V_\mathrm{er}^{\min}, V_\mathrm{er}^{\max}) \\
  0 &= -Q^\mathrm{cmd} + \text{clamp}\left(s_\mathrm{var} Q_\mathrm{ord} + s_\phi P_M\tan\phi^\mathrm{ref} + s_Q k_\mathrm{base} Q^\mathrm{ref};\, Q^{\min}, Q^{\max}\right) \\
  0 &= -I_\mathrm{rem} + \sqrt{\text{max}\left((I^{\max})^2 - I_\mathrm{pr}^2, 0\right)} \\
  0 &= -I_q^{\max} + I_q^\mathrm{fix} + s_\mathrm{PQ}\left[\text{min}(I_\mathrm{rem}, I_q^\mathrm{fix}) - I_q^\mathrm{fix}\right] \\
  0 &= -I_p^{\max} + I_p^\mathrm{fix} + (1 - s_\mathrm{PQ})\left[\text{min}(I_\mathrm{rem}, I_p^\mathrm{fix}) - I_p^\mathrm{fix}\right] \\
  0 &= -k_\mathrm{base} I_p^\mathrm{cmd} + \text{min}\left(\dfrac{k_\mathrm{base} P^\mathrm{ref}}{\text{max}(E_C, V_T^{\min})}, I_p^{\max}\right) \\
  0 &= -k_\mathrm{base} I_q^\mathrm{cmd} + I_q
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  V_r, V_i &\leftarrow \text{terminal bus voltage} \\
  I_p^\mathrm{cmd} &\leftarrow \text{active-current command} \\
  I_q^\mathrm{cmd} &\leftarrow \text{reactive-current command} \\
  P_\mathrm{e} &\leftarrow \text{active power of the converter} \\
  Q^\mathrm{gen} &\leftarrow \text{reactive power of the converter}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  I_p &\leftarrow k_\mathrm{base} I_p^\mathrm{cmd} \\
  I_q &\leftarrow k_\mathrm{base} I_q^\mathrm{cmd} \\
  I_\mathrm{rem} &\leftarrow \sqrt{\text{max}\left((I^{\max})^2 - I_\mathrm{pr}^2, 0\right)} \\
  I_q^{\max} &\leftarrow I_q^\mathrm{fix} + s_\mathrm{PQ}\left[\text{min}(I_\mathrm{rem}, I_q^\mathrm{fix}) - I_q^\mathrm{fix}\right] \\
  I_p^{\max} &\leftarrow I_p^\mathrm{fix} + (1 - s_\mathrm{PQ})\left[\text{min}(I_\mathrm{rem}, I_p^\mathrm{fix}) - I_p^\mathrm{fix}\right] \\
  V_\mathrm{ref} &\leftarrow E_C \\
  V_M &\leftarrow E_C \\
  P_M &\leftarrow k_\mathrm{base} P_\mathrm{e} \\
  V_\mathrm{qd} &\leftarrow K_\mathrm{qd} k_\mathrm{base} Q^\mathrm{gen} \\
  Q^\mathrm{cmd} &\leftarrow k_\mathrm{base} Q^\mathrm{gen} \\
  Q_\mathrm{ord} &\leftarrow \text{clamp}^{-1}(Q^\mathrm{cmd};\, Q^{\min}, Q^{\max}) \\
  x_I &\leftarrow \text{clamp}^{-1}(Q_\mathrm{ord};\, Q^{\min}, Q^{\max}) \\
  x_P &\leftarrow 0 \\
  e_V &\leftarrow 0
\end{aligned}
```

Initialization rejects $I_p$, $I_q$, $Q^\mathrm{cmd}$, $Q_\mathrm{ord}$, or
$E_C$ outside its limits, and a zero $P_M$ with power-factor control.

### Output Initialization

```math
\begin{aligned}
  V_\mathrm{rfq} &\leftarrow V_M + V_\mathrm{qd} + \text{clamp}^{-1}(0;\, V_\mathrm{er}^{\min}, V_\mathrm{er}^{\max}) \\
  Q^\mathrm{ref} &\leftarrow \dfrac{s_Q}{k_\mathrm{base}} Q_\mathrm{ord} \\
  \phi^\mathrm{ref} &\leftarrow s_\phi\tan^{-1}\dfrac{Q_\mathrm{ord}}{P_M} \\
  P^\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}\,\text{max}(E_C, V_T^{\min})\,\text{min}^{-1}(I_p; I_p^{\max})
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor | Units  | Description               | Note
--------|--------|---------------------------|----------------------------------
`ipcmd` | [p.u.] | Active-current command    | $I_p^\mathrm{cmd}$ (system base)
`iqcmd` | [p.u.] | Reactive-current command  | $I_q^\mathrm{cmd}$ (system base)
`qcmd`  | [p.u.] | Reactive-power command    | $Q^\mathrm{cmd}$ (component base)
`vmeas` | [p.u.] | Filtered terminal voltage | $V_M$
