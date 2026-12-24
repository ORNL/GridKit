# WT4E

WT4E is the electrical control of a full-converter (type 4) wind turbine. It
sets the current commands of WT4G from a selectable reactive-power control, the
power order of WT4T, and a converter current limit.

## Notes

- `varflg` selects the reactive command: 1 the plant voltage control, -1 the
  order `qext` of a separate plant controller (listed by PowerWorld but not
  drawn), 0 the power-factor angle or the constant reactive power by `pfaflg`.
  References of the modes not selected are ignored.
- `pord` comes from WT4T.
- The commands go to WT4G.
- The current limit takes a voltage-dependent reactive limit $I_q^V$ that falls
  from $I_{q0}^V$ at zero voltage to $Q^{\max}$ at 1 p.u., as in WT4E1.
- The reactive-current state follows its moving limits through a 1 ms lag.
- The regulated voltage is the terminal voltage.
- The rule $\text{sqrtramp}$ is defined in [Appendix A](#appendix-a-sqrtramp).
- The rating `mva` is not inherited from the converter.

## Block Diagram

![WT4E electrical control block diagram](../../../../../docs/Figures/PhasorDynamics/WT4E/diagram.png)

Figure 1: WT4E electrical control model. Figure courtesy of the
[PowerWorld WT4E model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20WT4E.htm).

## Model Parameters

Symbol                 | Units     | JSON     | Description                                              | Typical Value | Note
-----------------------|-----------|----------|----------------------------------------------------------|---------------|----------------------------------------------------------------------------------------------------
$S^\mathrm{base}$      | [MVA]     | `mva`    | Component power base                                     | 100.0         |
$M_\mathrm{var}$       | [integer] | `varflg` | Reactive control selector                                | 1             | 1: plant voltage control; 0: power factor or constant reactive power; -1: separate plant controller
$K_\mathrm{QI}$        | [1/s]     | `Kqi`    | Reactive-power control gain                              | 0.1           |
$K_\mathrm{VI}$        | [1/s]     | `Kvi`    | Terminal voltage control gain                            | 40.0          |
$V^{\max}$             | [p.u.]    | `Vmax`   | Maximum terminal voltage reference                       | 1.1           |
$V^{\min}$             | [p.u.]    | `Vmin`   | Minimum terminal voltage reference                       | 0.9           |
$Q^{\max}$             | [p.u.]    | `Qmax`   | Maximum reactive power                                   | 0.436         |
$Q^{\min}$             | [p.u.]    | `Qmin`   | Minimum reactive power                                   | -0.436        |
$T_R$                  | [s]       | `Tr`     | Voltage sensor time constant                             | 0.02          |
$T_C$                  | [s]       | `Tc`     | Lag between the plant controller and the turbine         | 0.15          |
$K_\mathrm{PV}$        | [p.u.]    | `Kpv`    | Plant regulator proportional gain                        | 18.0          |
$K_\mathrm{IV}$        | [p.u./s]  | `Kiv`    | Plant regulator integral gain                            | 5.0           |
$s_\mathrm{pf}$        | [boolean] | `pfaflg` | Power-factor control flag                                | `false`       | Used when `varflg` is 0
$f_N$                  | [p.u.]    | `Fn`     | Fraction of turbines on line                             | 1.0           |
$T_V$                  | [s]       | `Tv`     | Proportional path time constant                          | 0.05          |
$T_\mathrm{PWR}$       | [s]       | `Tpwr`   | Power filter time constant of the power-factor control   | 0.05          |
$I_p^\mathrm{hl}$      | [p.u.]    | `Iphl`   | Hard active-current limit                                | 1.11          |
$I_q^\mathrm{hl}$      | [p.u.]    | `Iqhl`   | Hard reactive-current limit                              | 1.11          |
$s_\mathrm{pq}$        | [boolean] | `Pqflag` | Current priority flag                                    | `false`       | 0 reactive-current priority; 1 active-current priority
$I_\mathrm{TD}^{\max}$ | [p.u.]    | `ImaxTD` | Temperature-dependent converter current limit            | 1.7           |
$I_{q0}^V$             | [p.u.]    | `Viqlim` | Voltage-dependent reactive-current limit at zero voltage | 1.6           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_C, T_V, T_\mathrm{PWR}\} \\
  S^\mathrm{base} &> 0 \\
  K_\mathrm{QI}, K_\mathrm{PV}, K_\mathrm{IV} &\ge 0 \\
  s_\mathrm{pf}, s_\mathrm{pq} &\in \{0, 1\} \\
  M_\mathrm{var} &\in \{-1, 0, 1\} \\
  K_\mathrm{VI} &> 0 \\
  f_N &> 0 \\
  V^{\min} &< V^{\max} \\
  Q^{\max} &> \max(0, Q^{\min}) \\
  I_p^\mathrm{hl}, I_q^\mathrm{hl} &> 0 \\
  I_\mathrm{TD}^{\max}, I_{q0}^V &> 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  s_1 &= \begin{cases} 1 & M_\mathrm{var} = 1 \\
  0 & \text{otherwise} \end{cases} \\
  s_{-1} &= \begin{cases} 1 & M_\mathrm{var} = -1 \\
  0 & \text{otherwise} \end{cases} \\
  s_\phi &= (1 - s_1 - s_{-1})s_\mathrm{pf} \\
  s_0 &= (1 - s_1 - s_{-1})(1 - s_\mathrm{pf}) \\
  V_\mathrm{div} &= 0.01
\end{aligned}
```

## Model Ports

Name     | Port   | Init  | Description
---------|--------|-------|----------------------------------------------------
`bus`    | Bus    | Known | Terminal bus voltage
`pelec`  | Input  | Known | Electrical power; required
`qelec`  | Input  | Known | Reactive power of the generator; required
`vref`   | Input  | Known | Plant voltage reference
`qref`   | Input  | Known | Reactive-power reference
`pfaref` | Input  | Known | Power-factor angle reference
`qext`   | Input  | Known | Reactive-power order of a separate plant controller
`pord`   | Input  | Known | Active-power order
`iqcmd`  | Output | Known | Reactive-current command output; required
`ipcmd`  | Output | Known | Active-current command output; required

## Model Variables

### Internal Variables

#### Differential

Symbol           | Units  | Description                         | Note
-----------------|--------|-------------------------------------|----------------------------------
$V_Q$            | [p.u.] | Terminal voltage reference          | State 1 in Fig. 1
$I_q$            | [p.u.] | Terminal voltage control integrator | State 2 in Fig. 1; component base
$x_\mathrm{PV}$  | [p.u.] | Plant regulator proportional path   | State 3 in Fig. 1; component base
$V_M$            | [p.u.] | Filtered terminal voltage           | State 4 in Fig. 1
$x_\mathrm{IV}$  | [p.u.] | Plant regulator integrator          | State 5 in Fig. 1; component base
$Q_\mathrm{ord}$ | [p.u.] | Plant reactive-power order          | State 6 in Fig. 1; component base
$P_M$            | [p.u.] | Filtered electrical power           | State 7 in Fig. 1; component base

#### Algebraic

Symbol             | Units  | Description                        | Note
-------------------|--------|------------------------------------|---------------------------------------
$Q_\mathrm{cmd}$   | [p.u.] | Limited reactive-power command     | Component base
$I_\mathrm{circ}$  | [p.u.] | Current left on the current circle | Component base
$I_q^{\max}$       | [p.u.] | Reactive-current limit             | Component base
$I_p^{\max}$       | [p.u.] | Active-current limit               | Component base
$I_q^\mathrm{cmd}$ | [p.u.] | Reactive-current command           | System base; published through `iqcmd`
$I_p^\mathrm{cmd}$ | [p.u.] | Active-current command             | System base; published through `ipcmd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol              | Units  | Description                                         | Note
--------------------|--------|-----------------------------------------------------|--------------------------------------------------------------
$V_r$               | [p.u.] | Terminal voltage, real component                    | Bus input
$V_i$               | [p.u.] | Terminal voltage, imaginary component               | Bus input
$P_\mathrm{e}$      | [p.u.] | Electrical power                                    | Signal port `pelec`; system base
$Q_\mathrm{e}$      | [p.u.] | Reactive power of the generator                     | Signal port `qelec`; system base; $Q_\mathrm{elec}$ in Fig. 1
$V_\mathrm{ref}$    | [p.u.] | Plant voltage reference                             | Signal port `vref`; $V_\mathrm{RFQ}$ in Fig. 1
$Q_\mathrm{ref}$    | [p.u.] | Reactive-power reference                            | Signal port `qref`; system base
$\phi_\mathrm{ref}$ | [rad]  | Power-factor angle reference                        | Signal port `pfaref`
$Q_\mathrm{ext}$    | [p.u.] | Reactive-power order of a separate plant controller | Signal port `qext`; system base
$P_\mathrm{ord}$    | [p.u.] | Active-power order                                  | Signal port `pord`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`linseg`](../../../../CommonMath.md#linear-segment), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  e_V &= \dfrac{1}{f_N}(V_\mathrm{ref} - V_M) \\
  I_\mathrm{h} &= s_\mathrm{pq}k_\mathrm{base}I_p^\mathrm{cmd} + (1 - s_\mathrm{pq})I_q \\
  I_q^V &= I_{q0}^V + \text{linseg}(E_C;\, 0, 1, Q^{\max} - I_{q0}^V)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_Q + \text{antiwindup}\left(V_Q, K_\mathrm{QI}(Q_\mathrm{cmd} - k_\mathrm{base}Q_\mathrm{e});\, V^{\min}, V^{\max}\right) \\
  0 &= -\dot{I}_q + \text{max}\left(\text{min}\left(K_\mathrm{VI}(V_Q - E_C), \dfrac{1}{\epsilon_T}(I_q^{\max} - I_q)\right), \dfrac{1}{\epsilon_T}(-I_q^{\max} - I_q)\right) \\
  0 &= -\dot{x}_\mathrm{PV} + \dfrac{1}{T_V}(K_\mathrm{PV}e_V - x_\mathrm{PV}) \\
  0 &= -\dot{V}_M + \dfrac{1}{T_R}(E_C - V_M) \\
  0 &= -\dot{x}_\mathrm{IV} + s_1 K_\mathrm{IV}e_V \\
  0 &= -\dot{Q}_\mathrm{ord} + \dfrac{1}{T_C}\left[\text{clamp}(x_\mathrm{PV} + x_\mathrm{IV};\, Q^{\min}, Q^{\max}) - Q_\mathrm{ord}\right] \\
  0 &= -\dot{P}_M + \dfrac{1}{T_\mathrm{PWR}}(k_\mathrm{base}P_\mathrm{e} - P_M)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -Q_\mathrm{cmd} + \text{clamp}(s_0 k_\mathrm{base}Q_\mathrm{ref} + s_1 Q_\mathrm{ord} + s_\phi P_M\tan\phi_\mathrm{ref} + s_{-1}k_\mathrm{base}Q_\mathrm{ext};\, Q^{\min}, Q^{\max}) \\
  0 &= -I_\mathrm{circ} + \text{sqrtramp}\left((I_\mathrm{TD}^{\max} - I_\mathrm{h})(I_\mathrm{TD}^{\max} + I_\mathrm{h})\right) \\
  0 &= -I_q^{\max} + \text{min}\left(\text{min}\left(s_\mathrm{pq}I_\mathrm{circ} + (1 - s_\mathrm{pq})I_\mathrm{TD}^{\max}, I_q^\mathrm{hl}\right), I_q^V\right) \\
  0 &= -I_p^{\max} + \text{min}\left(s_\mathrm{pq}I_\mathrm{TD}^{\max} + (1 - s_\mathrm{pq})I_\mathrm{circ}, I_p^\mathrm{hl}\right) \\
  0 &= -k_\mathrm{base} I_q^\mathrm{cmd} + I_q \\
  0 &= -k_\mathrm{base} I_p^\mathrm{cmd} + \text{min}\left(\dfrac{k_\mathrm{base}P_\mathrm{ord}}{\text{max}(E_C, V_\mathrm{div})}, I_p^{\max}\right)
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol              | Units  | JSON     | Description                                         | Default
--------------------|--------|----------|-----------------------------------------------------|--------
$I_q^\mathrm{cmd}$  | [p.u.] | `iqcmd`  | Reactive-current command output                     |
$I_p^\mathrm{cmd}$  | [p.u.] | `ipcmd`  | Active-current command output                       |
$P_\mathrm{e}$      | [p.u.] | `pelec`  | Electrical power                                    | 0.0
$Q_\mathrm{e}$      | [p.u.] | `qelec`  | Reactive power of the generator                     | 0.0
$V_\mathrm{ref}$    | [p.u.] | `vref`   | Plant voltage reference                             | 0.0
$Q_\mathrm{ref}$    | [p.u.] | `qref`   | Reactive-power reference                            | 0.0
$\phi_\mathrm{ref}$ | [rad]  | `pfaref` | Power-factor angle reference                        | 0.0
$Q_\mathrm{ext}$    | [p.u.] | `qext`   | Reactive-power order of a separate plant controller | 0.0
$P_\mathrm{ord}$    | [p.u.] | `pord`   | Active-power order                                  | 0.0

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
  V_M &\leftarrow E_C \\
  e_V &\leftarrow \dfrac{1}{f_N}(V_\mathrm{ref} - V_M) \\
  x_\mathrm{PV} &\leftarrow K_\mathrm{PV}e_V \\
  P_M &\leftarrow k_\mathrm{base}P_\mathrm{e} \\
  Q_\mathrm{cmd} &\leftarrow k_\mathrm{base}Q_\mathrm{e} \\
  Q_\mathrm{sel} &\leftarrow Q_\mathrm{cmd} \\
  x_\mathrm{IV} &\leftarrow \begin{cases} Q_\mathrm{sel} & s_1 = 1 \\ Q_\mathrm{cmd} & s_1 = 0 \end{cases} \\
  Q_\mathrm{ord} &\leftarrow \text{clamp}(x_\mathrm{PV} + x_\mathrm{IV};\, Q^{\min}, Q^{\max}) \\
  I_q &\leftarrow k_\mathrm{base}I_q^\mathrm{cmd} \\
  I_\mathrm{h} &\leftarrow s_\mathrm{pq}k_\mathrm{base}I_p^\mathrm{cmd} + (1 - s_\mathrm{pq})I_q \\
  I_\mathrm{circ} &\leftarrow \text{sqrtramp}\left((I_\mathrm{TD}^{\max} - I_\mathrm{h})(I_\mathrm{TD}^{\max} + I_\mathrm{h})\right) \\
  I_q^V &\leftarrow I_{q0}^V + \text{linseg}(E_C;\, 0, 1, Q^{\max} - I_{q0}^V) \\
  I_q^{\max} &\leftarrow \text{min}\left(\text{min}\left(s_\mathrm{pq}I_\mathrm{circ} + (1 - s_\mathrm{pq})I_\mathrm{TD}^{\max}, I_q^\mathrm{hl}\right), I_q^V\right) \\
  I_p^{\max} &\leftarrow \text{min}\left(s_\mathrm{pq}I_\mathrm{TD}^{\max} + (1 - s_\mathrm{pq})I_\mathrm{circ}, I_p^\mathrm{hl}\right) \\
  V_Q &\leftarrow E_C
\end{aligned}
```

## Monitors

Monitor | Units  | Description                     | Note
--------|--------|---------------------------------|----------------------------------
`iqcmd` | [p.u.] | Reactive-current command output | $I_q^\mathrm{cmd}$ (system base)
`ipcmd` | [p.u.] | Active-current command output   | $I_p^\mathrm{cmd}$ (system base)
`qcmd`  | [p.u.] | Limited reactive-power command  | $Q_\mathrm{cmd}$ (component base)
`vqref` | [p.u.] | Terminal voltage reference      | $V_Q$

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
