# EXWTGE

EXWTGE is the electrical control of GE doubly fed wind turbines. It sets the
internal voltage command of GEWTG from a selectable reactive-power control and
the active-current command from the power order.

## Notes

- `varflg` selects the reactive command: 1 the plant voltage control, -1 the
  order `qext` of a separate plant controller ($Q_\mathrm{ORD}$ from the
  separate model in Fig. 1), 0 the power-factor angle or the constant reactive
  power by `pfaflg`. References of the modes not selected are ignored.
- `pord` comes from WNDTGE, which must initialize after EXWTGE.
- The commands go to GEWTG with `fcflg` = 0.
- The internal voltage command follows its moving limits through a 1 ms lag.
- The open loop control of Fig. 1 needs timers and is not modeled; its
  parameters `Vl1` to `Qh3` are omitted.
- The reactive droop, the limits of the plant voltage error, and the integrator
  freeze are listed by PowerWorld but not drawn; they follow the GE model
  report.
- The compensating reactances `Xc` and `Xqd` are omitted: the regulated voltage
  is the terminal voltage and the droop acts on the generator reactive power.
- The rating `mva` is not inherited from the converter.

## Block Diagram

![EXWTGE electrical control block diagram](../../../../../docs/Figures/PhasorDynamics/EXWTGE/diagram.png)

Figure 1: EXWTGE electrical control model. Figure courtesy of the
[PowerWorld EXWTGE model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20EXWTGE.htm).

## Model Parameters

Symbol            | Units     | JSON     | Description                                                        | Typical Value | Note
------------------|-----------|----------|--------------------------------------------------------------------|---------------|----------------------------------------------------------------------------------------------------
$S^\mathrm{base}$ | [MVA]     | `mva`    | Component power base                                               | 100.0         |
$M_\mathrm{var}$  | [integer] | `varflg` | Reactive control selector                                          | 1             | 1: plant voltage control; 0: power factor or constant reactive power; -1: separate plant controller
$K_\mathrm{QI}$   | [1/s]     | `Kqi`    | Reactive-power control gain                                        | 0.1           |
$K_\mathrm{VI}$   | [1/s]     | `Kvi`    | Terminal voltage control gain                                      | 40.0          |
$V^{\max}$        | [p.u.]    | `Vmax`   | Maximum terminal voltage reference                                 | 1.1           |
$V^{\min}$        | [p.u.]    | `Vmin`   | Minimum terminal voltage reference                                 | 0.9           |
$Q^{\max}$        | [p.u.]    | `Qmax`   | Maximum reactive power                                             | 0.436         |
$Q^{\min}$        | [p.u.]    | `Qmin`   | Minimum reactive power                                             | -0.436        |
$XI_Q^{\max}$     | [p.u.]    | `XIqmax` | Maximum of the internal voltage command above the terminal voltage | 0.4           |
$XI_Q^{\min}$     | [p.u.]    | `XIqmin` | Minimum of the internal voltage command above the terminal voltage | -0.5          |
$T_R$             | [s]       | `Tr`     | Voltage sensor time constant                                       | 0.02          |
$T_C$             | [s]       | `Tc`     | Lag between the plant controller and the turbine                   | 0.15          |
$K_\mathrm{PV}$   | [p.u.]    | `Kpv`    | Plant regulator proportional gain                                  | 18.0          |
$K_\mathrm{IV}$   | [p.u./s]  | `Kiv`    | Plant regulator integral gain                                      | 5.0           |
$s_\mathrm{pf}$   | [boolean] | `pfaflg` | Power-factor control flag                                          | `false`       | Used when `varflg` is 0
$f_N$             | [p.u.]    | `Fn`     | Fraction of turbines on line                                       | 1.0           |
$T_V$             | [s]       | `Tv`     | Proportional path time constant                                    | 0.05          |
$T_P$             | [s]       | `Tp`     | Power filter time constant of the power-factor control             | 0.05          |
$I_p^{\max}$      | [p.u.]    | `Ipmax`  | Maximum active-current command                                     | 1.1           |
$K_\mathrm{QD}$   | [p.u.]    | `Kqd`    | Reactive droop gain                                                | 0.0           | Typically 0.04 when used
$T_\mathrm{QD}$   | [s]       | `Tlpqd`  | Reactive droop time constant                                       | 5.0           |
$e_V^{\min}$      | [p.u.]    | `VerMn`  | Minimum plant voltage error                                        | -0.1          |
$e_V^{\max}$      | [p.u.]    | `VerMx`  | Maximum plant voltage error                                        | 0.1           |
$V_\mathrm{frz}$  | [p.u.]    | `Vfrz`   | Terminal voltage below which the plant integrator is frozen        | 0.7           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_C, T_V, T_P, T_\mathrm{QD}\} \\
  S^\mathrm{base} &> 0 \\
  K_\mathrm{QI}, K_\mathrm{PV}, K_\mathrm{IV}, K_\mathrm{QD}, V_\mathrm{frz} &\ge 0 \\
  s_\mathrm{pf} &\in \{0, 1\} \\
  M_\mathrm{var} &\in \{-1, 0, 1\} \\
  K_\mathrm{VI} &> 0 \\
  f_N &> 0 \\
  V^{\min} &< V^{\max} \\
  Q^{\min} &< Q^{\max} \\
  XI_Q^{\min} &< XI_Q^{\max} \\
  I_p^{\max} &> 0 \\
  e_V^{\min} < 0 &< e_V^{\max}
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

Name     | Port   | Init    | Description
---------|--------|---------|----------------------------------------------------
`bus`    | Bus    | Known   | Terminal bus voltage
`pelec`  | Input  | Known   | Electrical power; required
`qelec`  | Input  | Known   | Reactive power of the generator; required
`vref`   | Input  | Unknown | Plant voltage reference
`qref`   | Input  | Unknown | Reactive-power reference
`pfaref` | Input  | Unknown | Power-factor angle reference
`qext`   | Input  | Unknown | Reactive-power order of a separate plant controller
`pord`   | Input  | Unknown | Active-power order
`eqcmd`  | Output | Known   | Internal voltage command output; required
`ipcmd`  | Output | Known   | Active-current command output; required

## Model Variables

### Internal Variables

#### Differential

Symbol             | Units  | Description                          | Note
-------------------|--------|--------------------------------------|---------------------------------------------
$V_Q$              | [p.u.] | Terminal voltage reference           | State 1 in Fig. 1
$E_q^\mathrm{cmd}$ | [p.u.] | Internal voltage command             | State 2 in Fig. 1; published through `eqcmd`
$x_\mathrm{PV}$    | [p.u.] | Plant regulator proportional path    | State 3 in Fig. 1; component base
$V_M$              | [p.u.] | Filtered terminal voltage            | State 4 in Fig. 1
$x_\mathrm{IV}$    | [p.u.] | Plant regulator integrator           | State 5 in Fig. 1; component base
$Q_\mathrm{ord}$   | [p.u.] | Plant reactive-power order           | State 6 in Fig. 1; component base
$P_M$              | [p.u.] | Filtered electrical power            | State 7 in Fig. 1; component base
$Q_\mathrm{f}$     | [p.u.] | Filtered reactive power of the droop | Component base

#### Algebraic

Symbol             | Units  | Description                    | Note
-------------------|--------|--------------------------------|---------------------------------------
$Q_\mathrm{cmd}$   | [p.u.] | Limited reactive-power command | Component base
$I_p^\mathrm{cmd}$ | [p.u.] | Active-current command         | System base; published through `ipcmd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol              | Units  | Description                                         | Note
--------------------|--------|-----------------------------------------------------|-------------------------------------------------------------
$V_r$               | [p.u.] | Terminal voltage, real component                    | Bus input
$V_i$               | [p.u.] | Terminal voltage, imaginary component               | Bus input
$P_\mathrm{e}$      | [p.u.] | Electrical power                                    | Signal port `pelec`; system base
$Q_\mathrm{e}$      | [p.u.] | Reactive power of the generator                     | Signal port `qelec`; system base; $Q_\mathrm{GEN}$ in Fig. 1
$V_\mathrm{ref}$    | [p.u.] | Plant voltage reference                             | Signal port `vref`; $V_\mathrm{RFQ}$ in Fig. 1
$Q_\mathrm{ref}$    | [p.u.] | Reactive-power reference                            | Signal port `qref`; system base
$\phi_\mathrm{ref}$ | [rad]  | Power-factor angle reference                        | Signal port `pfaref`
$Q_\mathrm{ext}$    | [p.u.] | Reactive-power order of a separate plant controller | Signal port `qext`; system base
$P_\mathrm{ord}$    | [p.u.] | Active-power order                                  | Signal port `pord`; system base

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  e_V &= \dfrac{1}{f_N}\,\text{clamp}(V_\mathrm{ref} - K_\mathrm{QD}Q_\mathrm{f} - V_M;\, e_V^{\min}, e_V^{\max}) \\
  s_\mathrm{frz} &= \text{above}(E_C;\, V_\mathrm{frz}) \\
  E_q^{\min} &= E_C + XI_Q^{\min} \\
  E_q^{\max} &= E_C + XI_Q^{\max}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_Q + \text{antiwindup}\left(V_Q, K_\mathrm{QI}(Q_\mathrm{cmd} - k_\mathrm{base}Q_\mathrm{e});\, V^{\min}, V^{\max}\right) \\
  0 &= -\dot{E}_q^\mathrm{cmd} + \text{clamp}\left(K_\mathrm{VI}(V_Q - E_C);\, \dfrac{1}{\epsilon_T}(E_q^{\min} - E_q^\mathrm{cmd}), \dfrac{1}{\epsilon_T}(E_q^{\max} - E_q^\mathrm{cmd})\right) \\
  0 &= -\dot{x}_\mathrm{PV} + \dfrac{1}{T_V}(K_\mathrm{PV}e_V - x_\mathrm{PV}) \\
  0 &= -\dot{V}_M + \dfrac{1}{T_R}(E_C - V_M) \\
  0 &= -\dot{x}_\mathrm{IV} + s_1 s_\mathrm{frz}K_\mathrm{IV}e_V \\
  0 &= -\dot{Q}_\mathrm{ord} + \dfrac{1}{T_C}\left[\text{clamp}(x_\mathrm{PV} + x_\mathrm{IV};\, Q^{\min}, Q^{\max}) - Q_\mathrm{ord}\right] \\
  0 &= -\dot{P}_M + \dfrac{1}{T_P}(k_\mathrm{base}P_\mathrm{e} - P_M) \\
  0 &= -\dot{Q}_\mathrm{f} + \dfrac{1}{T_\mathrm{QD}}(k_\mathrm{base}Q_\mathrm{e} - Q_\mathrm{f})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -Q_\mathrm{cmd} + \text{clamp}(s_0 k_\mathrm{base}Q_\mathrm{ref} + s_1 Q_\mathrm{ord} + s_\phi P_M\tan\phi_\mathrm{ref} + s_{-1}k_\mathrm{base}Q_\mathrm{ext};\, Q^{\min}, Q^{\max}) \\
  0 &= -k_\mathrm{base} I_p^\mathrm{cmd} + \text{min}\left(\dfrac{k_\mathrm{base}P_\mathrm{ord}}{\text{max}(E_C, V_\mathrm{div})}, I_p^{\max}\right)
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  V_r, V_i &\leftarrow \text{terminal bus voltage} \\
  E_q^\mathrm{cmd} &\leftarrow \text{internal voltage command} \\
  I_p^\mathrm{cmd} &\leftarrow \text{active-current command} \\
  P_\mathrm{e} &\leftarrow \text{electrical power} \\
  Q_\mathrm{e} &\leftarrow \text{reactive power of the generator}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  V_M &\leftarrow E_C \\
  x_\mathrm{PV} &\leftarrow 0 \\
  P_M &\leftarrow k_\mathrm{base}P_\mathrm{e} \\
  Q_\mathrm{f} &\leftarrow k_\mathrm{base}Q_\mathrm{e} \\
  Q_\mathrm{cmd} &\leftarrow k_\mathrm{base}Q_\mathrm{e} \\
  Q_\mathrm{sel} &\leftarrow \text{clamp}^{-1}(Q_\mathrm{cmd};\, Q^{\min}, Q^{\max}) \\
  x_\mathrm{IV} &\leftarrow \begin{cases} \text{clamp}^{-1}(Q_\mathrm{sel};\, Q^{\min}, Q^{\max}) & s_1 = 1 \\ Q_\mathrm{cmd} & s_1 = 0 \end{cases} \\
  Q_\mathrm{ord} &\leftarrow \text{clamp}(x_\mathrm{IV};\, Q^{\min}, Q^{\max}) \\
  V_Q &\leftarrow \text{root of } \dot E_q^\mathrm{cmd} = 0 \\
  P_r &\leftarrow \text{max}(E_C, V_\mathrm{div})\,\text{min}^{-1}(k_\mathrm{base}I_p^\mathrm{cmd}, I_p^{\max})
\end{aligned}
```

Initialization rejects $Q_\mathrm{cmd}$ outside $(Q^{\min}, Q^{\max})$,
$E_q^\mathrm{cmd}$ outside $(E_q^{\min}, E_q^{\max})$, an active current of at
least $I_p^{\max}$, $V_Q$ outside $[V^{\min}, V^{\max}]$, and nonpositive
$P_\mathrm{e}$ with $s_\phi = 1$.

### Output Initialization

```math
\begin{aligned}
  V_\mathrm{ref} &\leftarrow V_M + K_\mathrm{QD}Q_\mathrm{f} + \text{clamp}^{-1}(0;\, e_V^{\min}, e_V^{\max}) \\
  Q_\mathrm{ref} &\leftarrow \dfrac{Q_\mathrm{sel}}{k_\mathrm{base}} \\
  \phi_\mathrm{ref} &\leftarrow \arctan\dfrac{Q_\mathrm{sel}}{P_M} \\
  Q_\mathrm{ext} &\leftarrow \dfrac{Q_\mathrm{sel}}{k_\mathrm{base}} \\
  P_\mathrm{ord} &\leftarrow \dfrac{P_r}{k_\mathrm{base}}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor | Units  | Description                     | Note
--------|--------|---------------------------------|----------------------------------
`eqcmd` | [p.u.] | Internal voltage command output | $E_q^\mathrm{cmd}$
`ipcmd` | [p.u.] | Active-current command output   | $I_p^\mathrm{cmd}$ (system base)
`qcmd`  | [p.u.] | Limited reactive-power command  | $Q_\mathrm{cmd}$ (component base)
`vqref` | [p.u.] | Terminal voltage reference      | $V_Q$
