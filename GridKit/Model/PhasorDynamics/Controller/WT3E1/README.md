# WT3E1

WT3E1 is the electrical controller of a type 3 wind turbine: a reactive control
that sets the internal voltage command and a torque control that sets the
active-current command of WT3G1.

## Notes

- Generator speed and speed reference are absolute per unit, not deviations.
- Initialization sets the generator speed to the power-speed curve value and
  writes it to `speedg`, so WT3E1 must initialize before WT3T1.
- With `vltflg` = 0 the command is $V_Q - E_C$, so `Vmax` must exceed the sum
  of the internal and terminal voltages, about 2 p.u.
- References of the modes not selected by `varflg` are ignored.
- The line drop compensation reactance `Xc` is omitted: the regulated voltage
  is the terminal voltage.
- The active-power limits and the curve are on the turbine rating `Prated`, the
  reactive limits on `mva`. Neither is inherited from the converter.
- The internal voltage command follows its moving limits through a 1 ms lag.

## Block Diagram

![WT3E1 electrical-control block diagram](../../../../../docs/Figures/PhasorDynamics/WT3E1/diagram.png)

Figure 1: WT3E1 electrical-control model. Figure courtesy of the
[PowerWorld WT3E1 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20WT3E%20and%20WT3E1.htm).

## Model Parameters

Symbol             | Units     | JSON     | Description                                            | Typical Value | Note
-------------------|-----------|----------|--------------------------------------------------------|---------------|--------------------------------------------------------------------------------
$S^\mathrm{base}$  | [MVA]     | `mva`    | Component power base                                   | 100.0         |
$P^\mathrm{rated}$ | [MW]      | `Prated` | Total turbine MW rating                                | 0.0           | 0 selects $S^\mathrm{base}$
$M_\mathrm{var}$   | [integer] | `varflg` | Reactive control selector                              | 1             | 0: constant reactive power; 1: plant voltage control; -1: constant power factor
$M_\mathrm{vlt}$   | [integer] | `vltflg` | Terminal voltage control selector                      | 1             | 0: bypassed; 1: limits relative to the terminal voltage; 2: fixed limits
$T_\mathrm{FV}$    | [s]       | `Tfv`    | Voltage regulator filter time constant                 | 0.15          |
$K_\mathrm{PV}$    | [p.u.]    | `Kpv`    | Voltage regulator proportional gain                    | 18.0          |
$K_\mathrm{IV}$    | [p.u./s]  | `Kiv`    | Voltage regulator integral gain                        | 5.0           |
$T_\mathrm{FP}$    | [s]       | `Tfp`    | Torque regulator filter time constant                  | 0.05          |
$K_\mathrm{PP}$    | [p.u.]    | `Kpp`    | Torque regulator proportional gain                     | 3.0           |
$K_\mathrm{IP}$    | [p.u./s]  | `Kip`    | Torque regulator integral gain                         | 0.6           |
$P^{\max}$         | [p.u.]    | `Pmax`   | Maximum power order                                    | 1.12          |
$P^{\min}$         | [p.u.]    | `Pmin`   | Minimum power order                                    | 0.1           |
$Q^{\max}$         | [p.u.]    | `Qmax`   | Maximum reactive power                                 | 0.296         |
$Q^{\min}$         | [p.u.]    | `Qmin`   | Minimum reactive power                                 | -0.436        |
$I_p^{\max}$       | [p.u.]    | `Ipmax`  | Maximum active current                                 | 1.1           | On $P^\mathrm{rated}$
$T_R$              | [s]       | `Tr`     | Voltage sensor time constant                           | 0.05          |
$R_P^{\max}$       | [p.u./s]  | `RPMax`  | Maximum power order derivative                         | 0.45          |
$R_P^{\min}$       | [p.u./s]  | `RPMin`  | Minimum power order derivative                         | -0.45         |
$T_\mathrm{PWR}$   | [s]       | `Tpwr`   | Speed reference filter time constant                   | 5.0           |
$K_\mathrm{QI}$    | [1/s]     | `Kqi`    | Reactive power control gain                            | 0.05          |
$V^{\min}$         | [p.u.]    | `Vmin`   | Minimum voltage limit                                  | 0.9           |
$V^{\max}$         | [p.u.]    | `Vmax`   | Maximum voltage limit                                  | 1.2           |
$K_\mathrm{QV}$    | [1/s]     | `Kqv`    | Terminal voltage control gain                          | 40.0          |
$XI_Q^{\min}$      | [p.u.]    | `XIqmin` | Minimum of the internal voltage command                | -0.5          | Added to $E_C$ with $M_\mathrm{vlt} = 1$
$XI_Q^{\max}$      | [p.u.]    | `XIqmax` | Maximum of the internal voltage command                | 0.4           | Added to $E_C$ with $M_\mathrm{vlt} = 1$
$T_V$              | [s]       | `Tv`     | Proportional path time constant                        | 0.05          |
$T_P$              | [s]       | `Tp`     | Power filter time constant of the power factor control | 0.05          |
$f_N$              | [p.u.]    | `Fn`     | Fraction of turbines on line                           | 1.0           |
$\omega_{P\min}$   | [p.u.]    | `Wpmin`  | Speed at the minimum power order                       | 0.69          | Absolute
$\omega_{P20}$     | [p.u.]    | `WP20`   | Speed at 20% power                                     | 0.78          | Absolute
$\omega_{P40}$     | [p.u.]    | `WP40`   | Speed at 40% power                                     | 0.98          | Absolute
$\omega_{P60}$     | [p.u.]    | `WP60`   | Speed at 60% power                                     | 1.12          | Absolute
$P_\mathrm{WP}$    | [p.u.]    | `PWP`    | Minimum power for the rated speed                      | 0.74          |
$\omega_{P100}$    | [p.u.]    | `WP100`  | Speed at 100% power                                    | 1.2           | Absolute

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{FV}, T_\mathrm{FP}, T_R, T_\mathrm{PWR}, T_V, T_P\} \\
  S^\mathrm{base} &> 0 \\
  P^\mathrm{rated}, K_\mathrm{PV}, K_\mathrm{IV}, K_\mathrm{PP}, K_\mathrm{IP}, K_\mathrm{QI}, K_\mathrm{QV} &\ge 0 \\
  M_\mathrm{var} &\in \{-1, 0, 1\} \\
  M_\mathrm{vlt} &\in \{0, 1, 2\} \\
  K_\mathrm{QV} &> 0 \quad \text{if } M_\mathrm{vlt} > 0 \\
  K_\mathrm{PP} + K_\mathrm{IP} &> 0 \\
  P^{\min} &< \min(0.2, P^{\max}) \\
  P_\mathrm{WP} &> 0.6 \\
  Q^{\min} &< Q^{\max} \\
  V^{\min} &< V^{\max} \\
  XI_Q^{\min} &< XI_Q^{\max} \\
  I_p^{\max} &> 0 \\
  R_P^{\min} < 0 &< R_P^{\max} \\
  f_N &> 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  k_\mathrm{rated} &= \begin{cases} \dfrac{S^\mathrm{base}}{P^\mathrm{rated}} & P^\mathrm{rated} > 0 \\
  1 & P^\mathrm{rated} = 0 \end{cases} \\
  s_0 &= \begin{cases} 1 & M_\mathrm{var} = 0 \\
  0 & \text{otherwise} \end{cases} \\
  s_1 &= \begin{cases} 1 & M_\mathrm{var} = 1 \\
  0 & \text{otherwise} \end{cases} \\
  s_{-1} &= \begin{cases} 1 & M_\mathrm{var} = -1 \\
  0 & \text{otherwise} \end{cases} \\
  s_V &= \begin{cases} 1 & M_\mathrm{vlt} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  s_X &= \begin{cases} 1 & M_\mathrm{vlt} = 1 \\
  0 & \text{otherwise} \end{cases} \\
  V_\mathrm{div} &= 0.01
\end{aligned}
```

## Model Ports

Name     | Port   | Init    | Description
---------|--------|---------|------------------------------------------
`bus`    | Bus    | Known   | Terminal bus voltage
`pelec`  | Input  | Known   | Electrical power; required
`qelec`  | Input  | Known   | Reactive power of the generator; required
`speedg` | Input  | Unknown | Generator speed, absolute per unit
`vref`   | Input  | Unknown | Plant voltage reference
`qref`   | Input  | Unknown | Reactive power reference
`pfaref` | Input  | Unknown | Power factor angle reference
`eqcmd`  | Output | Known   | Internal voltage command output; required
`ipcmd`  | Output | Known   | Active-current command output; required
`pord`   | Output | Known   | Active-power order output
`wref`   | Output | Known   | Speed reference output, absolute per unit

## Model Variables

### Internal Variables

#### Differential

Symbol                | Units  | Description                         | Note
----------------------|--------|-------------------------------------|------------------------------------------------------
$V_Q$                 | [p.u.] | Terminal voltage reference          | State 1 in Fig. 1
$E_q$                 | [p.u.] | Terminal voltage control integrator | State 2 in Fig. 1
$x_\mathrm{PV}$       | [p.u.] | Voltage regulator proportional path | State 3 in Fig. 1; component base
$V_M$                 | [p.u.] | Filtered terminal voltage           | State 4 in Fig. 1
$x_\mathrm{IV}$       | [p.u.] | Voltage regulator integrator        | State 5 in Fig. 1; component base
$Q_\mathrm{ord}$      | [p.u.] | Plant reactive power order          | State 6 in Fig. 1; component base
$P_M$                 | [p.u.] | Filtered electrical power           | State 7 in Fig. 1; component base
$\omega_\mathrm{ref}$ | [p.u.] | Speed reference                     | State 8 in Fig. 1; absolute; published through `wref`
$x_T$                 | [p.u.] | Torque regulator integrator         | State 9 in Fig. 1; per unit of $P^\mathrm{rated}$
$P_\mathrm{o}$        | [p.u.] | Active-power order state            | State 10 in Fig. 1; per unit of $P^\mathrm{rated}$

#### Algebraic

Symbol             | Units  | Description                    | Note
-------------------|--------|--------------------------------|---------------------------------------
$Q_\mathrm{cmd}$   | [p.u.] | Limited reactive power command | Component base
$E_q^\mathrm{cmd}$ | [p.u.] | Internal voltage command       | Published through `eqcmd`
$P_\mathrm{ord}$   | [p.u.] | Active-power order             | System base; published through `pord`
$I_p^\mathrm{cmd}$ | [p.u.] | Active-current command         | System base; published through `ipcmd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol              | Units  | Description                           | Note
--------------------|--------|---------------------------------------|-----------------------------------------------
$V_r$               | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$               | [p.u.] | Terminal voltage, imaginary component | Bus input
$P_\mathrm{e}$      | [p.u.] | Electrical power                      | Signal port `pelec`; system base
$Q_\mathrm{e}$      | [p.u.] | Reactive power of the generator       | Signal port `qelec`; system base
$\omega_g$          | [p.u.] | Generator speed, absolute per unit    | Signal port `speedg`
$V_\mathrm{ref}$    | [p.u.] | Plant voltage reference               | Signal port `vref`; $V_\mathrm{RFQ}$ in Fig. 1
$Q_\mathrm{ref}$    | [p.u.] | Reactive power reference              | Signal port `qref`; system base
$\phi_\mathrm{ref}$ | [rad]  | Power factor angle reference          | Signal port `pfaref`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`linseg`](../../../../CommonMath.md#linear-segment), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  e_V &= \dfrac{1}{f_N}(V_\mathrm{ref} - V_M) \\
  E_q^{\min} &= s_X E_C + XI_Q^{\min} \\
  E_q^{\max} &= s_X E_C + XI_Q^{\max} \\
  f(P) &= \omega_{P\min} + \text{linseg}(P;\, P^{\min}, 0.2, \omega_{P20} - \omega_{P\min}) + \text{linseg}(P;\, 0.2, 0.4, \omega_{P40} - \omega_{P20}) \\ &\quad + \text{linseg}(P;\, 0.4, 0.6, \omega_{P60} - \omega_{P40}) + \text{linseg}(P;\, 0.6, P_\mathrm{WP}, \omega_{P100} - \omega_{P60}) \\
  e_\omega &= \omega_g - \omega_\mathrm{ref} \\
  f_P &= \dfrac{1}{T_\mathrm{FP}}\left[(K_\mathrm{PP}e_\omega + x_T)\omega_g - P_\mathrm{o}\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_Q + \text{antiwindup}\left(V_Q, K_\mathrm{QI}(Q_\mathrm{cmd} - k_\mathrm{base}Q_\mathrm{e});\, V^{\min}, V^{\max}\right) \\
  0 &= -\dot{E}_q + s_V\,\text{clamp}\left(K_\mathrm{QV}(V_Q - E_C);\, \dfrac{1}{\epsilon_T}(E_q^{\min} - E_q), \dfrac{1}{\epsilon_T}(E_q^{\max} - E_q)\right) \\
  0 &= -\dot{x}_\mathrm{PV} + \dfrac{1}{T_V}(K_\mathrm{PV}e_V - x_\mathrm{PV}) \\
  0 &= -\dot{V}_M + \dfrac{1}{T_R}(E_C - V_M) \\
  0 &= -\dot{x}_\mathrm{IV} + s_1 K_\mathrm{IV}e_V \\
  0 &= -\dot{Q}_\mathrm{ord} + \dfrac{1}{T_\mathrm{FV}}\left[\text{clamp}(x_\mathrm{PV} + x_\mathrm{IV};\, Q^{\min}, Q^{\max}) - Q_\mathrm{ord}\right] \\
  0 &= -\dot{P}_M + \dfrac{1}{T_P}(k_\mathrm{base}P_\mathrm{e} - P_M) \\
  0 &= -\dot{\omega}_\mathrm{ref} + \dfrac{1}{T_\mathrm{PWR}}\left[f(k_\mathrm{rated}k_\mathrm{base}P_\mathrm{e}) - \omega_\mathrm{ref}\right] \\
  0 &= -\dot{x}_T + K_\mathrm{IP}e_\omega \\
  0 &= -\dot{P}_\mathrm{o} + \text{antiwindup}\left(P_\mathrm{o}, \text{clamp}(f_P;\, R_P^{\min}, R_P^{\max});\, P^{\min}, P^{\max}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -Q_\mathrm{cmd} + \text{clamp}(s_0 k_\mathrm{base}Q_\mathrm{ref} + s_1 Q_\mathrm{ord} + s_{-1}P_M\tan\phi_\mathrm{ref};\, Q^{\min}, Q^{\max}) \\
  0 &= -E_q^\mathrm{cmd} + s_V E_q + (1 - s_V)(V_Q - E_C) \\
  0 &= -k_\mathrm{rated}k_\mathrm{base}P_\mathrm{ord} + P_\mathrm{o} \\
  0 &= -k_\mathrm{rated}k_\mathrm{base}I_p^\mathrm{cmd} + \text{min}\left(\dfrac{P_\mathrm{o}}{\text{max}(E_C, V_\mathrm{div})}, I_p^{\max}\right)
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
  Q_\mathrm{cmd} &\leftarrow k_\mathrm{base}Q_\mathrm{e} \\
  Q_\mathrm{sel} &\leftarrow \text{clamp}^{-1}(Q_\mathrm{cmd};\, Q^{\min}, Q^{\max}) \\
  x_\mathrm{IV} &\leftarrow \begin{cases} \text{clamp}^{-1}(Q_\mathrm{sel};\, Q^{\min}, Q^{\max}) & M_\mathrm{var} = 1 \\ Q_\mathrm{cmd} & \text{otherwise} \end{cases} \\
  Q_\mathrm{ord} &\leftarrow \text{clamp}(x_\mathrm{IV};\, Q^{\min}, Q^{\max}) \\
  E_q &\leftarrow E_q^\mathrm{cmd} \\
  V_Q &\leftarrow \begin{cases} \text{root of } \dot E_q = 0 & M_\mathrm{vlt} > 0 \\ E_q^\mathrm{cmd} + E_C & M_\mathrm{vlt} = 0 \end{cases} \\
  \omega_\mathrm{ref} &\leftarrow f(k_\mathrm{rated}k_\mathrm{base}P_\mathrm{e}) \\
  P_\mathrm{o} &\leftarrow \text{max}(E_C, V_\mathrm{div})\,\text{min}^{-1}(k_\mathrm{rated}k_\mathrm{base}I_p^\mathrm{cmd}, I_p^{\max}) \\
  P_\mathrm{ord} &\leftarrow \dfrac{P_\mathrm{o}}{k_\mathrm{rated}k_\mathrm{base}} \\
  x_T &\leftarrow \dfrac{1}{\omega_\mathrm{ref}}\left[P_\mathrm{o} + T_\mathrm{FP}\,\text{clamp}^{-1}(0;\, R_P^{\min}, R_P^{\max})\right]
\end{aligned}
```

Initialization rejects $Q_\mathrm{cmd}$ outside $(Q^{\min}, Q^{\max})$, $E_q$
outside $(E_q^{\min}, E_q^{\max})$ with $M_\mathrm{vlt} > 0$, $V_Q$ outside
$[V^{\min}, V^{\max}]$, $P_\mathrm{o}$ outside $[P^{\min}, P^{\max}]$, an
active current of at least $I_p^{\max}$, and nonpositive $P_\mathrm{e}$ with
$M_\mathrm{var} = -1$.

### Output Initialization

```math
\begin{aligned}
  \omega_g &\leftarrow \omega_\mathrm{ref} \\
  V_\mathrm{ref} &\leftarrow V_M \\
  Q_\mathrm{ref} &\leftarrow \dfrac{Q_\mathrm{sel}}{k_\mathrm{base}} \\
  \phi_\mathrm{ref} &\leftarrow \arctan\dfrac{Q_\mathrm{sel}}{P_M}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor | Units  | Description                     | Note
--------|--------|---------------------------------|----------------------------------
`eqcmd` | [p.u.] | Internal voltage command output | $E_q^\mathrm{cmd}$
`ipcmd` | [p.u.] | Active-current command output   | $I_p^\mathrm{cmd}$ (system base)
`pord`  | [p.u.] | Active-power order              | $P_\mathrm{ord}$ (system base)
`wref`  | [p.u.] | Speed reference                 | $\omega_\mathrm{ref}$ (absolute)
`qcmd`  | [p.u.] | Limited reactive power command  | $Q_\mathrm{cmd}$ (component base)
