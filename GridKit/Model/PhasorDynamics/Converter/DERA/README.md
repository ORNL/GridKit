# DERA

DERA is the WECC aggregate model DER_A of inverter-based distributed energy
resources. It has reactive-power or power-factor control, reactive-current
injection, active-power control with frequency droop, a voltage cut-out
fraction, and a current limit.

## Notes

- `Vrfrac` must be 1: all generation reconnects when the voltage recovers. The
  timed and permanent parts of the voltage cut-out are not modeled, and `Tvl0`,
  `Tvl1`, `Tvh0`, and `Tvh1` are omitted.
- `FtripFlag` must be 0: the frequency relay is a timed, permanent trip. Its
  parameters `fl`, `fh`, `Tfl`, `Tfh`, and `Vpr` are omitted.
- The source behind $X_e$ in Fig. 1 follows the terminal voltage. Without a
  time step, its current is $I_p - jI_q$ in the terminal-voltage frame for any
  $X_e$, so `Xe` is omitted.
- With `PfFlag` true, the ratio $Q_\mathrm{ref}$ of Fig. 1 is
  $\tan\phi_\mathrm{ref}$, as in [REECC](../../Controller/REECC/README.md).
- The rate limit of $P_\mathrm{ord}$ acts on a tracking lag with
  $T_\mathrm{rl}$, in place of the single time step of PowerWorld.
- `freq` and `freqref` are absolute per unit, and the frequency deadband and
  droop are evaluated in rad/s.
- [`rrpwr`](../REGCA/README.md#appendix-a-rrpwr) is defined in the REGCA
  README, [`droop`](../../Controller/REPCA/README.md#appendix-a-droop) in the
  REPCA README, and $\text{sqrtramp}$ in [Appendix A](#appendix-a-sqrtramp).
- The load-attached form DGDER_A of PowerWorld has the same equations.

## Block Diagram

![DERA converter block diagram](../../../../../docs/Figures/PhasorDynamics/DERA/diagram.png)

Figure 1: DERA converter model. Figure courtesy of the
[PowerWorld DERA model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Machine%20Model%20DER_A.htm).

## Model Parameters

Symbol             | Units     | JSON        | Description                                      | Typical Value | Note
-------------------|-----------|-------------|--------------------------------------------------|---------------|--------------------------------------------------------
$S^\mathrm{base}$  | [MVA]     | `mva`       | Component power base                             | 100.0         |
$s_\mathrm{PF}$    | [boolean] | `PfFlag`    | Power-factor control flag                        | `false`       | 0 reactive power; 1 power factor
$s_\mathrm{freq}$  | [boolean] | `FreqFlag`  | Active-power control flag                        | `false`       | 0 follows the reference; 1 control with frequency droop
$s_\mathrm{PQ}$    | [boolean] | `PQFlag`    | Current priority flag                            | `false`       | 0 reactive; 1 active
$s_\mathrm{gen}$   | [boolean] | `TypeFlag`  | Unit type                                        | `true`        | 0 storage; 1 generator
$s_\mathrm{trip}$  | [boolean] | `VtripFlag` | Voltage cut-out flag                             | `false`       |
$s_\mathrm{ftrip}$ | [boolean] | `FtripFlag` | Frequency relay flag                             | `false`       | Must be 0
$T_\mathrm{rv}$    | [s]       | `Trv`       | Voltage filter time constant                     | 0.02          |
$T_\mathrm{rf}$    | [s]       | `Trf`       | Frequency filter time constant                   | 0.02          |
$D_1$              | [p.u.]    | `dbd1`      | Lower voltage deadband threshold                 | -0.05         | Not positive; overvoltage side
$D_2$              | [p.u.]    | `dbd2`      | Upper voltage deadband threshold                 | 0.05          | Undervoltage side
$K_\mathrm{qv}$    | [p.u.]    | `Kqv`       | Reactive-current injection gain                  | 5.0           | Component base
$V_\mathrm{ref0}$  | [p.u.]    | `Vref0`     | Voltage reference                                | 1.0           |
$T_\mathrm{p}$     | [s]       | `Tp`        | Active-power filter time constant                | 0.02          |
$T_\mathrm{iq}$    | [s]       | `Tiq`       | Reactive-current control time constant           | 0.02          |
$D_\mathrm{dn}$    | [p.u.]    | `Ddn`       | Droop gain above the reference frequency         | 20.0          |
$D_\mathrm{up}$    | [p.u.]    | `Dup`       | Droop gain below the reference frequency         | 0.0           |
$D_\mathrm{bd1}^f$ | [p.u.]    | `fdbd1`     | Lower frequency deadband threshold               | -0.0006       | Not positive
$D_\mathrm{bd2}^f$ | [p.u.]    | `fdbd2`     | Upper frequency deadband threshold               | 0.0006        |
$e_P^{\max}$       | [p.u.]    | `femax`     | Maximum active-loop error                        | 99.0          |
$e_P^{\min}$       | [p.u.]    | `femin`     | Minimum active-loop error                        | -99.0         |
$P^{\max}$         | [p.u.]    | `Pmax`      | Maximum active-power order                       | 1.0           | Component base
$P^{\min}$         | [p.u.]    | `Pmin`      | Minimum active-power order                       | 0.0           | Component base
$R_P^{\max}$       | [p.u./s]  | `dPmax`     | Maximum rate of the active-power order           | 0.5           | Component base
$R_P^{\min}$       | [p.u./s]  | `dPmin`     | Minimum rate of the active-power order           | -0.5          | Component base
$T_\mathrm{pord}$  | [s]       | `Tpord`     | Active-power order lag time constant             | 0.02          |
$K_\mathrm{pg}$    | [p.u.]    | `Kpg`       | Active-loop proportional gain                    | 0.1           |
$K_\mathrm{ig}$    | [p.u./s]  | `Kig`       | Active-loop integral gain                        | 10.0          |
$I^{\max}$         | [p.u.]    | `Imax`      | Maximum current                                  | 1.2           | Component base
$V_{l0}$           | [p.u.]    | `Vl0`       | Low voltage of full cut-out                      | 0.44          |
$V_{l1}$           | [p.u.]    | `Vl1`       | Low voltage below which cut-out starts           | 0.49          |
$V_{h0}$           | [p.u.]    | `Vh0`       | High voltage of full cut-out                     | 1.2           |
$V_{h1}$           | [p.u.]    | `Vh1`       | High voltage above which cut-out starts          | 1.15          |
$r_V$              | [-]       | `Vrfrac`    | Fraction that reconnects after a voltage cut-out | 1.0           | Must be 1
$T_v$              | [s]       | `Tv`        | Cut-out lag time constant                        | 0.02          |
$T_\mathrm{g}$     | [s]       | `Tg`        | Current-command lag time constant                | 0.02          |
$R_p$              | [p.u./s]  | `rrpwr`     | Active-current magnitude rate limit              | 2.0           | Component base
$I_{qh1}$          | [p.u.]    | `Iqh1`      | Maximum injected reactive current                | 1.0           | Component base
$I_{ql1}$          | [p.u.]    | `Iql1`      | Minimum injected reactive current                | -1.0          | Component base

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{rv}, T_\mathrm{rf}, T_\mathrm{p}, T_\mathrm{iq}, T_\mathrm{pord}, T_v, T_\mathrm{g}\} \\
  S^\mathrm{base} &> 0 \\
  D_2, K_\mathrm{qv}, D_\mathrm{dn}, D_\mathrm{up}, D_\mathrm{bd2}^f, K_\mathrm{pg}, K_\mathrm{ig}, V_{l0} &\ge 0 \\
  s_\mathrm{PF}, s_\mathrm{freq}, s_\mathrm{PQ}, s_\mathrm{gen}, s_\mathrm{trip}, s_\mathrm{ftrip} &\in \{0, 1\} \\
  s_\mathrm{ftrip} &= 0 \\
  r_V &= 1 \\
  D_1 &\le 0 \\
  D_\mathrm{bd1}^f &\le 0 \\
  e_P^{\min} &< 0 < e_P^{\max} \\
  P^{\min} &< P^{\max} \\
  R_P^{\min} &< 0 < R_P^{\max} \\
  I^{\max} &> 0 \\
  V_{l0} &< V_{l1} < V_{h1} < V_{h0} \\
  R_p &> 0 \\
  I_{ql1} &< 0 < I_{qh1}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  s_\mathrm{st} &= 1 - s_\mathrm{gen} \\
  (r_P, k_P) &= \begin{cases} \left(\dfrac{K_\mathrm{ig}}{K_\mathrm{pg}}, 0\right) & K_\mathrm{pg} > 0 \\
  (0, K_\mathrm{ig}) & K_\mathrm{pg} = 0 \end{cases} \\
  V_D^{\min} &= 0.01 \\
  T_\mathrm{rl} &= 0.01 \\
  \omega_0 &= 2\pi f^\mathrm{base}
\end{aligned}
```

## Model Ports

Name      | Port   | Init    | Description
----------|--------|---------|---------------------------------------
`bus`     | Bus    | Known   | Terminal bus voltage
`freq`    | Input  | Known   | Bus frequency, absolute per unit
`freqref` | Input  | Known   | Frequency reference, absolute per unit
`pref`    | Input  | Unknown | Active-power reference
`qref`    | Input  | Unknown | Reactive-power reference
`pfaref`  | Input  | Unknown | Power-factor angle reference
`ir`      | Output | Known   | Terminal current, real component
`ii`      | Output | Known   | Terminal current, imaginary component
`pbranch` | Output | Known   | Active power into the bus
`qbranch` | Output | Known   | Reactive power into the bus

## Model Variables

### Internal Variables

#### Differential

Symbol            | Units  | Description                     | Note
------------------|--------|---------------------------------|---------------------------------------------------------
$V_\mathrm{meas}$ | [p.u.] | Filtered terminal voltage       | State 1 in Fig. 1
$P_\mathrm{meas}$ | [p.u.] | Filtered active-power order     | State 2 in Fig. 1; component base
$Q_V$             | [p.u.] | Reactive-current order          | State 3 in Fig. 1; component base
$I_q$             | [p.u.] | Reactive current                | State 4 in Fig. 1; component base; positive into the bus
$M$               | [-]    | Connected fraction              | State 5 in Fig. 1
$f_\mathrm{meas}$ | [p.u.] | Filtered frequency              | State 6 in Fig. 1
$x_\mathrm{PI}$   | [p.u.] | Active-loop integrator          | State 7 in Fig. 1; component base
$P_\mathrm{rl}$   | [p.u.] | Rate-limited active-power order | State 8 in Fig. 1; component base
$P_\mathrm{ord}$  | [p.u.] | Active-power order              | State 9 in Fig. 1; component base
$I_p$             | [p.u.] | Active current                  | State 10 in Fig. 1; component base

#### Algebraic

Symbol             | Units  | Description                           | Note
-------------------|--------|---------------------------------------|-----------------------------------------
$P^\mathrm{PI}$    | [p.u.] | Active-loop control output            | Component base
$I_p^\mathrm{cmd}$ | [p.u.] | Active-current command                | Component base
$I_q^\mathrm{cmd}$ | [p.u.] | Reactive-current command              | Component base
$I_r$              | [p.u.] | Terminal current, real component      | System base; published through `ir`
$I_i$              | [p.u.] | Terminal current, imaginary component | System base; published through `ii`
$P^\mathrm{br}$    | [p.u.] | Active power into the bus             | System base; published through `pbranch`
$Q^\mathrm{br}$    | [p.u.] | Reactive power into the bus           | System base; published through `qbranch`

### External Variables

#### Differential

None.

#### Algebraic

Symbol              | Units  | Description                            | Note
--------------------|--------|----------------------------------------|--------------------------------
$V_r$               | [p.u.] | Terminal voltage, real component       | Bus input
$V_i$               | [p.u.] | Terminal voltage, imaginary component  | Bus input
$f$                 | [p.u.] | Bus frequency, absolute per unit       | Signal port `freq`
$f_\mathrm{ref}$    | [p.u.] | Frequency reference, absolute per unit | Signal port `freqref`
$P_\mathrm{ref}$    | [p.u.] | Active-power reference                 | Signal port `pref`; system base
$Q_\mathrm{ref}$    | [p.u.] | Reactive-power reference               | Signal port `qref`; system base
$\phi_\mathrm{ref}$ | [rad]  | Power-factor angle reference           | Signal port `pfaref`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`linseg`](../../../../CommonMath.md#linear-segment), [`max`](../../../../CommonMath.md#maximum).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_D &= \text{max}(V_\mathrm{meas}, V_D^{\min}) \\
  I_{qv} &= \text{clamp}\left(K_\mathrm{qv}\,\text{deadband2}(V_\mathrm{ref0} - V_\mathrm{meas};\, D_1, D_2);\, I_{ql1}, I_{qh1}\right) \\
  F_V &= \text{linseg}(V_\mathrm{meas};\, V_{l0}, V_{l1}, 1)\left[1 - \text{linseg}(V_\mathrm{meas};\, V_{h1}, V_{h0}, 1)\right] \\
  P_\mathrm{drp} &= \dfrac{1}{\omega_0}\text{droop}\left(\text{deadband2}\left(\omega_0(f_\mathrm{ref} - f_\mathrm{meas});\, \omega_0 D_\mathrm{bd1}^f, \omega_0 D_\mathrm{bd2}^f\right);\, D_\mathrm{dn}, D_\mathrm{up}\right) \\
  e_P^\mathrm{lim} &= \text{clamp}(k_\mathrm{base}P_\mathrm{ref} - P_\mathrm{meas} + P_\mathrm{drp};\, e_P^{\min}, e_P^{\max}) \\
  I_\mathrm{h} &= s_\mathrm{PQ}I_p^\mathrm{cmd} + (1 - s_\mathrm{PQ})I_q^\mathrm{cmd} \\
  I_\mathrm{c} &= \text{sqrtramp}\left((I^{\max} - I_\mathrm{h})(I^{\max} + I_\mathrm{h})\right) \\
  I_p^{\max} &= s_\mathrm{PQ}I^{\max} + (1 - s_\mathrm{PQ})I_\mathrm{c} \\
  I_q^{\max} &= (1 - s_\mathrm{PQ})I^{\max} + s_\mathrm{PQ}I_\mathrm{c} \\
  I_p^\mathrm{c} &= \text{clamp}(I_p;\, -I^{\max}, I^{\max}) \\
  I_q^\mathrm{c} &= \text{clamp}(I_q;\, -I^{\max}, I^{\max}) \\
  I_{p\mathrm{t}}^{\max} &= s_\mathrm{PQ}I^{\max} + (1 - s_\mathrm{PQ})\text{sqrtramp}\left((I^{\max} - I_q^\mathrm{c})(I^{\max} + I_q^\mathrm{c})\right) \\
  I_{q\mathrm{t}}^{\max} &= (1 - s_\mathrm{PQ})I^{\max} + s_\mathrm{PQ}\text{sqrtramp}\left((I^{\max} - I_p^\mathrm{c})(I^{\max} + I_p^\mathrm{c})\right) \\
  I_{p\mathrm{t}} &= \text{clamp}(I_p;\, -I_{p\mathrm{t}}^{\max}, I_{p\mathrm{t}}^{\max}) \\
  I_{q\mathrm{t}} &= \text{clamp}(I_q;\, -I_{q\mathrm{t}}^{\max}, I_{q\mathrm{t}}^{\max})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_\mathrm{meas} + \dfrac{1}{T_\mathrm{rv}}(E_C - V_\mathrm{meas}) \\
  0 &= -\dot{P}_\mathrm{meas} + \dfrac{1}{T_\mathrm{p}}(P_\mathrm{ord} - P_\mathrm{meas}) \\
  0 &= -\dot{Q}_V + \dfrac{1}{T_\mathrm{iq}}\left[\dfrac{1}{V_D}\left(s_\mathrm{PF}P_\mathrm{meas}\tan\phi_\mathrm{ref} + (1 - s_\mathrm{PF})k_\mathrm{base}Q_\mathrm{ref}\right) - Q_V\right] \\
  0 &= -\dot{I}_q + \dfrac{1}{T_\mathrm{g}}(MI_q^\mathrm{cmd} - I_q) \\
  0 &= -\dot{M} + \dfrac{1}{T_v}\left[1 + s_\mathrm{trip}(F_V - 1) - M\right] \\
  0 &= -\dot{f}_\mathrm{meas} + \dfrac{1}{T_\mathrm{rf}}(f - f_\mathrm{meas}) \\
  0 &= -\dot{x}_\mathrm{PI} + s_\mathrm{freq}\left(r_P\left[P^\mathrm{PI} - \text{clamp}(x_\mathrm{PI};\, P^{\min}, P^{\max})\right] + k_P\,\text{antiwindup}(x_\mathrm{PI}, e_P^\mathrm{lim};\, P^{\min}, P^{\max})\right) \\
  0 &= -\dot{P}_\mathrm{rl} + \text{clamp}\left(\dfrac{1}{T_\mathrm{rl}}\left[s_\mathrm{freq}P^\mathrm{PI} + (1 - s_\mathrm{freq})k_\mathrm{base}P_\mathrm{ref} - P_\mathrm{rl}\right];\, R_P^{\min}, R_P^{\max}\right) \\
  0 &= -\dot{P}_\mathrm{ord} + \text{antiwindup}\left(P_\mathrm{ord}, \dfrac{1}{T_\mathrm{pord}}(P_\mathrm{rl} - P_\mathrm{ord});\, P^{\min}, P^{\max}\right) \\
  0 &= -\dot{I}_p + \text{rrpwr}\left(I_p, \dfrac{1}{T_\mathrm{g}}(MI_p^\mathrm{cmd} - I_p);\, R_p\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -P^\mathrm{PI} + \text{clamp}(K_\mathrm{pg}e_P^\mathrm{lim} + x_\mathrm{PI};\, P^{\min}, P^{\max}) \\
  0 &= -I_p^\mathrm{cmd} + \text{clamp}\left(\dfrac{P_\mathrm{ord}}{V_D};\, -s_\mathrm{st}I_p^{\max}, I_p^{\max}\right) \\
  0 &= -I_q^\mathrm{cmd} + \text{clamp}(Q_V + I_{qv};\, -I_q^{\max}, I_q^{\max}) \\
  0 &= -k_\mathrm{base} E_C I_r + V_r I_{p\mathrm{t}} + V_i I_{q\mathrm{t}} \\
  0 &= -k_\mathrm{base} E_C I_i + V_i I_{p\mathrm{t}} - V_r I_{q\mathrm{t}} \\
  0 &= -P^\mathrm{br} + V_r I_r + V_i I_i \\
  0 &= -Q^\mathrm{br} + V_i I_r - V_r I_i
\end{aligned}
```

### External Equations

```math
\begin{aligned}
  \Delta I_r^\mathrm{bus} &+= I_r \\
  \Delta I_i^\mathrm{bus} &+= I_i
\end{aligned}
```

## Initialization

### Input Initialization

```math
\begin{aligned}
  V_r, V_i &\leftarrow \text{terminal bus voltage} \\
  I_r, I_i &\leftarrow \text{terminal current of the state file} \\
  f &\leftarrow \text{bus frequency, absolute per unit or 1.0} \\
  f_\mathrm{ref} &\leftarrow \text{frequency reference, absolute per unit or 1.0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  P^\mathrm{br} &\leftarrow V_r I_r + V_i I_i \\
  Q^\mathrm{br} &\leftarrow V_i I_r - V_r I_i \\
  V_\mathrm{meas} &\leftarrow E_C \\
  f_\mathrm{meas} &\leftarrow f \\
  M &\leftarrow 1 + s_\mathrm{trip}(F_V - 1) \\
  I_{p\mathrm{t}} &\leftarrow \dfrac{k_\mathrm{base}P^\mathrm{br}}{E_C} \\
  I_{q\mathrm{t}} &\leftarrow \dfrac{k_\mathrm{base}Q^\mathrm{br}}{E_C} \\
  I_{p\mathrm{t}}^{\max} &\leftarrow s_\mathrm{PQ}I^{\max} + (1 - s_\mathrm{PQ})\text{sqrtramp}\left((I^{\max} - I_{q\mathrm{t}})(I^{\max} + I_{q\mathrm{t}})\right) \\
  I_{q\mathrm{t}}^{\max} &\leftarrow (1 - s_\mathrm{PQ})I^{\max} + s_\mathrm{PQ}\text{sqrtramp}\left((I^{\max} - I_{p\mathrm{t}})(I^{\max} + I_{p\mathrm{t}})\right) \\
  I_p &\leftarrow \text{clamp}^{-1}(I_{p\mathrm{t}};\, -I_{p\mathrm{t}}^{\max}, I_{p\mathrm{t}}^{\max}) \\
  I_q &\leftarrow \text{clamp}^{-1}(I_{q\mathrm{t}};\, -I_{q\mathrm{t}}^{\max}, I_{q\mathrm{t}}^{\max}) \\
  I_p^\mathrm{cmd} &\leftarrow \dfrac{I_p}{M} \\
  I_q^\mathrm{cmd} &\leftarrow \dfrac{I_q}{M} \\
  I_\mathrm{h} &\leftarrow s_\mathrm{PQ}I_p^\mathrm{cmd} + (1 - s_\mathrm{PQ})I_q^\mathrm{cmd} \\
  I_\mathrm{c} &\leftarrow \text{sqrtramp}\left((I^{\max} - I_\mathrm{h})(I^{\max} + I_\mathrm{h})\right) \\
  I_p^{\max} &\leftarrow s_\mathrm{PQ}I^{\max} + (1 - s_\mathrm{PQ})I_\mathrm{c} \\
  I_q^{\max} &\leftarrow (1 - s_\mathrm{PQ})I^{\max} + s_\mathrm{PQ}I_\mathrm{c} \\
  P_\mathrm{ord} &\leftarrow V_D\,\text{clamp}^{-1}(I_p^\mathrm{cmd};\, -s_\mathrm{st}I_p^{\max}, I_p^{\max}) \\
  Q_V &\leftarrow \text{clamp}^{-1}(I_q^\mathrm{cmd};\, -I_q^{\max}, I_q^{\max}) - I_{qv} \\
  P_\mathrm{meas} &\leftarrow P_\mathrm{ord} \\
  P_\mathrm{rl} &\leftarrow P_\mathrm{ord} \\
  P_\mathrm{c} &\leftarrow P_\mathrm{rl} + T_\mathrm{rl}\,\text{clamp}^{-1}(0;\, R_P^{\min}, R_P^{\max}) \\
  x_\mathrm{PI} &\leftarrow \begin{cases} \text{clamp}^{-1}(P_\mathrm{c};\, P^{\min}, P^{\max}) & s_\mathrm{freq} = 1 \\ P_\mathrm{c} & s_\mathrm{freq} = 0 \end{cases} \\
  P^\mathrm{PI} &\leftarrow \text{clamp}(x_\mathrm{PI};\, P^{\min}, P^{\max}) \\
  P_\mathrm{drp} &\leftarrow \dfrac{1}{\omega_0}\text{droop}\left(\text{deadband2}\left(\omega_0(f_\mathrm{ref} - f_\mathrm{meas});\, \omega_0 D_\mathrm{bd1}^f, \omega_0 D_\mathrm{bd2}^f\right);\, D_\mathrm{dn}, D_\mathrm{up}\right)
\end{aligned}
```

Initialization rejects a terminal current or a current command at or beyond its
limits, a zero $M$, $P_\mathrm{ord}$ outside its limits, or at them with
$s_\mathrm{freq} = 1$, and zero $P_\mathrm{ord}$ with $s_\mathrm{PF} = 1$ and
nonzero $Q_V$.

### Output Initialization

```math
\begin{aligned}
  P_\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}\begin{cases} P_\mathrm{meas} - P_\mathrm{drp} + \text{clamp}^{-1}(0;\, e_P^{\min}, e_P^{\max}) & s_\mathrm{freq} = 1 \\ P_\mathrm{c} & s_\mathrm{freq} = 0 \end{cases} \\
  Q_\mathrm{ref} &\leftarrow \dfrac{V_D Q_V}{k_\mathrm{base}} \\
  \phi_\mathrm{ref} &\leftarrow \arctan\dfrac{V_D Q_V}{P_\mathrm{meas}}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|----------------------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | $P^\mathrm{br}$ (system base)
`q`     | [p.u.] | Reactive power into the bus           | $Q^\mathrm{br}$ (system base)
`ip`    | [p.u.] | Active current                        | $I_p$ (component base)
`iq`    | [p.u.] | Reactive current                      | $I_q$ (component base)
`mult`  | [-]    | Connected fraction                    | $M$
`pord`  | [p.u.] | Active-power order                    | $P_\mathrm{ord}$ (component base)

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
