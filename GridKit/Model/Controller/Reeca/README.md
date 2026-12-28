# REECA

REECA is a WECC renewable electrical-control model with power-factor,
reactive-power, voltage, and active-power command paths and voltage-dependent
current limits for an inverter-coupled resource.

## Notes

- PowerWorld takes the base of the converter when `mva` is zero. GridKit requires
  `mva`, which must be that of the converter.
- In direct-voltage mode, that is with $s_Q=1$ and $s_V=0$, `qext` is a
  terminal-voltage reference instead of a reactive power.
- The WECC model adds the reactive-current injection only while the voltage is
  outside $V_\mathrm{dip}$ and $V_\mathrm{up}$. GridKit adds it at every
  voltage.
- The WECC model keeps the injection and the active-current limit for a time
  after a voltage dip. GridKit requires $T_\mathrm{hld}=T_\mathrm{hld2}=0$, so
  $I_q^\mathrm{frz}$ is unused.
- PowerWorld's Governor Response Limits modes `Down Only` and `Fixed` are not
  modeled.

## Block Diagram

![](../../../../docs/Figures/PhasorDynamics_REECA_Diagram.png)

Figure 1: REECA electrical-control model. Figure courtesy of the
[PowerWorld REEC_A model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20REEC_A.htm).

## Model Parameters

Symbol                      | Units     | JSON        | Description                                                                         | Typical Value | Note
----------------------------|-----------|-------------|-------------------------------------------------------------------------------------|---------------|-----------------------------------------------------------------------------
$S^\mathrm{base}$           | [MVA]     | `mva`       | Component power base                                                                | Required      |
$s_\mathrm{pf}$             | [boolean] | `PfFlag`    | Power-factor control selector                                                       | `false`       | `true` = power-factor control, `false` = reactive-power control
$s_V$                       | [boolean] | `VFlag`     | Voltage-reference selector when QFlag is enabled                                    | `false`       | `true` = voltage reference from the reactive-power PI, `false` = from `qext`
$s_Q$                       | [boolean] | `QFlag`     | Reactive-path selector                                                              | `false`       | `true` = voltage control, `false` = reactive-current lag
$s_P$                       | [boolean] | `Pflag`     | Active-power reference speed selector                                               | `false`       | `true` = reference times $1+\omega$, `false` = reference
$s_\mathrm{pq}$             | [boolean] | `Pqflag`    | Converter current-priority selector                                                 | `false`       | `true` = active-current priority, `false` = reactive-current priority
$T_\mathrm{rv}$             | [s]       | `Trv`       | Voltage-measurement filter time constant                                            | 0.02          | State 1 in Fig. 1
$T_\mathrm{p}$              | [s]       | `Tp`        | Electrical-power measurement filter time constant                                   | 0.0           | State 2 in Fig. 1
$V^\mathrm{ref}$            | [p.u.]    | `Vref0`     | Reactive-current-injection voltage reference                                        | Initial $V_T$ |
$V_1^\mathrm{ref}$          | [p.u.]    | `Vref1`     | Voltage-command bias                                                                | 0.0           |
$V_\mathrm{dip}$            | [p.u.]    | `Vdip`      | Low-voltage threshold for the voltage-band gate                                     | 0.85          |
$V_\mathrm{up}$             | [p.u.]    | `Vup`       | High-voltage threshold for the voltage-band gate                                    | 1.15          |
$D_1^\mathrm{db}$           | [p.u.]    | `dbd1`      | Lower deadband threshold for voltage-error response                                 | 0.0           |
$D_2^\mathrm{db}$           | [p.u.]    | `dbd2`      | Upper deadband threshold for voltage-error response                                 | 0.0           |
$K_\mathrm{qv}$             | [p.u.]    | `kqv`       | Reactive-current injection gain                                                     | 5.0           |
$I_{q,\mathrm{inj}}^{\min}$ | [p.u.]    | `Iql1`      | Minimum reactive-current injection on component base                                | -1.1          |
$I_{q,\mathrm{inj}}^{\max}$ | [p.u.]    | `Iqh1`      | Maximum reactive-current injection on component base                                | 1.1           |
$I_q^\mathrm{frz}$          | [p.u.]    | `Iqfrz`     | Reactive-current injection after a voltage dip, unused without Thld                 | 0.0           |
$T_\mathrm{hld}$            | [s]       | `Thld`      | Delay of the reactive-current injection after a voltage dip, which is not supported | 0.0           |
$T_\mathrm{hld2}$           | [s]       | `Thld2`     | Delay of the active-current limit after a voltage dip, which is not supported       | 0.0           |
$Q^{\max}$                  | [p.u.]    | `Qmax`      | Maximum reactive-power control output on component base                             | 0.436         |
$Q^{\min}$                  | [p.u.]    | `Qmin`      | Minimum reactive-power control output on component base                             | -0.436        |
$K_\mathrm{qp}$             | [p.u.]    | `Kqp`       | Reactive-power controller proportional gain                                         | 0.0           |
$K_\mathrm{qi}$             | [p.u./s]  | `Kqi`       | Reactive-power controller integral gain                                             | 0.1           |
$V^{\max}$                  | [p.u.]    | `Vmax`      | Maximum voltage-control output                                                      | 1.1           |
$V^{\min}$                  | [p.u.]    | `Vmin`      | Minimum voltage-control output                                                      | 0.9           |
$K_\mathrm{vp}$             | [p.u.]    | `Kvp`       | Voltage controller proportional gain                                                | 18.0          |
$K_\mathrm{vi}$             | [p.u./s]  | `Kvi`       | Voltage controller integral gain                                                    | 5.0           |
$T_\mathrm{iq}$             | [s]       | `Tiq`       | Reactive-current command lag time constant                                          | 0.02          | State 5 in Fig. 1
$T_\mathrm{pord}$           | [s]       | `Tpord`     | Active-power order filter time constant                                             | 0.02          | State 6 in Fig. 1
$R_P^{\max}$                | [p.u./s]  | `dPmax`     | Positive active-power order ramp-rate limit on component base                       | 99.0          |
$R_P^{\min}$                | [p.u./s]  | `dPmin`     | Negative active-power order ramp-rate limit on component base                       | -99.0         |
$P^{\max}$                  | [p.u.]    | `Pmax`      | Maximum active-power order on component base                                        | 1.0           |
$P^{\min}$                  | [p.u.]    | `Pmin`      | Minimum active-power order on component base                                        | 0.0           |
$I^{\max}$                  | [p.u.]    | `Imax`      | Maximum converter current on component base                                         | 1.3           |
$V_{q,k}$                   | [p.u.]    | `Vq1`-`Vq4` | Voltage point $k$ of the reactive-current limit                                     | 0.0           | $k=1,\ldots,4$
$I_{q,k}$                   | [p.u.]    | `Iq1`-`Iq4` | Current point $k$ of the reactive-current limit                                     | 0.0           | $k=1,\ldots,4$
$V_{p,k}$                   | [p.u.]    | `Vp1`-`Vp4` | Voltage point $k$ of the active-current limit                                       | 0.0           | $k=1,\ldots,4$
$I_{p,k}$                   | [p.u.]    | `Ip1`-`Ip4` | Current point $k$ of the active-current limit                                       | 0.0           | $k=1,\ldots,4$

### Parameter Validation

A valid REECA parameter set must satisfy the following conditions:

```math
\begin{aligned}
  S^\mathrm{base} &> 0 \\
  V^\mathrm{ref} &> 0 \\
  T_\mathrm{rv}, T_\mathrm{p}, T_\mathrm{iq}, T_\mathrm{pord} &\ge 0 \\
  T_\mathrm{hld}, T_\mathrm{hld2} &= 0 \\
  V_\mathrm{dip} &< V_\mathrm{up} \\
  D_1^\mathrm{db} &\le 0 \le D_2^\mathrm{db} \\
  K_\mathrm{qv}, K_\mathrm{qp}, K_\mathrm{qi}, K_\mathrm{vp}, K_\mathrm{vi} &\ge 0 \\
  I_{q,\mathrm{inj}}^{\min} &\le I_{q,\mathrm{inj}}^{\max} \\
  Q^{\min} &\le Q^{\max} \\
  V^{\min} &\le V^{\max} \\
  R_P^{\min} &< 0 < R_P^{\max} \\
  P^{\min} &\le P^{\max} \\
  I^{\max} &> 0 \\
  V_{q,k} &< V_{q,k+1}, \quad k \in \{1,2,3\}, \quad s_\mathrm{vdl1} = 1 \\
  V_{p,k} &< V_{p,k+1}, \quad k \in \{1,2,3\}, \quad s_\mathrm{vdl2} = 1 \\
  I_{q,k}, I_{p,k} &\ge 0, \quad k \in \{1,\ldots,4\}
\end{aligned}
```

### Model Derived Parameters

Let $\epsilon_T = 10^{-3}\ \mathrm{s}$. A time constant below $\epsilon_T$ is
raised to that floor in place, so every equation below uses the raised value:

```math
\begin{aligned}
  T_x &\leftarrow \text{max}(T_x, \epsilon_T), \quad x \in \{\mathrm{rv}, \mathrm{p}, \mathrm{iq}, \mathrm{pord}\} \\
  s_\mathrm{pf}^\mathrm{off} &= 1 - s_\mathrm{pf} \\
  s_Q^\mathrm{off} &= 1 - s_Q \\
  s_Q^\mathrm{PI} &= s_Qs_V \\
  s_V^\mathrm{ref} &= s_Q(1 - s_V) \\
  s_Q^\mathrm{ref} &= 1 - s_V^\mathrm{ref} \\
  s_\mathrm{pq}^\mathrm{off} &= 1 - s_\mathrm{pq} \\
  s_\mathrm{vdl1} &= \begin{cases}
    0 & V_{q,k} = I_{q,k} = 0, \quad k \in \{1,\ldots,4\} \\
    1 & \text{otherwise}
  \end{cases} \\
  s_\mathrm{vdl2} &= \begin{cases}
    0 & V_{p,k} = I_{p,k} = 0, \quad k \in \{1,\ldots,4\} \\
    1 & \text{otherwise}
  \end{cases} \\
  \text{VDL}_1(x) &= I_{q,1} + \sum_{k=1}^{3}\text{linseg}(x; V_{q,k}, V_{q,k+1}, I_{q,k+1} - I_{q,k}) \\
  \text{VDL}_2(x) &= I_{p,1} + \sum_{k=1}^{3}\text{linseg}(x; V_{p,k}, V_{p,k+1}, I_{p,k+1} - I_{p,k}) \\
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{10^6 S^\mathrm{base}}
\end{aligned}
```

Multiplying by $k_\mathrm{base}$ converts a power or a current from the system
base to the component base. $S^\mathrm{sys}$ is the system power base in VA.

## Model Ports

Name     | Port   | Init  | Description
---------|--------|-------|----------------------------------------------------------------------------------------------
`vt`     | Input  | Known | Terminal voltage magnitude
`pe`     | Input  | Known | Electrical active-power feedback on system base
`qgen`   | Input  | Known | Reactive-power feedback on system base
`qext`   | Input  | Known | Reactive-power reference on system base, or terminal-voltage reference in direct-voltage mode
`pfaref` | Input  | Known | Power-factor angle reference
`pref`   | Input  | Known | Active-power reference on system base
`speed`  | Input  | Known | Generator speed deviation
`iqcmd`  | Output | Known | Reactive-current command on system base
`ipcmd`  | Output | Known | Active-current command on system base

## Model Variables

### Internal Variables

#### Differential

Symbol            | Units  | Description                        | Note
------------------|--------|------------------------------------|------------------
$V^\mathrm{meas}$ | [p.u.] | Filtered terminal voltage          | State 1 in Fig. 1
$P^\mathrm{meas}$ | [p.u.] | Filtered electrical power          | State 2 in Fig. 1
$x_Q^\mathrm{PI}$ | [p.u.] | Reactive-power PI state            | State 3 in Fig. 1
$x_V^\mathrm{PI}$ | [p.u.] | Voltage-control PI state           | State 4 in Fig. 1
$Q_V$             | [p.u.] | Reactive-current command lag state | State 5 in Fig. 1
$P^\mathrm{ord}$  | [p.u.] | Filtered active-power order        | State 6 in Fig. 1

#### Algebraic

Symbol                          | Units    | Description                             | Note
--------------------------------|----------|-----------------------------------------|--------------------------
$V_\mathrm{safe}^\mathrm{meas}$ | [p.u.]   | Safe measured voltage                   |
$s_\mathrm{dip}$                | [-]      | Voltage-band gate                       |
$I_q^\mathrm{inj}$              | [p.u.]   | Reactive-current injection              |
$Q^\mathrm{ref}$                | [p.u.]   | Reactive-power reference                |
$e_Q$                           | [p.u.]   | Reactive-power error                    |
$V_Q^\mathrm{PI}$               | [p.u.]   | Reactive-power PI output                |
$e_V^\mathrm{PI}$               | [p.u.]   | Voltage-control error                   |
$r_P^\mathrm{ord}$              | [p.u./s] | Limited active-power order rate         |
$I_L^\mathrm{cap}$              | [p.u.]   | Off-axis current capacity               |
$I_q^{\max}$                    | [p.u.]   | Reactive-current limit                  |
$I_p^{\max}$                    | [p.u.]   | Active-current limit                    |
$I_q^\mathrm{base}$             | [p.u.]   | Voltage-controller current              |
$I_q^\mathrm{raw}$              | [p.u.]   | Pre-limit reactive-current command      |
$I_q^\mathrm{cmd}$              | [p.u.]   | Reactive-current command on system base | Published through `iqcmd`
$I_p^\mathrm{cmd}$              | [p.u.]   | Active-current command on system base   | Published through `ipcmd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol              | Units  | Description                                                                                   | Note
--------------------|--------|-----------------------------------------------------------------------------------------------|---------------------
$V_T$               | [p.u.] | Terminal voltage magnitude                                                                    | Signal port `vt`
$P_\mathrm{e}$      | [p.u.] | Electrical active-power feedback on system base                                               | Signal port `pe`
$Q^\mathrm{gen}$    | [p.u.] | Reactive-power feedback on system base                                                        | Signal port `qgen`
$Q^\mathrm{ext}$    | [p.u.] | Reactive-power reference on system base, or terminal-voltage reference in direct-voltage mode | Signal port `qext`
$\phi^\mathrm{ref}$ | [rad]  | Power-factor angle reference                                                                  | Signal port `pfaref`
$P^\mathrm{ref}$    | [p.u.] | Active-power reference on system base                                                         | Signal port `pref`
$\omega$            | [p.u.] | Generator speed deviation                                                                     | Signal port `speed`

## Model Equations

Smooth functions: [`antiwindup`](../../../CommonMath.md#antiwindup), [`clamp`](../../../CommonMath.md#clamp), [`deadband2`](../../../CommonMath.md#type-ii-deadband), [`inside`](../../../CommonMath.md#inside), [`linseg`](../../../CommonMath.md#linear-segment), [`max`](../../../CommonMath.md#maximum), [`min`](../../../CommonMath.md#minimum).

Define the command with priority and the limits of the current circle:

```math
\begin{aligned}
  I^\mathrm{high} &= k_\mathrm{base}(s_\mathrm{pq}I_p^\mathrm{cmd} + s_\mathrm{pq}^\mathrm{off}I_q^\mathrm{cmd}) \\
  I_q^\mathrm{lim} &= s_\mathrm{pq}I_L^\mathrm{cap} + s_\mathrm{pq}^\mathrm{off}I^{\max} \\
  I_p^\mathrm{lim} &= s_\mathrm{pq}I^{\max} + s_\mathrm{pq}^\mathrm{off}I_L^\mathrm{cap}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}^\mathrm{meas} + \dfrac{1}{T_\mathrm{rv}}(V_T - V^\mathrm{meas}) \\
  0 &= -\dot{P}^\mathrm{meas} + \dfrac{1}{T_\mathrm{p}}(k_\mathrm{base}P_\mathrm{e} - P^\mathrm{meas}) \\
  0 &= -\dot{x}_Q^\mathrm{PI} + s_Q^\mathrm{PI}s_\mathrm{dip}\,\text{antiwindup}(K_\mathrm{qp}e_Q + x_Q^\mathrm{PI}, K_\mathrm{qi}e_Q; V^{\min}, V^{\max}) \\
  0 &= -\dot{x}_V^\mathrm{PI} + s_Qs_\mathrm{dip}\,\text{antiwindup}(K_\mathrm{vp}e_V^\mathrm{PI} + x_V^\mathrm{PI}, K_\mathrm{vi}e_V^\mathrm{PI}; -I_q^{\max}, I_q^{\max}) \\
  0 &= -\dot{Q}_V + \dfrac{1}{T_\mathrm{iq}}s_Q^\mathrm{off}s_\mathrm{dip}\left(\dfrac{1}{V_\mathrm{safe}^\mathrm{meas}}Q^\mathrm{ref} - Q_V\right) \\
  0 &= -\dot{P}^\mathrm{ord} + s_\mathrm{dip}\,\text{antiwindup}(P^\mathrm{ord}, r_P^\mathrm{ord}; P^{\min}, P^{\max})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_\mathrm{safe}^\mathrm{meas} + \text{max}(V^\mathrm{meas}, 0.01) \\
  0 &= -s_\mathrm{dip} + \text{inside}(V_T; V_\mathrm{dip}, V_\mathrm{up}) \\
  0 &= -I_q^\mathrm{inj} + \text{clamp}(K_\mathrm{qv}\,\text{deadband2}(V^\mathrm{ref} - V^\mathrm{meas}; D_1^\mathrm{db}, D_2^\mathrm{db}); I_{q,\mathrm{inj}}^{\min}, I_{q,\mathrm{inj}}^{\max}) \\
  0 &= -Q^\mathrm{ref} + s_Q^\mathrm{ref}\left(s_\mathrm{pf}P^\mathrm{meas}\tan(\phi^\mathrm{ref}) + s_\mathrm{pf}^\mathrm{off}k_\mathrm{base}Q^\mathrm{ext}\right) \\
  0 &= -e_Q + \text{clamp}(Q^\mathrm{ref}; Q^{\min}, Q^{\max}) - k_\mathrm{base}Q^\mathrm{gen} \\
  0 &= -V_Q^\mathrm{PI} + \text{clamp}(K_\mathrm{qp}e_Q + x_Q^\mathrm{PI}; V^{\min}, V^{\max}) \\
  0 &= -e_V^\mathrm{PI} + s_Q^\mathrm{PI}V_Q^\mathrm{PI} + s_V^\mathrm{ref}\text{clamp}(Q^\mathrm{ext} + V_1^\mathrm{ref}; V^{\min}, V^{\max}) - s_QV^\mathrm{meas} \\
  0 &= -r_P^\mathrm{ord} + \text{aslew}\left(\dfrac{1}{T_\mathrm{pord}}((1 + s_P\omega)k_\mathrm{base}P^\mathrm{ref} - P^\mathrm{ord}); R_P^{\min}, R_P^{\max}\right) \\
  0 &= -I_L^\mathrm{cap} + \text{sqrtramp}\left((I^{\max} - I^\mathrm{high})(I^{\max} + I^\mathrm{high})\right) \\
  0 &= -I_q^{\max} + s_\mathrm{vdl1}\,\text{min}(\text{VDL}_1(V^\mathrm{meas}), I_q^\mathrm{lim}) + (1 - s_\mathrm{vdl1})I_q^\mathrm{lim} \\
  0 &= -I_p^{\max} + s_\mathrm{vdl2}\,\text{min}(\text{VDL}_2(V^\mathrm{meas}), I_p^\mathrm{lim}) + (1 - s_\mathrm{vdl2})I_p^\mathrm{lim} \\
  0 &= -I_q^\mathrm{base} + \text{clamp}(K_\mathrm{vp}e_V^\mathrm{PI} + x_V^\mathrm{PI}; -I_q^{\max}, I_q^{\max}) \\
  0 &= -I_q^\mathrm{raw} + s_QI_q^\mathrm{base} + s_Q^\mathrm{off}Q_V + I_q^\mathrm{inj} \\
  0 &= -k_\mathrm{base}I_q^\mathrm{cmd} + \text{clamp}(I_q^\mathrm{raw}; -I_q^{\max}, I_q^{\max}) \\
  0 &= -k_\mathrm{base}I_p^\mathrm{cmd} + \text{clamp}\left(\dfrac{1}{V_\mathrm{safe}^\mathrm{meas}}P^\mathrm{ord}; 0, I_p^{\max}\right)
\end{aligned}
```

A negative $I_q^{\max}$ or $I_p^{\max}$ limits as zero.
[Appendix A](#appendix-a-aslew) defines `aslew`, and
[Appendix B](#appendix-b-sqrtramp) defines `sqrtramp`.

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  V_T &\leftarrow \text{terminal-voltage magnitude} \\
  P_\mathrm{e}, Q^\mathrm{gen} &\leftarrow \text{power of the converter on system base} \\
  Q^\mathrm{ext} &\leftarrow \text{reactive-power or terminal-voltage reference} \\
  \phi^\mathrm{ref} &\leftarrow \text{power-factor angle reference} \\
  P^\mathrm{ref} &\leftarrow \text{active-power reference on system base} \\
  \omega &\leftarrow \text{generator speed deviation} \\
  I_q^\mathrm{cmd}, I_p^\mathrm{cmd} &\leftarrow \text{current commands on system base}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero. Without `Vref0`, the
reference $V^\mathrm{ref}$ is $V_T$. `inverseClamp` inverts the smooth
[`clamp`](../../../CommonMath.md#clamp).

```math
\begin{aligned}
  V^\mathrm{meas} &\leftarrow V_T \\
  P^\mathrm{meas} &\leftarrow k_\mathrm{base}P_\mathrm{e} \\
  P^\mathrm{ord} &\leftarrow (1 + s_P\omega)k_\mathrm{base}P^\mathrm{ref} \\
  r_P^\mathrm{ord} &\leftarrow 0 \\
  V_\mathrm{safe}^\mathrm{meas} &\leftarrow \text{max}(V_T, 0.01) \\
  s_\mathrm{dip} &\leftarrow \text{inside}(V_T; V_\mathrm{dip}, V_\mathrm{up}) \\
  I_q^\mathrm{inj} &\leftarrow \text{clamp}(K_\mathrm{qv}\,\text{deadband2}(V^\mathrm{ref} - V_T; D_1^\mathrm{db}, D_2^\mathrm{db}); I_{q,\mathrm{inj}}^{\min}, I_{q,\mathrm{inj}}^{\max}) \\
  Q^\mathrm{ref} &\leftarrow s_Q^\mathrm{ref}\left(s_\mathrm{pf}P^\mathrm{meas}\tan(\phi^\mathrm{ref}) + s_\mathrm{pf}^\mathrm{off}k_\mathrm{base}Q^\mathrm{ext}\right) \\
  e_Q &\leftarrow \text{clamp}(Q^\mathrm{ref}; Q^{\min}, Q^{\max}) - k_\mathrm{base}Q^\mathrm{gen} \\
  Q_V &\leftarrow \dfrac{1}{V_\mathrm{safe}^\mathrm{meas}}s_Q^\mathrm{off}Q^\mathrm{ref} \\
  I_L^\mathrm{cap} &\leftarrow \text{sqrtramp}\left((I^{\max} - I^\mathrm{high})(I^{\max} + I^\mathrm{high})\right) \\
  I_q^{\max} &\leftarrow s_\mathrm{vdl1}\,\text{min}(\text{VDL}_1(V^\mathrm{meas}), I_q^\mathrm{lim}) + (1 - s_\mathrm{vdl1})I_q^\mathrm{lim} \\
  I_p^{\max} &\leftarrow s_\mathrm{vdl2}\,\text{min}(\text{VDL}_2(V^\mathrm{meas}), I_p^\mathrm{lim}) + (1 - s_\mathrm{vdl2})I_p^\mathrm{lim} \\
  x_Q^\mathrm{PI} &\leftarrow s_Q^\mathrm{PI}\left(\text{inverseClamp}(V_T; V^{\min}, V^{\max}) - K_\mathrm{qp}e_Q\right) \\
  V_Q^\mathrm{PI} &\leftarrow \text{clamp}(K_\mathrm{qp}e_Q + x_Q^\mathrm{PI}; V^{\min}, V^{\max}) \\
  e_V^\mathrm{PI} &\leftarrow s_Q^\mathrm{PI}V_Q^\mathrm{PI} + s_V^\mathrm{ref}\text{clamp}(Q^\mathrm{ext} + V_1^\mathrm{ref}; V^{\min}, V^{\max}) - s_QV_T \\
  x_V^\mathrm{PI} &\leftarrow s_Q\left(\text{inverseClamp}(\text{inverseClamp}(k_\mathrm{base}I_q^\mathrm{cmd}; -I_q^{\max}, I_q^{\max}) - I_q^\mathrm{inj}; -I_q^{\max}, I_q^{\max}) - K_\mathrm{vp}e_V^\mathrm{PI}\right) \\
  I_q^\mathrm{base} &\leftarrow \text{clamp}(K_\mathrm{vp}e_V^\mathrm{PI} + x_V^\mathrm{PI}; -I_q^{\max}, I_q^{\max}) \\
  I_q^\mathrm{raw} &\leftarrow s_QI_q^\mathrm{base} + Q_V + I_q^\mathrm{inj}
\end{aligned}
```

Initialization rejects values that do not satisfy

```math
\begin{aligned}
  P^{\min} &\le P^\mathrm{ord} \le P^{\max} \\
  k_\mathrm{base}I_q^\mathrm{cmd} &= \text{clamp}(I_q^\mathrm{raw}; -I_q^{\max}, I_q^{\max}) \\
  k_\mathrm{base}I_p^\mathrm{cmd} &= \text{clamp}\left(\dfrac{1}{V_\mathrm{safe}^\mathrm{meas}}P^\mathrm{ord}; 0, I_p^{\max}\right) \\
  s_\mathrm{dip}s_Q^\mathrm{PI}K_\mathrm{qi}e_Q &= 0 \\
  s_\mathrm{dip}s_QK_\mathrm{vi}e_V^\mathrm{PI} &= 0
\end{aligned}
```

## Monitors

Monitor | Units  | Description                                 | Note
--------|--------|---------------------------------------------|-------------------
`iqcmd` | [p.u.] | Reactive-current command on system base     | $I_q^\mathrm{cmd}$
`ipcmd` | [p.u.] | Active-current command on system base       | $I_p^\mathrm{cmd}$
`vmeas` | [p.u.] | Filtered terminal voltage                   | $V^\mathrm{meas}$
`pmeas` | [p.u.] | Filtered electrical power on component base | $P^\mathrm{meas}$

## Appendix A: `aslew`

For $\ell<0<u$, REECA uses

```math
\text{aslew}(f; \ell, u) = \dfrac{f}{1 + \rho\left(\dfrac{1}{u}f - 1\right) + \rho\left(\dfrac{1}{\ell}f - 1\right)}
```

where $\rho$ is GridKit's smooth [`ramp`](../../../CommonMath.md#ramp). With
exact one-sided ramps this reduces to $\text{clamp}(f; \ell, u)$; the smooth
form preserves $\text{aslew}(0; \ell, u)=0$.

## Appendix B: `sqrtramp`

The off-axis capacity approaches $\sqrt{\text{max}(0, s)}$, where
$s=(I^{\max}-I^\mathrm{high})(I^{\max}+I^\mathrm{high})$. Let
$\kappa=100\epsilon_\mathrm{machine}/\mu$, with $\mu$ GridKit's
[smoothing scale](../../../CommonMath.md#primitives). REECA uses

```math
\begin{aligned}
  h_\kappa(s) &= \dfrac{1}{2}\left(s + \sqrt{s^2 + \kappa^2}\right) \\
  \text{sqrtramp}(s) &= \dfrac{\mu h_\kappa(s)}{\sqrt{\mu^2 h_\kappa(s) + 1}}
\end{aligned}
```

Both softenings are differentiable for every finite $s$. The narrow hinge
leaves a negligible positive capacity when the circle is closed or over-driven,
while preserving the current-command dependence through the transition.
Increasing $\mu$ recovers the exact current-circle leg.
