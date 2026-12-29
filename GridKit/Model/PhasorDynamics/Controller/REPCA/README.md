# REPCA

REPCA is a WECC renewable energy plant control model for inverter-coupled
resources.

> [!WARNING]
> GridKit does not yet apply the associated generator's Governor Response Limits
> modes `Down Only` and `Fixed` to REPCA.

## Notes

> [!NOTE]
> `freq` is optional because the regulated bus does not yet expose a frequency
> signal. With frequency control and nonzero droop enabled, omitting it holds
> frequency at 1.0 p.u. and logs a warning. `freq` and `freqref` use absolute
> per-unit frequency.

## Block Diagram

![REPCA plant-control block diagram](../../../../../docs/Figures/PhasorDynamics/REPCA/diagram.png)

Figure 1: REPCA plant-control model. Figure courtesy of
[PowerWorld REPC_A model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_PDF/Generator/Others/Plant%20Controller%20REPC_A.pdf).

## Model Parameters

All parameters are optional; omitted keys use the defaults below.

Symbol               | Units       | JSON        | Description                                     | Typical Value | Note
---------------------|-------------|-------------|-------------------------------------------------|---------------|-----------------------------------------------------------
$S^\mathrm{base}$    | [MVA]       | `mva`       | REPCA component power base                      | 100.0         | Set to the associated converter base
$s_\mathrm{comp}$    | [boolean]   | `VcompFlag` | Voltage-compensation selector                   | `true`        | `true` = line-drop compensation, `false` = reactive droop
$s_\mathrm{ref}$     | [boolean]   | `RefFlag`   | Reactive-loop reference selector                | `true`        | `true` = voltage control, `false` = reactive-power control
$s_\mathrm{freq}$    | [boolean]   | `Freqflag`  | Active-power output selector                    | `false`       | `true` = command enabled, `false` = zero output
$T_\mathrm{fltr}$    | [s]         | `Tfltr`     | Voltage and reactive-power filter time constant | 0.05          |
$V^\mathrm{frz}$     | [p.u.]      | `Vfrz`      | Reactive-power PI freeze-voltage threshold      | 0.7           |
$R_c$                | [p.u.]      | `Rc`        | Line-drop compensation resistance               | 0.0           | Component base
$X_c$                | [p.u.]      | `Xc`        | Line-drop compensation reactance                | 0.0           | Component base
$K_c$                | [p.u.]      | `Kc`        | Reactive-current compensation gain              | 1.0           |
$D_\mathrm{bd1}$     | [p.u.]      | `dbdlow`    | Lower reactive-loop deadband threshold          | 0.0           |
$D_\mathrm{bd2}$     | [p.u.]      | `dbdupper`  | Upper reactive-loop deadband threshold          | 0.0           |
$e^{\max}$           | [p.u.]      | `emax`      | Upper limit on the signed reactive-loop error   | 1.0           |
$e^{\min}$           | [p.u.]      | `emin`      | Lower limit on the signed reactive-loop error   | -1.0          |
$K_\mathrm{p}$       | [p.u.]      | `Kp`        | Reactive-power controller proportional gain     | 10.0          |
$K_\mathrm{i}$       | [p.u./s]    | `Ki`        | Reactive-power controller integral gain         | 10.0          |
$Q^{\max}$           | [p.u.]      | `Qmax`      | Maximum reactive-power command                  | 1.0           | Component base
$Q^{\min}$           | [p.u.]      | `Qmin`      | Minimum reactive-power command                  | -1.0          | Component base
$T_\mathrm{ft}$      | [s]         | `Tft`       | Reactive-command lead time constant             | 0.0           |
$T_\mathrm{fv}$      | [s]         | `Tfv`       | Reactive-command lag time constant              | 3.0           |
$T_\mathrm{p}$       | [s]         | `Tp`        | Active-power measurement filter time constant   | 0.0           |
$D_\mathrm{bd1}^{f}$ | [p.u.]      | `fdbd1`     | Lower frequency-error deadband threshold        | 0.0           |
$D_\mathrm{bd2}^{f}$ | [p.u.]      | `fdbd2`     | Upper frequency-error deadband threshold        | 0.0           |
$D_\mathrm{dn}$      | [p.u./p.u.] | `Ddn`       | Down-regulation (overfrequency) gain            | 20.0          |
$D_\mathrm{up}$      | [p.u./p.u.] | `Dup`       | Up-regulation (underfrequency) gain             | 0.0           |
$e_P^{\max}$         | [p.u.]      | `femax`     | Upper limit on the signed active-power error    | 1.0           |
$e_P^{\min}$         | [p.u.]      | `femin`     | Lower limit on the signed active-power error    | -1.0          |
$K_\mathrm{pg}$      | [p.u.]      | `Kpg`       | Active-power controller proportional gain       | 10.0          |
$K_\mathrm{ig}$      | [p.u./s]    | `Kig`       | Active-power controller integral gain           | 10.0          |
$P^{\max}$           | [p.u.]      | `Pmax`      | Maximum active-power command                    | 2.0           | Component base
$P^{\min}$           | [p.u.]      | `Pmin`      | Minimum active-power command                    | 0.0           | Component base
$T_\mathrm{lag}$     | [s]         | `Tlag`      | Active-power command lag time constant          | 3.0           |

### Parameter Validation

A valid REPCA parameter set must satisfy the following conditions:

```math
\begin{aligned}
  S^\mathrm{base} &> 0 \\
  T_\mathrm{fltr}, T_\mathrm{ft}, T_\mathrm{fv}, T_\mathrm{p}, T_\mathrm{lag} &\ge 0 \\
  K_\mathrm{p}, K_\mathrm{pg} &\ge 0 \\
  D_\mathrm{bd1} &\le 0 \le D_\mathrm{bd2} \\
  e^{\min} &\le 0 \le e^{\max} \\
  Q^{\min} &\le Q^{\max} \\
  D_\mathrm{bd1}^{f} &\le 0 \le D_\mathrm{bd2}^{f} \\
  D_\mathrm{dn},D_\mathrm{up} &\ge 0 \\
  e_P^{\min} &\le 0 \le e_P^{\max} \\
  P^{\min} &\le P^{\max}
\end{aligned}
```

All real parameters must be finite.

The power bases and both conversion ratios must also be finite and positive;
`verify()` also enforces Model Ports.

### Model Derived Parameters

Let $\epsilon_T=10^{-3}\ \mathrm{s}$. Smaller time constants are raised to that
floor with a warning:

```math
\begin{aligned}
  T_x &\leftarrow \max(T_x,\epsilon_T), \quad x\in\{\mathrm{fltr},\mathrm{fv},\mathrm{p},\mathrm{lag}\} \\
  s_\mathrm{comp}^\mathrm{off} &= 1 - s_\mathrm{comp} \\
  s_\mathrm{ref}^\mathrm{off} &= 1 - s_\mathrm{ref} \\
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  I_r^\mathrm{comp} &= k_\mathrm{base}I_r, \quad
  I_i^\mathrm{comp} = k_\mathrm{base}I_i
\end{aligned}
```

$S^\mathrm{sys}$ is the system power base; $k_\mathrm{base}$ converts system-base
power and current signals to component base. GridKit does not expose `PUflag`;
these ports are always on system base.

## Model Ports

Name        | Port   | Description
------------|--------|------------
`bus`       | Bus    | Regulated-bus voltage
`ir`        | Input  | Branch-current real component on system base
`ii`        | Input  | Branch-current imaginary component on system base
`p`         | Input  | Branch active power on system base
`q`         | Input  | Branch reactive power on system base
`freq`      | Input  | Optional absolute frequency[^frequency-measurement]
`vref`      | Input  | Voltage-control reference
`pref`      | Input  | Plant active-power reference on system base
`qref`      | Input  | Reactive-power reference on system base
`freqref`   | Input  | Absolute per-unit frequency reference
`qext`      | Output | Reactive-power command on system base
`pext`      | Output | Active-power command on system base

The bus, branch currents, and branch powers are required. Frequency and
reference inputs are optional. Link all assigned inputs. Both outputs
remain monitorable without a signal connection.

## Model Variables

### Internal Variables

#### Differential

Symbol             | Units  | Description                        | Note
-------------------|--------|------------------------------------|---------------------------------------------------------------
$V^\mathrm{meas}$  | [p.u.] | Filtered regulated voltage         | State 1 in Fig. 1; Source label: `Vmeas`
$Q^\mathrm{meas}$  | [p.u.] | Filtered reactive-power signal     | State 2 in Fig. 1; Source label: `Qmeas`; component base
$x_Q^\mathrm{PI}$  | [p.u.] | Reactive-power PI controller state | State 3 in Fig. 1; Source label: `Reactive PI`; component base
$x_Q^\mathrm{lag}$ | [p.u.] | Reactive-command lead–lag state    | State 4 in Fig. 1; Source label: `Qext`; component base
$P^\mathrm{meas}$  | [p.u.] | Filtered active-power signal       | State 5 in Fig. 1; Source label: `Pmeas`; component base
$x_P^\mathrm{PI}$  | [p.u.] | Active-power PI controller state   | State 6 in Fig. 1; Source label: `Power PI`; component base
$P^\mathrm{ref}$   | [p.u.] | Active-power command lag state     | State 7 in Fig. 1; Source label: `Pref`; component base

#### Algebraic

Symbol                    | Units  | Description                         | Note
--------------------------|--------|-------------------------------------|------
$V$                       | [p.u.] | Regulated-bus voltage magnitude     |
$V^\mathrm{ldc}$         | [p.u.] | Line-drop compensated voltage magnitude |
$V^\mathrm{droop}$       | [p.u.] | Reactive-droop-compensated voltage |
$V^\mathrm{ctrl}$        | [p.u.] | Selected voltage-measurement input  |
$s_\mathrm{frz}$         | [-]    | Smooth reactive-power PI voltage-enable gate |
$e_\mathrm{RQ}$          | [p.u.] | Selected reactive-loop error        |
$e_\mathrm{RQ}^\mathrm{db}$    | [p.u.] | Deadbanded reactive-loop error      |
$e_\mathrm{RQ}^\mathrm{lim}$   | [p.u.] | Limited reactive-loop error         |
$Q^\mathrm{PI}$          | [p.u.] | Reactive-power PI output            | Component base
$Q^\mathrm{ext}$         | [p.u.] | Reactive-power command output       | System base
$e_f$                     | [p.u.] | Frequency error after deadband      |
$e_P$                     | [p.u.] | Active-power control error          | Component base
$e_P^\mathrm{lim}$       | [p.u.] | Limited active-power control error  | Component base
$P^\mathrm{PI}$          | [p.u.] | Active-power PI output              | Component base
$P^\mathrm{ext}$         | [p.u.] | Active-power command output         | System base

### External Variables

#### Differential

None.

#### Algebraic

Symbol                          | Units  | Description                                | Note
--------------------------------|--------|--------------------------------------------|-----------------------------------------
$V_r$                           | [p.u.] | Regulated-bus voltage, real component      | Bus input
$V_i$                           | [p.u.] | Regulated-bus voltage, imaginary component | Bus input
$I_r$                           | [p.u.] | Branch-current real component              | Signal port `ir`; system base
$I_i$                           | [p.u.] | Branch-current imaginary component         | Signal port `ii`; system base
$P$                             | [p.u.] | Branch active power                        | Signal port `p`; system base
$Q$                             | [p.u.] | Branch reactive power                      | Signal port `q`; system base
$f$                             | [p.u.] | Frequency input                            | Signal port `freq`
$V^\mathrm{ref}$                | [p.u.] | Voltage-control reference                  | Optional signal port `vref`
$P_\mathrm{plant}^\mathrm{ref}$ | [p.u.] | Plant active-power reference               | Optional signal port `pref`; system base
$Q^\mathrm{ref}$                | [p.u.] | Reactive-power reference                   | Optional signal port `qref`; system base
$f^\mathrm{ref}$                | [p.u.] | Frequency reference                        | Optional signal port `freqref`

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`leadlag`](../../../../CommonMath.md#lead-lag).

The PI controllers feed back the limited outputs.[^pi-feedback] Limiting the
state as well keeps it constant at zero error.

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}^\mathrm{meas} + \dfrac{1}{T_\mathrm{fltr}} (V^\mathrm{ctrl} - V^\mathrm{meas}) \\
  0 &= -\dot{Q}^\mathrm{meas} + \dfrac{1}{T_\mathrm{fltr}} (k_\mathrm{base}Q - Q^\mathrm{meas}) \\
  0 &= -\dot{x}_Q^\mathrm{PI} + s_\mathrm{frz}\, \begin{cases}
    \dfrac{K_\mathrm{i}}{K_\mathrm{p}}\left(Q^\mathrm{PI}-\text{clamp}(x_Q^\mathrm{PI};\,Q^{\min},Q^{\max})\right) & K_\mathrm{p}>0 \\
    \text{antiwindup}(x_Q^\mathrm{PI}, K_\mathrm{i}e_\mathrm{RQ}^\mathrm{lim};\,Q^{\min},Q^{\max}) & K_\mathrm{p}=0
  \end{cases} \\
  0 &= -\dot{x}_Q^\mathrm{lag} + \dfrac{1}{T_\mathrm{fv}} (Q^\mathrm{PI} - x_Q^\mathrm{lag}) \\
  0 &= -\dot{P}^\mathrm{meas} + \dfrac{1}{T_\mathrm{p}} (k_\mathrm{base}P - P^\mathrm{meas}) \\
  0 &= -\dot{x}_P^\mathrm{PI} + \begin{cases}
    \dfrac{K_\mathrm{ig}}{K_\mathrm{pg}}\left(P^\mathrm{PI}-\text{clamp}(x_P^\mathrm{PI};\,P^{\min},P^{\max})\right) & K_\mathrm{pg}>0 \\
    \text{antiwindup}(x_P^\mathrm{PI}, K_\mathrm{ig}e_P^\mathrm{lim};\,P^{\min},P^{\max}) & K_\mathrm{pg}=0
  \end{cases} \\
  0 &= -\dot{P}^\mathrm{ref} + \dfrac{1}{T_\mathrm{lag}} (P^\mathrm{PI} - P^\mathrm{ref})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V^2 + V_r^2 + V_i^2 \\
  0 &= -(V^\mathrm{ldc})^2 + (V_r - R_c I_r^\mathrm{comp} + X_c I_i^\mathrm{comp})^2 + (V_i - R_c I_i^\mathrm{comp} - X_c I_r^\mathrm{comp})^2 \\
  0 &= -V^\mathrm{droop} + V + K_c k_\mathrm{base}Q \\
  0 &= -V^\mathrm{ctrl} + s_\mathrm{comp}V^\mathrm{ldc} + s_\mathrm{comp}^\mathrm{off}V^\mathrm{droop} \\
  0 &= -s_\mathrm{frz} + \text{above}(V;\,V^\mathrm{frz}) \\
  0 &= -e_\mathrm{RQ} + s_\mathrm{ref}(V^\mathrm{ref} - V^\mathrm{meas}) + s_\mathrm{ref}^\mathrm{off} (k_\mathrm{base}Q^\mathrm{ref} - Q^\mathrm{meas}) \\
  0 &= -e_\mathrm{RQ}^\mathrm{db} + \text{deadband2}(e_\mathrm{RQ};\,D_\mathrm{bd1},D_\mathrm{bd2}) \\
  0 &= -e_\mathrm{RQ}^\mathrm{lim} + \text{clamp}(e_\mathrm{RQ}^\mathrm{db};\,e^{\min},e^{\max}) \\
  0 &= -Q^\mathrm{PI} + \text{clamp}(K_\mathrm{p}e_\mathrm{RQ}^\mathrm{lim}+x_Q^\mathrm{PI};\,Q^{\min},Q^{\max}) \\
  0 &= -k_\mathrm{base}Q^\mathrm{ext} + \text{leadlag}(Q^\mathrm{PI},x_Q^\mathrm{lag};T_\mathrm{ft},T_\mathrm{fv}) \\
  0 &= -e_f + \text{deadband2}(f^\mathrm{ref}-f;\,D_\mathrm{bd1}^{f},D_\mathrm{bd2}^{f}) \\
  0 &= -e_P + s_\mathrm{freq}\left(k_\mathrm{base}P_\mathrm{plant}^\mathrm{ref} - P^\mathrm{meas} + \text{droop}(e_f;D_\mathrm{dn},D_\mathrm{up})\right) \\
  0 &= -e_P^\mathrm{lim} + \text{clamp}(e_P;\,e_P^{\min},e_P^{\max}) \\
  0 &= -P^\mathrm{PI} + \text{clamp}(K_\mathrm{pg}e_P^\mathrm{lim}+x_P^\mathrm{PI};\,P^{\min},P^{\max}) \\
  0 &= -k_\mathrm{base}P^\mathrm{ext} + s_\mathrm{freq}P^\mathrm{ref}
\end{aligned}
```

[Appendix A](#appendix-a-droop) defines `droop`.

### External Equations

None.

## Initialization

### Initial Values

Symbol                          | Units  | JSON      | Description                  | Default
--------------------------------|--------|-----------|------------------------------|--------
$Q^\mathrm{ext}$                | [p.u.] | `qext`    | Reactive power command       |
$P^\mathrm{ext}$                | [p.u.] | `pext`    | Active power command         |
$I_r$                           | [p.u.] | `ir`      | Real branch current          |
$I_i$                           | [p.u.] | `ii`      | Imaginary branch current     |
$P$                             | [p.u.] | `p`       | Branch active power          |
$Q$                             | [p.u.] | `q`       | Branch reactive power        |
$f$                             | [p.u.] | `freq`    | Absolute frequency           | 1.0
$V^\mathrm{ref}$                | [p.u.] | `vref`    | Voltage reference            |
$P_\mathrm{plant}^\mathrm{ref}$ | [p.u.] | `pref`    | Plant active power reference |
$Q^\mathrm{ref}$                | [p.u.] | `qref`    | Reactive power reference     |
$f^\mathrm{ref}$                | [p.u.] | `freqref` | Absolute frequency reference |

REPCA reconstructs a steady operating point. Arbitrary-state restart is unsupported.

### Input Initialization

```math
\begin{aligned}
  V_r, V_i &\leftarrow \text{regulated-bus voltage} \\
  I_r, I_i &\leftarrow \text{branch current} \\
  P, Q &\leftarrow \text{branch power} \\
  f &\leftarrow \text{frequency input} \\
  Q^\mathrm{ext} &\leftarrow \text{known reactive-power command on system base} \\
  P^\mathrm{ext} &\leftarrow \text{known active-power command on system base}, \quad s_\mathrm{freq}=1
\end{aligned}
```

### Internal Initialization

`iclamp` and `ideadband2` denote the initialization helpers `invertClamp` and
`invertDeadband`, which recover inputs for the smooth CommonMath
[clamp](../../../../CommonMath.md#clamp) and
[Type II deadband](../../../../CommonMath.md#type-ii-deadband) functions.
Within $10^{-12}$ of a clamp bound, REPCA uses that
bound moved outward by $0.1$; intervals of width at most $10^{-12}$ return
$\ell$. Deadband outputs within $10^{-12}$ of zero use the midpoint; other
values are inverted by bisection.

```math
\begin{aligned}
  V &\leftarrow \sqrt{V_r^2 + V_i^2} \\
  V^\mathrm{ldc} &\leftarrow \sqrt{(V_r-R_c I_r^\mathrm{comp}+X_c I_i^\mathrm{comp})^2 + (V_i-R_c I_i^\mathrm{comp}-X_c I_r^\mathrm{comp})^2} \\
  V^\mathrm{droop} &\leftarrow V + K_c k_\mathrm{base}Q \\
  V^\mathrm{ctrl} &\leftarrow s_\mathrm{comp}V^\mathrm{ldc} + s_\mathrm{comp}^\mathrm{off}V^\mathrm{droop} \\
  V^\mathrm{meas} &\leftarrow V^\mathrm{ctrl} \\
  Q^\mathrm{meas} &\leftarrow k_\mathrm{base}Q \\
  P^\mathrm{meas} &\leftarrow k_\mathrm{base}P \\
  s_\mathrm{frz} &\leftarrow \text{above}(V;\,V^\mathrm{frz}) \\
  e_\mathrm{RQ}^\mathrm{db} &\leftarrow \text{iclamp}(0;\,e^{\min},e^{\max}) \\
  e_\mathrm{RQ} &\leftarrow \text{ideadband2}(e_\mathrm{RQ}^\mathrm{db};\,D_\mathrm{bd1},D_\mathrm{bd2}) \\
  e_\mathrm{RQ}^\mathrm{lim} &\leftarrow 0 \\
  Q^\mathrm{PI} &\leftarrow k_\mathrm{base}Q^\mathrm{ext} \\
  x_Q^\mathrm{lag} &\leftarrow Q^\mathrm{PI} \\
  u_Q^\mathrm{PI} &\leftarrow \text{iclamp}(Q^\mathrm{PI};\,Q^{\min},Q^{\max}) \\
  x_Q^\mathrm{PI} &\leftarrow u_Q^\mathrm{PI} - K_\mathrm{p}e_\mathrm{RQ}^\mathrm{lim} \\
  e_f &\leftarrow 0 \\
  P^\mathrm{freq} &\leftarrow \text{droop}(e_f;D_\mathrm{dn},D_\mathrm{up}) \\
  e_P &\leftarrow \text{iclamp}(0;\,e_P^{\min},e_P^{\max}) \\
  e_P^\mathrm{lim} &\leftarrow 0 \\
  P^\mathrm{ref} &\leftarrow \begin{cases}
    k_\mathrm{base}P^\mathrm{ext} & s_\mathrm{freq}=1 \\
    P^\mathrm{meas} & s_\mathrm{freq}=0
  \end{cases} \\
  P^\mathrm{PI} &\leftarrow P^\mathrm{ref} \\
  u_P^\mathrm{PI} &\leftarrow \text{iclamp}(P^\mathrm{PI};\,P^{\min},P^{\max}) \\
  x_P^\mathrm{PI} &\leftarrow u_P^\mathrm{PI} - K_\mathrm{pg}e_P^\mathrm{lim} \\
  P^\mathrm{ext} &\leftarrow \dfrac{s_\mathrm{freq}}{k_\mathrm{base}}P^\mathrm{ref} \\
  \dot{V}^\mathrm{meas},\dot{Q}^\mathrm{meas}, \dot{x}_Q^\mathrm{PI},\dot{x}_Q^\mathrm{lag}, \dot{P}^\mathrm{meas},\dot{x}_P^\mathrm{PI},\dot{P}^\mathrm{ref} &\leftarrow 0
\end{aligned}
```

### Output Initialization

REPCA preserves `qext`. It preserves `pext` when $s_\mathrm{freq}=1$ and
sets it to zero otherwise. It writes the references to connected inputs and
holds the others constant.

```math
\begin{aligned}
  V^\mathrm{ref} &\leftarrow V^\mathrm{meas} + s_\mathrm{ref}e_\mathrm{RQ} \\
  Q^\mathrm{ref} &\leftarrow Q + \dfrac{s_\mathrm{ref}^\mathrm{off}e_\mathrm{RQ}}{k_\mathrm{base}} \\
  P_\mathrm{plant}^\mathrm{ref} &\leftarrow P + \dfrac{e_P-P^\mathrm{freq}}{k_\mathrm{base}} \\
  f^\mathrm{ref} &\leftarrow f + \text{ideadband2}(0;\,D_\mathrm{bd1}^{f},D_\mathrm{bd2}^{f})
\end{aligned}
```

### Initialization Validation

An initial PI output outside its configured limits is rejected. The limits are
not changed. PowerWorld's default `Modify Limits and Run` would widen them
instead.

Initialization rejects an operating point if a required input or derived value
is not finite.

REPCA validates the operating point before changing any state or signal.

## Monitors

Monitor         | Units  | Description                         | Note
----------------|--------|-------------------------------------|------
`qext`          | [p.u.] | Reactive-power command output       | $Q^\mathrm{ext}$; system base
`pext`          | [p.u.] | Active-power command output         | $P^\mathrm{ext}$; system base
`vmeas`         | [p.u.] | Filtered regulated voltage          | $V^\mathrm{meas}$
`qmeas`         | [p.u.] | Filtered reactive-power signal      | $Q^\mathrm{meas}$; component base
`pmeas`         | [p.u.] | Filtered active-power signal        | $P^\mathrm{meas}$; component base

## Appendix A: `droop`

```math
\text{droop}(e;D_\mathrm{dn},D_\mathrm{up})
=e\left[D_\mathrm{dn}+(D_\mathrm{up}-D_\mathrm{dn})\sigma(e)\right]
```

where $\sigma$ is GridKit's smooth
[`sigmoid`](../../../../CommonMath.md#logistic-function). The response preserves
$\text{droop}(0;D_\mathrm{dn},D_\mathrm{up})=0$.

[^frequency-measurement]: Background for phase-derived, filtered frequency
    measurement: [PSCAD Frequency/Phase/Magnitude Meter](https://www.pscad.com/webhelp-pscad-v5.1.0-ol/Master_Library_Models/Meters/Frequency_Phase_Magnitude_Meter.htm) and
    [Ting et al., *Evaluating Methods for Measuring Grid Frequency in Low-Inertia Power Systems*](https://research-hub.nlr.gov/en/publications/evaluating-methods-for-measuring-grid-frequency-in-low-inertia-po-3/).

[^pi-feedback]: See PowerWorld's [DER_A feedback PI, p. 3](https://www.powerworld.com/WebHelp/Content/TransientModels_PDF/Generator/Machine/Machine%20Model%20DER_A.pdf#page=3).
