# REGCC

REGCC is the WECC renewable energy generator/converter model REGC_C: a voltage
source behind an impedance with inner current control, a phase-locked loop, and
a terminal-current limit.

## Notes

- `iqcmd` is positive for reactive power into the bus.
- The current-command rate limits act through a 1 ms lag in place of the
  four-time-step lag of Fig. 1.
- The rate limit [`rrpwr`](../REGCA/README.md#appendix-a-rrpwr) is defined in
  the REGCA README.
- The sign of the initial reactive power selects the reactive-current rate
  limit. A zero initial value leaves the rate unrestricted.

## Block Diagram

![REGCC converter block diagram](../../../../../docs/Figures/PhasorDynamics/REGCC/diagram.png)

Figure 1: REGCC converter model. Figure courtesy of the
[PowerWorld REGCC model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Machine%20Model%20REGC_C.htm).

## Model Parameters

Symbol            | Units          | JSON       | Description                                      | Typical Value | Note
------------------|----------------|------------|--------------------------------------------------|---------------|-------------------------------------------------------
$S^\mathrm{base}$ | [MVA]          | `mva`      | Component power base                             | 100.0         |
$T_\mathrm{fltr}$ | [s]            | `Tfltr`    | Voltage sensor time constant                     | 0.02          |
$T_\mathrm{e}$    | [s]            | `Te`       | Generator network impedance time constant        | 0.01          |
$R_p$             | [p.u./s]       | `rrpwr`    | Active-current or power magnitude rate limit     | 10.0          |
$R_e$             | [p.u.]         | `Re`       | Generator effective resistance                   | 0.0           |
$X_e$             | [p.u.]         | `Xe`       | Generator effective reactance                    | 0.15          |
$R_q^{\max}$      | [p.u./s]       | `Iqrmax`   | Reactive-current recovery positive rate limit    | 20.0          | Disabled when $R_q^{\max}\le 0$
$R_q^{\min}$      | [p.u./s]       | `Iqrmin`   | Reactive-current recovery negative rate limit    | -20.0         | Disabled when $R_q^{\min}\ge 0$
$s_R$             | [boolean]      | `Rateflag` | Rate-limit flag                                  | `false`       | 0 limits the active current; 1 limits the active power
$I^{\max}$        | [p.u.]         | `Imax`     | Maximum converter current                        | 1.3           |
$s_\mathrm{DQ}$   | [boolean]      | `DQFlag`   | Current priority flag                            | `false`       | 0 reactive-current priority; 1 active-current priority
$K_\mathrm{ip}$   | [p.u.]         | `Kip`      | Inner current-control proportional gain          | 1.0           |
$K_\mathrm{ii}$   | [p.u./s]       | `Kii`      | Inner current-control integral gain              | 40.0          |
$K_\mathrm{ppll}$ | [rad/s/p.u.]   | `Kppll`    | PLL proportional gain                            | 20.0          |
$K_\mathrm{ipll}$ | [rad/s/p.u./s] | `Kipll`    | PLL integral gain                                | 700.0         |
$\omega^{\max}$   | [rad/s]        | `wmax`     | PLL upper limit                                  | 12.0          |
$\omega^{\min}$   | [rad/s]        | `wmin`     | PLL lower limit                                  | -12.0         |
$V_\mathrm{dip}$  | [p.u.]         | `Vdip`     | Voltage below which the PLL integrator is frozen | 0.5           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{fltr}, T_\mathrm{e}\} \\
  S^\mathrm{base} &> 0 \\
  R_e, K_\mathrm{ip}, K_\mathrm{ii}, K_\mathrm{ppll}, K_\mathrm{ipll} &\ge 0 \\
  s_R, s_\mathrm{DQ} &\in \{0, 1\} \\
  X_e &> 0 \\
  R_p &> 0 \\
  I^{\max} &> 0 \\
  \omega^{\min} &< 0 < \omega^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  G &= \dfrac{R_e}{R_e^2 + X_e^2} \\
  B &= -\dfrac{X_e}{R_e^2 + X_e^2} \\
  V_M^{\min} &= 0.01
\end{aligned}
```

## Model Ports

Name      | Port   | Init  | Description
----------|--------|-------|--------------------------------------
`bus`     | Bus    | Known | Terminal bus voltage
`ipcmd`   | Input  | Known | Active-current command
`iqcmd`   | Input  | Known | Reactive-current command
`ir`      | Output | Known | Terminal current, real component
`ii`      | Output | Known | Terminal current, imaginary component
`pbranch` | Output | Known | Active power into the bus
`qbranch` | Output | Known | Reactive power into the bus

## Model Variables

### Internal Variables

#### Differential

Symbol             | Units   | Description                                  | Note
-------------------|---------|----------------------------------------------|-----------------------------------------------------
$x_Q$              | [p.u.]  | Reactive-current control integrator          | State 1 in Fig. 1; component base
$x_P$              | [p.u.]  | Active-current control integrator            | State 2 in Fig. 1; component base
$V_M$              | [p.u.]  | Filtered terminal voltage                    | State 3 in Fig. 1
$E_q$              | [p.u.]  | Source voltage, quadrature component         | State 4 in Fig. 1; PLL frame
$E_d$              | [p.u.]  | Source voltage, direct component             | State 5 in Fig. 1; PLL frame
$I_q^\mathrm{ref}$ | [p.u.]  | Rate-limited reactive-current command        | State 6 in Fig. 1; component base
$I_p^\mathrm{ref}$ | [p.u.]  | Rate-limited active-current or power command | State 7 in Fig. 1; component base
$x_\mathrm{PLL}$   | [rad/s] | PLL integrator                               | State 8 in Fig. 1
$\delta$           | [rad]   | PLL angle                                    | State 9 in Fig. 1; relative to the synchronous frame

#### Algebraic

Symbol          | Units  | Description                                      | Note
----------------|--------|--------------------------------------------------|-----------------------------------------
$I_{td}$        | [p.u.] | Unlimited terminal current, direct component     | Component base; terminal-voltage frame
$I_{tq}$        | [p.u.] | Unlimited terminal current, quadrature component | Component base; terminal-voltage frame
$I_r$           | [p.u.] | Terminal current, real component                 | System base; published through `ir`
$I_i$           | [p.u.] | Terminal current, imaginary component            | System base; published through `ii`
$P^\mathrm{br}$ | [p.u.] | Active power into the bus                        | System base; published through `pbranch`
$Q^\mathrm{br}$ | [p.u.] | Reactive power into the bus                      | System base; published through `qbranch`

### External Variables

#### Differential

None.

#### Algebraic

Symbol             | Units  | Description                           | Note
-------------------|--------|---------------------------------------|---------------------------------
$V_r$              | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$              | [p.u.] | Terminal voltage, imaginary component | Bus input
$I_p^\mathrm{cmd}$ | [p.u.] | Active-current command                | Signal port `ipcmd`; system base
$I_q^\mathrm{cmd}$ | [p.u.] | Reactive-current command              | Signal port `iqcmd`; system base

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum), [`ramp`](../../../../CommonMath.md#ramp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_d &= V_r\cos\delta + V_i\sin\delta \\
  V_q &= V_i\cos\delta - V_r\sin\delta \\
  k_R &= 1 + s_R\left[\text{max}(V_M, V_M^{\min}) - 1\right] \\
  e_P &= \dfrac{I_p^\mathrm{ref}}{k_R} - k_\mathrm{base}(I_r\cos\delta + I_i\sin\delta) \\
  e_Q &= I_q^\mathrm{ref} - k_\mathrm{base}(I_r\sin\delta - I_i\cos\delta) \\
  I_P &= \text{clamp}(K_\mathrm{ip} e_P + x_P;\, -I^{\max}, I^{\max}) \\
  I_Q &= \text{clamp}(K_\mathrm{ip} e_Q + x_Q;\, -I^{\max}, I^{\max}) \\
  f_q &= \dfrac{1}{\epsilon_T}(k_\mathrm{base} I_q^\mathrm{cmd} - I_q^\mathrm{ref}) \\
  f_p &= \dfrac{1}{\epsilon_T}(k_R k_\mathrm{base} I_p^\mathrm{cmd} - I_p^\mathrm{ref}) \\
  \Delta E_r &= E_d\cos\delta - E_q\sin\delta - V_r \\
  \Delta E_i &= E_d\sin\delta + E_q\cos\delta - V_i \\
  I_r^\mathrm{u} &= G\,\Delta E_r - B\,\Delta E_i \\
  I_i^\mathrm{u} &= B\,\Delta E_r + G\,\Delta E_i \\
  I_{td}^\mathrm{c} &= \text{clamp}(I_{td};\, -I^{\max}, I^{\max}) \\
  I_{tq}^\mathrm{c} &= \text{clamp}(I_{tq};\, -I^{\max}, I^{\max}) \\
  I_d^{\max} &= s_\mathrm{DQ} I^{\max} + (1 - s_\mathrm{DQ})\sqrt{\text{ramp}\left((I^{\max})^2 - (I_{tq}^\mathrm{c})^2\right)} \\
  I_q^{\max} &= (1 - s_\mathrm{DQ}) I^{\max} + s_\mathrm{DQ}\sqrt{\text{ramp}\left((I^{\max})^2 - (I_{td}^\mathrm{c})^2\right)} \\
  I_d &= \text{clamp}(I_{td};\, -I_d^{\max}, I_d^{\max}) \\
  I_q &= \text{clamp}(I_{tq};\, -I_q^{\max}, I_q^{\max})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_Q + \text{antiwindup}(x_Q, K_\mathrm{ii} e_Q;\, -I^{\max}, I^{\max}) \\
  0 &= -\dot{x}_P + \text{antiwindup}(x_P, K_\mathrm{ii} e_P;\, -I^{\max}, I^{\max}) \\
  0 &= -\dot{V}_M + \dfrac{1}{T_\mathrm{fltr}}(E_C - V_M) \\
  0 &= -\dot{E}_q + \dfrac{1}{T_\mathrm{e}}(V_q - R_e I_Q + X_e I_P - E_q) \\
  0 &= -\dot{E}_d + \dfrac{1}{T_\mathrm{e}}(V_d + R_e I_P + X_e I_Q - E_d) \\
  0 &= -\dot{I}_q^\mathrm{ref} + f_q + s_q^{\max}\left[\text{min}(f_q, R_q^{\max}) - f_q\right] + s_q^{\min}\left[\text{max}(f_q, R_q^{\min}) - f_q\right] \\
  0 &= -\dot{I}_p^\mathrm{ref} + \text{rrpwr}(I_p^\mathrm{ref}, f_p;\, R_p) \\
  0 &= -\dot{x}_\mathrm{PLL} + \text{above}(V_M;\, V_\mathrm{dip})\,\text{antiwindup}(x_\mathrm{PLL}, K_\mathrm{ipll} V_q;\, \omega^{\min}, \omega^{\max}) \\
  0 &= -\dot{\delta} + \text{clamp}(K_\mathrm{ppll} V_q + x_\mathrm{PLL};\, \omega^{\min}, \omega^{\max})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -I_{td} + \dfrac{1}{E_C}(V_r I_r^\mathrm{u} + V_i I_i^\mathrm{u}) \\
  0 &= -I_{tq} + \dfrac{1}{E_C}(V_r I_i^\mathrm{u} - V_i I_r^\mathrm{u}) \\
  0 &= -k_\mathrm{base} I_r + \dfrac{1}{E_C}(V_r I_d - V_i I_q) \\
  0 &= -k_\mathrm{base} I_i + \dfrac{1}{E_C}(V_i I_d + V_r I_q) \\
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

### Initial Values

Symbol             | Units  | JSON         | Description                                                    | Default
-------------------|--------|--------------|----------------------------------------------------------------|--------
$I_r$              | [p.u.] | `ir`         | Initial real terminal current into the bus on system base      |
$I_i$              | [p.u.] | `ii`         | Initial imaginary terminal current into the bus on system base |
                   | -      | `in_service` | Initial service status                                         | `true`
$P^\mathrm{br}$    | [p.u.] | `pbranch`    | Active power into the bus                                      |
$Q^\mathrm{br}$    | [p.u.] | `qbranch`    | Reactive power into the bus                                    |
$I_p^\mathrm{cmd}$ | [p.u.] | `ipcmd`      | Active-current command                                         | 0.0
$I_q^\mathrm{cmd}$ | [p.u.] | `iqcmd`      | Reactive-current command                                       | 0.0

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
  s_q^{\max} &\leftarrow \begin{cases} 1 & Q^\mathrm{br} > 0 \land R_q^{\max} > 0 \\ 0 & \text{otherwise} \end{cases} \\
  s_q^{\min} &\leftarrow \begin{cases} 1 & Q^\mathrm{br} < 0 \land R_q^{\min} < 0 \\ 0 & \text{otherwise} \end{cases} \\
  \delta &\leftarrow \text{atan2}(V_i, V_r) \\
  I_d &\leftarrow \dfrac{k_\mathrm{base} P^\mathrm{br}}{E_C} \\
  I_{td} &\leftarrow I_d \\
  I_q &\leftarrow -\dfrac{k_\mathrm{base} Q^\mathrm{br}}{E_C} \\
  I_{tq} &\leftarrow I_q \\
  k_R &\leftarrow 1 + s_R\left[\text{max}(V_M, V_M^{\min}) - 1\right] \\
  I_p^\mathrm{ref} &\leftarrow k_R I_d \\
  e_P &\leftarrow \dfrac{I_p^\mathrm{ref}}{k_R} - k_\mathrm{base}(I_r\cos\delta + I_i\sin\delta) \\
  x_P &\leftarrow I_{td} \\
  I_P &\leftarrow \text{clamp}(K_\mathrm{ip} e_P + x_P;\, -I^{\max}, I^{\max}) \\
  I_q^\mathrm{ref} &\leftarrow -I_q \\
  e_Q &\leftarrow I_q^\mathrm{ref} - k_\mathrm{base}(I_r\sin\delta - I_i\cos\delta) \\
  x_Q &\leftarrow -I_{tq} \\
  I_Q &\leftarrow \text{clamp}(K_\mathrm{ip} e_Q + x_Q;\, -I^{\max}, I^{\max}) \\
  V_d &\leftarrow V_r\cos\delta + V_i\sin\delta \\
  E_d &\leftarrow V_d + R_e I_P + X_e I_Q \\
  V_q &\leftarrow V_i\cos\delta - V_r\sin\delta \\
  E_q &\leftarrow V_q - R_e I_Q + X_e I_P \\
  x_\mathrm{PLL} &\leftarrow 0
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|------------------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | $P^\mathrm{br}$ (system base)
`q`     | [p.u.] | Reactive power into the bus           | $Q^\mathrm{br}$ (system base)
`delta` | [rad]  | PLL angle                             | $\delta$
