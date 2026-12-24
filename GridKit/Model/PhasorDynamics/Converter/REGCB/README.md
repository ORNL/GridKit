# REGCB

REGCB is the WECC renewable energy generator/converter model REGC_B for
inverter-coupled resources: a voltage source behind an impedance, in the frame
of the terminal voltage, with rate-limited current commands and a
terminal-current limit.

## Notes

- `iqcmd` is positive for reactive power into the bus.
- The rate limit [`rrpwr`](../REGCA/README.md#appendix-a-rrpwr) is defined in
  the REGCA README.
- The sign of the initial reactive power selects the reactive-current rate
  limit. A zero initial value leaves the rate unrestricted.
- Set `Imax` and `DQFlag` to the current limit and priority of the electrical
  control.
- The rule $\text{sqrtramp}$ is defined in [Appendix A](#appendix-a-sqrtramp).

## Block Diagram

![REGCB converter block diagram](../../../../../docs/Figures/PhasorDynamics/REGCB/diagram.png)

Figure 1: REGCB converter model. Figure courtesy of the
[PowerWorld REGCB model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Machine%20Model%20REGC_B.htm).

## Model Parameters

Symbol            | Units     | JSON       | Description                                   | Typical Value | Note
------------------|-----------|------------|-----------------------------------------------|---------------|-------------------------------------------------------
$S^\mathrm{base}$ | [MVA]     | `mva`      | Component power base                          | 100.0         |
$T_\mathrm{fltr}$ | [s]       | `Tfltr`    | Voltage sensor time constant                  | 0.02          |
$T_\mathrm{g}$    | [s]       | `Tg`       | Current-command lag time constant             | 0.02          |
$T_\mathrm{e}$    | [s]       | `Te`       | Generator network impedance time constant     | 0.01          |
$R_p$             | [p.u./s]  | `rrpwr`    | Active-current or power magnitude rate limit  | 10.0          |
$R_e$             | [p.u.]    | `Re`       | Generator effective resistance                | 0.0           |
$X_e$             | [p.u.]    | `Xe`       | Generator effective reactance                 | 0.15          |
$R_q^{\max}$      | [p.u./s]  | `Iqrmax`   | Reactive-current recovery positive rate limit | 20.0          | Disabled when $R_q^{\max}\le 0$
$R_q^{\min}$      | [p.u./s]  | `Iqrmin`   | Reactive-current recovery negative rate limit | -20.0         | Disabled when $R_q^{\min}\ge 0$
$s_R$             | [boolean] | `Rateflag` | Rate-limit flag                               | `false`       | 0 limits the active current; 1 limits the active power
$I^{\max}$        | [p.u.]    | `Imax`     | Maximum converter current                     | 1.3           |
$s_\mathrm{DQ}$   | [boolean] | `DQFlag`   | Current priority flag                         | `false`       | 0 reactive-current priority; 1 active-current priority

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{fltr}, T_\mathrm{g}, T_\mathrm{e}\} \\
  S^\mathrm{base} &> 0 \\
  R_e &\ge 0 \\
  s_R, s_\mathrm{DQ} &\in \{0, 1\} \\
  X_e &> 0 \\
  R_p &> 0 \\
  I^{\max} &> 0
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

Symbol | Units  | Description                          | Note
-------|--------|--------------------------------------|---------------------------------------------------------
$I_Q$  | [p.u.] | Reactive current                     | State 1 in Fig. 1; component base; positive into the bus
$x_P$  | [p.u.] | Rate-limited active current or power | State 2 in Fig. 1; component base
$V_M$  | [p.u.] | Filtered terminal voltage            | State 3 in Fig. 1
$E_q$  | [p.u.] | Source voltage, quadrature component | State 4 in Fig. 1; terminal-voltage frame
$E_d$  | [p.u.] | Source voltage, direct component     | State 5 in Fig. 1; terminal-voltage frame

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

Functions: [`clamp`](../../../../CommonMath.md#clamp), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  k_R &= 1 + s_R\left[\text{max}(V_M, V_M^{\min}) - 1\right] \\
  I_P &= \dfrac{x_P}{k_R} \\
  f_q &= \dfrac{1}{T_\mathrm{g}}(k_\mathrm{base} I_q^\mathrm{cmd} - I_Q) \\
  f_p &= \dfrac{1}{T_\mathrm{g}}(k_R k_\mathrm{base} I_p^\mathrm{cmd} - x_P) \\
  I_{td}^\mathrm{c} &= \text{clamp}(I_{td};\, -I^{\max}, I^{\max}) \\
  I_{tq}^\mathrm{c} &= \text{clamp}(I_{tq};\, -I^{\max}, I^{\max}) \\
  I_d^{\max} &= s_\mathrm{DQ} I^{\max} + (1 - s_\mathrm{DQ})\text{sqrtramp}\left((I^{\max} - I_{tq}^\mathrm{c})(I^{\max} + I_{tq}^\mathrm{c})\right) \\
  I_q^{\max} &= (1 - s_\mathrm{DQ}) I^{\max} + s_\mathrm{DQ}\text{sqrtramp}\left((I^{\max} - I_{td}^\mathrm{c})(I^{\max} + I_{td}^\mathrm{c})\right) \\
  I_d &= \text{clamp}(I_{td};\, -I_d^{\max}, I_d^{\max}) \\
  I_q &= \text{clamp}(I_{tq};\, -I_q^{\max}, I_q^{\max})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{I}_Q + f_q + s_q^{\max}\left[\text{min}(f_q, R_q^{\max}) - f_q\right] + s_q^{\min}\left[\text{max}(f_q, R_q^{\min}) - f_q\right] \\
  0 &= -\dot{x}_P + \text{rrpwr}(x_P, f_p;\, R_p) \\
  0 &= -\dot{V}_M + \dfrac{1}{T_\mathrm{fltr}}(E_C - V_M) \\
  0 &= -\dot{E}_q + \dfrac{1}{T_\mathrm{e}}(X_e I_P - R_e I_Q - E_q) \\
  0 &= -\dot{E}_d + \dfrac{1}{T_\mathrm{e}}(E_C + R_e I_P + X_e I_Q - E_d)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -I_{td} + G(E_d - E_C) - B E_q \\
  0 &= -I_{tq} + B(E_d - E_C) + G E_q \\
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
  I_d &\leftarrow \dfrac{k_\mathrm{base} P^\mathrm{br}}{E_C} \\
  I_{td} &\leftarrow I_d \\
  I_q &\leftarrow -\dfrac{k_\mathrm{base} Q^\mathrm{br}}{E_C} \\
  I_{tq} &\leftarrow I_q \\
  k_R &\leftarrow 1 + s_R\left[\text{max}(V_M, V_M^{\min}) - 1\right] \\
  x_P &\leftarrow k_R I_{td} \\
  I_P &\leftarrow \dfrac{x_P}{k_R} \\
  I_Q &\leftarrow -I_{tq} \\
  E_d &\leftarrow E_C + R_e I_P + X_e I_Q \\
  E_q &\leftarrow X_e I_P - R_e I_Q
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|------------------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | $P^\mathrm{br}$ (system base)
`q`     | [p.u.] | Reactive power into the bus           | $Q^\mathrm{br}$ (system base)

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
