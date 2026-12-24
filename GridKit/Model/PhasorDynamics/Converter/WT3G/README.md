# WT3G

WT3G is the generator and converter model of a doubly fed (type 3) wind
turbine: a current source behind a reactance, with low-voltage power logic and
high-voltage reactive-current logic.

## Notes

- `eqcmd` above the terminal voltage gives reactive power into the bus.
- The extra reactive current of the high-voltage logic has no upper bound, as
  drawn. The network must be able to respond to it.
- The rate limit [`rrpwr`](../REGCA/README.md#appendix-a-rrpwr) is defined in
  the REGCA README.
- The active-current state follows the moving LVPL limit through a 1 ms lag.
- `Iolim` and `Khv` are not used by PowerWorld and are not parameters here.

## Block Diagram

![WT3G converter block diagram](../../../../../docs/Figures/PhasorDynamics/WT3G/diagram.png)

Figure 1: WT3G converter model. Figure courtesy of the
[PowerWorld WT3G model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Machine%20Model%20WT3G.htm).

## Model Parameters

Symbol             | Units     | JSON     | Description                                              | Typical Value | Note
-------------------|-----------|----------|----------------------------------------------------------|---------------|----------------
$S^\mathrm{base}$  | [MVA]     | `mva`    | Component power base                                     | 100.0         |
$X''$              | [p.u.]    | `Lpp`    | Generator effective reactance                            | 0.8           |
$s_\mathrm{LVPL}$  | [boolean] | `LVPLSW` | LVPL switch                                              | `true`        |
$R_p$              | [p.u./s]  | `rrpwr`  | Active-current magnitude rate limit                      | 10.0          |
$V_\mathrm{brk}$   | [p.u.]    | `brkpt`  | LVPL characteristic breakpoint voltage                   | 0.9           |
$V_\mathrm{zero}$  | [p.u.]    | `zerox`  | LVPL characteristic zero-crossing voltage                | 0.5           |
$I_\mathrm{LVPL1}$ | [p.u.]    | `LVPL1`  | LVPL current at the breakpoint                           | 1.22          | 0 disables LVPL
$V^\mathrm{lim}$   | [p.u.]    | `VLim`   | Voltage limit of the high-voltage reactive-current logic | 1.2           |
$V_{A1}$           | [p.u.]    | `LVPnt1` | Full-current voltage of the low-voltage current logic    | 0.8           |
$V_{A0}$           | [p.u.]    | `LVPnt0` | Zero-current voltage of the low-voltage current logic    | 0.4           |
$T_d$              | [s]       | `Td`     | Command time constant                                    | 0.02          |
$T_\mathrm{LVPL}$  | [s]       | `T_LVPL` | Voltage sensor time constant                             | 0.02          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_d, T_\mathrm{LVPL}\} \\
  S^\mathrm{base} &> 0 \\
  V_\mathrm{zero}, I_\mathrm{LVPL1}, V_{A0} &\ge 0 \\
  s_\mathrm{LVPL} &\in \{0, 1\} \\
  X'' &> 0 \\
  R_p &> 0 \\
  V_\mathrm{zero} &< V_\mathrm{brk} \\
  V_{A0} < V_{A1} &< V^\mathrm{lim}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  K_L &= 100 \\
  s_L &= \begin{cases} s_\mathrm{LVPL} & I_\mathrm{LVPL1} > 0 \\
  0 & I_\mathrm{LVPL1} = 0 \end{cases}
\end{aligned}
```

## Model Ports

Name      | Port   | Init  | Description
----------|--------|-------|--------------------------------------
`bus`     | Bus    | Known | Terminal bus voltage
`eqcmd`   | Input  | Known | Internal voltage command
`ipcmd`   | Input  | Known | Active-current command
`ir`      | Output | Known | Terminal current, real component
`ii`      | Output | Known | Terminal current, imaginary component
`pbranch` | Output | Known | Active power into the bus
`qbranch` | Output | Known | Reactive power into the bus

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description               | Note
-------|--------|---------------------------|----------------------------------
$E_q$  | [p.u.] | Internal voltage          | State 1 in Fig. 1
$I_p$  | [p.u.] | Active-current state      | State 2 in Fig. 1; component base
$V_M$  | [p.u.] | Filtered terminal voltage | State 3 in Fig. 1

#### Algebraic

Symbol               | Units  | Description                                         | Note
---------------------|--------|-----------------------------------------------------|-----------------------------------------
$I_q^\mathrm{extra}$ | [p.u.] | Reactive current absorbed by the high-voltage logic | Component base
$I_r$                | [p.u.] | Terminal current, real component                    | System base; published through `ir`
$I_i$                | [p.u.] | Terminal current, imaginary component               | System base; published through `ii`
$P^\mathrm{br}$      | [p.u.] | Active power into the bus                           | System base; published through `pbranch`
$Q^\mathrm{br}$      | [p.u.] | Reactive power into the bus                         | System base; published through `qbranch`

### External Variables

#### Differential

None.

#### Algebraic

Symbol             | Units  | Description                           | Note
-------------------|--------|---------------------------------------|---------------------------------
$V_r$              | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$              | [p.u.] | Terminal voltage, imaginary component | Bus input
$E_q^\mathrm{cmd}$ | [p.u.] | Internal voltage command              | Signal port `eqcmd`
$I_p^\mathrm{cmd}$ | [p.u.] | Active-current command                | Signal port `ipcmd`; system base

## Model Equations

Functions: [`linseg`](../../../../CommonMath.md#linear-segment), [`min`](../../../../CommonMath.md#minimum), [`ramp`](../../../../CommonMath.md#ramp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  I_L &= \text{linseg}(V_M;\, V_\mathrm{zero}, V_\mathrm{brk}, I_\mathrm{LVPL1}) + K_L\,\text{ramp}(V_M - V_\mathrm{brk}) \\
  f_p &= \text{rrpwr}\left(I_p, \dfrac{1}{T_d}(k_\mathrm{base} I_p^\mathrm{cmd} - I_p);\, R_p\right) \\
  I_p^\mathrm{net} &= I_p\,\text{linseg}(E_C;\, V_{A0}, V_{A1}, 1) \\
  I_q^\mathrm{net} &= \dfrac{1}{X''}(E_q - E_C) - I_q^\mathrm{extra}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{E}_q + \dfrac{1}{T_d}(E_q^\mathrm{cmd} - E_q) \\
  0 &= -\dot{I}_p + f_p + s_L\left[\text{min}\left(f_p, \dfrac{1}{\epsilon_T}(I_L - I_p)\right) - f_p\right] \\
  0 &= -\dot{V}_M + \dfrac{1}{T_\mathrm{LVPL}}(E_C - V_M)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -\text{min}(I_q^\mathrm{extra}, V^\mathrm{lim} - E_C) \\
  0 &= -k_\mathrm{base} E_C I_r + V_r I_p^\mathrm{net} + V_i I_q^\mathrm{net} \\
  0 &= -k_\mathrm{base} E_C I_i + V_i I_p^\mathrm{net} - V_r I_q^\mathrm{net} \\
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
$E_q^\mathrm{cmd}$ | [p.u.] | `eqcmd`      | Internal voltage command                                       | 0.0
$I_p^\mathrm{cmd}$ | [p.u.] | `ipcmd`      | Active-current command                                         | 0.0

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
  E_q &\leftarrow E_q^\mathrm{cmd} \\
  I_p &\leftarrow \dfrac{k_\mathrm{base} P^\mathrm{br}}{E_C\,\text{linseg}(E_C;\, V_{A0}, V_{A1}, 1)} \\
  I_q^\mathrm{extra} &\leftarrow V^\mathrm{lim} - E_C - \left(V^\mathrm{lim} - E_C\right)
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|------------------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | $P^\mathrm{br}$ (system base)
`q`     | [p.u.] | Reactive power into the bus           | $Q^\mathrm{br}$ (system base)
