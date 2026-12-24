# WT4G1

WT4G1 is the generator and converter model of a full-converter (type 4) wind
turbine, with low-voltage power logic and high-voltage reactive-current logic.

## Notes

- `iqcmd` is positive for reactive power into the bus.
- The rate limit [`rrpwr`](../REGCA/README.md#appendix-a-rrpwr) is defined in
  the REGCA README.
- The active-current state follows the moving LVPL limit through a 1 ms lag.

## Block Diagram

![WT4G1 converter block diagram](../../../../../docs/Figures/PhasorDynamics/WT4G1/diagram.png)

Figure 1: WT4G1 converter model. Figure courtesy of the
[PowerWorld WT4G1 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Machine%20Model%20WT4G1.htm).

## Model Parameters

Symbol             | Units    | JSON       | Description                                   | Typical Value | Note
-------------------|----------|------------|-----------------------------------------------|---------------|---------------------------------------------
$S^\mathrm{base}$  | [MVA]    | `mva`      | Component power base                          | 100.0         |
$T_\mathrm{iqcmd}$ | [s]      | `Tiqcmd`   | Reactive-current command time constant        | 0.02          |
$T_\mathrm{ipcmd}$ | [s]      | `Tipcmd`   | Active-current command time constant          | 0.02          |
$V_\mathrm{LVPL1}$ | [p.u.]   | `VLVPL1`   | LVPL zero-crossing voltage                    | 0.4           |
$V_\mathrm{LVPL2}$ | [p.u.]   | `VLVPL2`   | LVPL upper breakpoint voltage                 | 0.9           |
$G_\mathrm{LVPL}$  | [p.u.]   | `GLVPL`    | LVPL current at the upper breakpoint          | 1.11          | LVPL is disabled when $G_\mathrm{LVPL}\le 0$
$V_\mathrm{HVRCR}$ | [p.u.]   | `VHVRCR`   | High-voltage reactive-current logic threshold | 1.2           |
$I_\mathrm{HVRCR}$ | [p.u.]   | `CurHVRCR` | Maximum high-voltage reactive current         | 2.0           |
$R_{I_p}$          | [p.u./s] | `RIP_LVPL` | Active-current magnitude rate limit           | 2.0           |
$T_\mathrm{LVPL}$  | [s]      | `T_LVPL`   | Voltage sensor time constant                  | 0.02          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{iqcmd}, T_\mathrm{ipcmd}, T_\mathrm{LVPL}\} \\
  S^\mathrm{base} &> 0 \\
  V_\mathrm{LVPL1}, I_\mathrm{HVRCR} &\ge 0 \\
  V_\mathrm{LVPL1} &< V_\mathrm{LVPL2} \\
  V_\mathrm{HVRCR} &> V_{A1} \\
  R_{I_p} &> 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  s_\mathrm{LVPL} &= \begin{cases} 1 & G_\mathrm{LVPL} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  K_L &= 100 \\
  V_{A0} &= 0.4 \\
  V_{A1} &= 0.8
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

Symbol | Units  | Description               | Note
-------|--------|---------------------------|---------------------------------------------------------
$I_q$  | [p.u.] | Reactive-current state    | State 1 in Fig. 1 before the sign change; component base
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
$I_p^\mathrm{cmd}$ | [p.u.] | Active-current command                | Signal port `ipcmd`; system base
$I_q^\mathrm{cmd}$ | [p.u.] | Reactive-current command              | Signal port `iqcmd`; system base

## Model Equations

Functions: [`clamp`](../../../../CommonMath.md#clamp), [`linseg`](../../../../CommonMath.md#linear-segment), [`min`](../../../../CommonMath.md#minimum), [`ramp`](../../../../CommonMath.md#ramp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  I_L &= \text{linseg}(V_M;\, V_\mathrm{LVPL1}, V_\mathrm{LVPL2}, G_\mathrm{LVPL}) + K_L\,\text{ramp}(V_M - V_\mathrm{LVPL2}) \\
  f_p &= \text{rrpwr}\left(I_p, \dfrac{1}{T_\mathrm{ipcmd}}(k_\mathrm{base} I_p^\mathrm{cmd} - I_p);\, R_{I_p}\right) \\
  I_p^\mathrm{net} &= I_p\,\text{linseg}(E_C;\, V_{A0}, V_{A1}, 1) \\
  I_q^\mathrm{net} &= I_q - I_q^\mathrm{extra}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{I}_q + \dfrac{1}{T_\mathrm{iqcmd}}(k_\mathrm{base} I_q^\mathrm{cmd} - I_q) \\
  0 &= -\dot{I}_p + f_p + s_\mathrm{LVPL}\left[\text{min}\left(f_p, \dfrac{1}{\epsilon_T}(I_L - I_p)\right) - f_p\right] \\
  0 &= -\dot{V}_M + \dfrac{1}{T_\mathrm{LVPL}}(E_C - V_M)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -I_q^\mathrm{extra} + \text{clamp}(I_q^\mathrm{extra} + E_C - V_\mathrm{HVRCR};\, 0, I_\mathrm{HVRCR}) \\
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
  I_q^\mathrm{extra} &\leftarrow \begin{cases} I_\mathrm{HVRCR} & E_C > V_\mathrm{HVRCR} \\ 0 & \text{otherwise} \end{cases} \\
  I_q &\leftarrow k_\mathrm{base} I_q^\mathrm{cmd} \\
  I_p &\leftarrow \dfrac{k_\mathrm{base} P^\mathrm{br}}{E_C\,\text{linseg}(E_C;\, V_{A0}, V_{A1}, 1)}
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|------------------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | $P^\mathrm{br}$ (system base)
`q`     | [p.u.] | Reactive power into the bus           | $Q^\mathrm{br}$ (system base)
