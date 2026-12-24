# WT3G2

WT3G2 is the generator and converter model of a doubly fed (type 3) wind
turbine: a current source behind a reactance, oriented by a phase-locked loop,
with low-voltage power logic and high-voltage reactive-current logic.

## Notes

- `eqcmd` above the terminal voltage gives reactive power into the bus.
- The effective reactance `Xeq` is drawn in Fig. 1 but missing in the
  PowerWorld list; PSS/E takes it from the generator record.
- `Kpll` = 0 and `Kipll` = 0 orient the current by the terminal voltage angle.
- `Number` and `Prated` are not parameters here because `mva` is the rating of
  all turbines together. Set `Prated` in WT3E1.
- PowerWorld lists no breakpoints of the low-voltage current logic; 0.4 and 0.8
  p.u. are those of GEWTG.
- The rate limit [`rrpwr`](../REGCA/README.md#appendix-a-rrpwr) is defined in
  the REGCA README.
- The active-current state follows the moving LVPL limit through a 1 ms lag.

## Block Diagram

![WT3G2 converter block diagram](../../../../../docs/Figures/PhasorDynamics/WT3G2/diagram.png)

Figure 1: WT3G2 converter model. Figure courtesy of the
[PowerWorld WT3G2 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Machine%20Model%20WT3G2.htm).

## Model Parameters

Symbol                 | Units        | JSON       | Description                                   | Typical Value | Note
-----------------------|--------------|------------|-----------------------------------------------|---------------|---------------------------------------------
$S^\mathrm{base}$      | [MVA]        | `mva`      | Component power base                          | 100.0         |
$T_\mathrm{iqcmd}$     | [s]          | `Tiqcmd`   | Reactive command time constant                | 0.02          |
$T_\mathrm{ipcmd}$     | [s]          | `Tipcmd`   | Active command time constant                  | 0.02          |
$K_\mathrm{pll}$       | [rad/s/p.u.] | `Kpll`     | PLL first gain                                | 30.0          |
$K_\mathrm{ipll}$      | [1/s]        | `Kipll`    | PLL integrator gain                           | 0.0           | Acts on the output of the first gain
$P_\mathrm{ll}^{\max}$ | [p.u.]       | `Pllmax`   | PLL frequency deviation limit                 | 0.1           |
$V_\mathrm{LVPL1}$     | [p.u.]       | `VLVPL1`   | LVPL zero-crossing voltage                    | 0.5           |
$V_\mathrm{LVPL2}$     | [p.u.]       | `VLVPL2`   | LVPL upper breakpoint voltage                 | 0.9           |
$G_\mathrm{LVPL}$      | [p.u.]       | `GLVPL`    | LVPL current at the upper breakpoint          | 1.11          | LVPL is disabled when $G_\mathrm{LVPL}\le 0$
$V_\mathrm{HVRCR}$     | [p.u.]       | `VHVRCR`   | High-voltage reactive-current logic threshold | 1.2           |
$I_\mathrm{HVRCR}$     | [p.u.]       | `CurHVRCR` | Maximum high-voltage reactive current         | 2.0           |
$R_{I_p}$              | [p.u./s]     | `RIP_LVPL` | Active-current magnitude rate limit           | 5.0           |
$T_\mathrm{LVPL}$      | [s]          | `T_LVPL`   | Voltage sensor time constant                  | 0.02          |
$X_\mathrm{eq}$        | [p.u.]       | `Xeq`      | Generator effective reactance                 | 0.8           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{iqcmd}, T_\mathrm{ipcmd}, T_\mathrm{LVPL}\} \\
  S^\mathrm{base} &> 0 \\
  K_\mathrm{pll}, K_\mathrm{ipll}, V_\mathrm{LVPL1}, I_\mathrm{HVRCR} &\ge 0 \\
  X_\mathrm{eq} &> 0 \\
  P_\mathrm{ll}^{\max} &> 0 \\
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
  s_\mathrm{PLL} &= \begin{cases} 1 & K_\mathrm{pll} > 0 \lor K_\mathrm{ipll} > 0 \\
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
`eqcmd`   | Input  | Known | Internal voltage command
`ipcmd`   | Input  | Known | Active-current command
`ir`      | Output | Known | Terminal current, real component
`ii`      | Output | Known | Terminal current, imaginary component
`pbranch` | Output | Known | Active power into the bus
`qbranch` | Output | Known | Reactive power into the bus

## Model Variables

### Internal Variables

#### Differential

Symbol           | Units  | Description               | Note
-----------------|--------|---------------------------|-----------------------------------------------------
$E_q$            | [p.u.] | Internal voltage          | State 1 in Fig. 1
$I_p$            | [p.u.] | Active-current state      | State 2 in Fig. 1; component base
$V_M$            | [p.u.] | Filtered terminal voltage | State 3 in Fig. 1
$x_\mathrm{PLL}$ | [p.u.] | PLL integrator            | State 4 in Fig. 1
$\delta$         | [rad]  | PLL angle                 | State 5 in Fig. 1; relative to the synchronous frame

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
-------------------|--------|---------------------------------------|-----------------------------------------------------
$V_r$              | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$              | [p.u.] | Terminal voltage, imaginary component | Bus input
$E_q^\mathrm{cmd}$ | [p.u.] | Internal voltage command              | Signal port `eqcmd`; `WEQCMD` in PSS/E
$I_p^\mathrm{cmd}$ | [p.u.] | Active-current command                | Signal port `ipcmd`; system base; `WIPCMD` in Fig. 1

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`linseg`](../../../../CommonMath.md#linear-segment), [`min`](../../../../CommonMath.md#minimum), [`ramp`](../../../../CommonMath.md#ramp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  \omega_\mathrm{base} &= 2\pi f_\mathrm{sys} \\
  V_Y &= V_i\cos\delta - V_r\sin\delta \\
  e_\mathrm{PLL} &= \dfrac{K_\mathrm{pll}}{\omega_\mathrm{base}}V_Y \\
  I_L &= \text{linseg}(V_M;\, V_\mathrm{LVPL1}, V_\mathrm{LVPL2}, G_\mathrm{LVPL}) + K_L\,\text{ramp}(V_M - V_\mathrm{LVPL2}) \\
  f_p &= \text{rrpwr}\left(I_p, \dfrac{1}{T_\mathrm{ipcmd}}(k_\mathrm{base} I_p^\mathrm{cmd} - I_p);\, R_{I_p}\right) \\
  I_X &= I_p\,\text{linseg}(E_C;\, V_{A0}, V_{A1}, 1) \\
  I_Y &= I_q^\mathrm{extra} - \dfrac{E_q}{X_\mathrm{eq}} \\
  V_n &= s_\mathrm{PLL} + (1 - s_\mathrm{PLL})E_C \\
  u_X &= s_\mathrm{PLL}\cos\delta + (1 - s_\mathrm{PLL})V_r \\
  u_Y &= s_\mathrm{PLL}\sin\delta + (1 - s_\mathrm{PLL})V_i
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{E}_q + \dfrac{1}{T_\mathrm{iqcmd}}(E_q^\mathrm{cmd} - E_q) \\
  0 &= -\dot{I}_p + f_p + s_\mathrm{LVPL}\left[\text{min}\left(f_p, \dfrac{1}{\epsilon_T}(I_L - I_p)\right) - f_p\right] \\
  0 &= -\dot{V}_M + \dfrac{1}{T_\mathrm{LVPL}}(E_C - V_M) \\
  0 &= -\dot{x}_\mathrm{PLL} + \text{antiwindup}(x_\mathrm{PLL}, K_\mathrm{ipll} e_\mathrm{PLL};\, -P_\mathrm{ll}^{\max}, P_\mathrm{ll}^{\max}) \\
  0 &= -\dot{\delta} + \omega_\mathrm{base}\,\text{clamp}(e_\mathrm{PLL} + x_\mathrm{PLL};\, -P_\mathrm{ll}^{\max}, P_\mathrm{ll}^{\max})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -I_q^\mathrm{extra} + \text{clamp}(I_q^\mathrm{extra} + E_C - V_\mathrm{HVRCR};\, 0, I_\mathrm{HVRCR}) \\
  0 &= -k_\mathrm{base} V_n I_r + I_X u_X - I_Y u_Y - \dfrac{V_n V_i}{X_\mathrm{eq}} \\
  0 &= -k_\mathrm{base} V_n I_i + I_X u_Y + I_Y u_X + \dfrac{V_n V_r}{X_\mathrm{eq}} \\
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
  I_q^\mathrm{extra} &\leftarrow \begin{cases} I_\mathrm{HVRCR} & E_C > V_\mathrm{HVRCR} \\ 0 & \text{otherwise} \end{cases} \\
  E_q &\leftarrow E_q^\mathrm{cmd} \\
  \delta &\leftarrow \text{atan2}(V_i, V_r) \\
  x_\mathrm{PLL} &\leftarrow 0 \\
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
`eq`    | [p.u.] | Internal voltage                      | $E_q$
`delta` | [rad]  | PLL angle                             | $\delta$
