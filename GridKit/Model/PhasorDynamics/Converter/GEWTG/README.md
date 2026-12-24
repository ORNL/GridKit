# GEWTG

GEWTG is the generator and converter model of GE wind turbines, either a doubly
fed asynchronous generator behind a reactance or a full converter, with
low-voltage power logic and high-voltage reactive-current logic.

## Notes

- `fcflg` = 0 reads `eqcmd` of EXWTGE, `fcflg` = 1 reads `iqcmd` of EWTGFC. The
  other command is ignored.
- `eqcmd` above the terminal voltage and a positive `iqcmd` give reactive power
  into the bus.
- The voltage trip levels and times `dVtrp1` to `dTtrp6` need timers and are
  not modeled.
- PowerWorld lists no value of $I_\mathrm{LVPL1}$; 1.11 p.u. is that of the GE
  model report. The switch `LVPLSW` of Fig. 1 is not in the parameter list;
  LVPL is always on.
- The extra reactive current of the high-voltage logic has no upper bound, as
  drawn. The network must be able to respond to it.
- The rate limit [`rrpwr`](../REGCA/README.md#appendix-a-rrpwr) is defined in
  the REGCA README.
- The active-current state follows the moving LVPL limit through a 1 ms lag.
- Figure 1 shows the doubly fed machine. The full converter has no reactance
  $X''$ and takes the reactive-current command in place of $E_q$.

## Block Diagram

![GEWTG converter block diagram](../../../../../docs/Figures/PhasorDynamics/GEWTG/diagram.png)

Figure 1: GEWTG converter model. Figure courtesy of the
[PowerWorld GEWTG model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Machine%20Model%20GEWTG.htm).

## Model Parameters

Symbol            | Units     | JSON    | Description                               | Typical Value | Note
------------------|-----------|---------|-------------------------------------------|---------------|------------------------------------------------------
$S^\mathrm{base}$ | [MVA]     | `mva`   | Component power base                      | 100.0         |
$X''$             | [p.u.]    | `Lpp`   | Generator effective reactance             | 0.8           |
$s_\mathrm{FC}$   | [boolean] | `fcflg` | Full converter flag                       | `false`       | 0 doubly fed asynchronous generator; 1 full converter
$R_p$             | [p.u./s]  | `rrpwr` | Active-current magnitude rate limit       | 10.0          |
$V_\mathrm{brk}$  | [p.u.]    | `brkpt` | LVPL characteristic breakpoint voltage    | 0.9           |
$V_\mathrm{zero}$ | [p.u.]    | `zerox` | LVPL characteristic zero-crossing voltage | 0.5           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  S^\mathrm{base} &> 0 \\
  V_\mathrm{zero} &\ge 0 \\
  s_\mathrm{FC} &\in \{0, 1\} \\
  X'' &> 0 \\
  R_p &> 0 \\
  V_\mathrm{zero} &< V_\mathrm{brk}
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  K_L &= 100 \\
  I_\mathrm{LVPL1} &= 1.11 \\
  V^\mathrm{lim} &= 1.2 \\
  V_{A0} &= 0.4 \\
  V_{A1} &= 0.8 \\
  T_\mathrm{cmd} &= 0.02 \\
  \epsilon_T &= 10^{-3}
\end{aligned}
```

## Model Ports

Name      | Port   | Init    | Description
----------|--------|---------|--------------------------------------
`bus`     | Bus    | Known   | Terminal bus voltage
`eqcmd`   | Input  | Unknown | Internal voltage command
`iqcmd`   | Input  | Unknown | Reactive-current command
`ipcmd`   | Input  | Unknown | Active-current command
`ir`      | Output | Known   | Terminal current, real component
`ii`      | Output | Known   | Terminal current, imaginary component
`pbranch` | Output | Known   | Active power into the bus
`qbranch` | Output | Known   | Reactive power into the bus

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description               | Note
-------|--------|---------------------------|-------------------------------------------------------------------------------
$E_q$  | [p.u.] | Internal voltage          | State 1 in Fig. 1; reactive current on component base with $s_\mathrm{FC} = 1$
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
$I_q^\mathrm{cmd}$ | [p.u.] | Reactive-current command              | Signal port `iqcmd`; system base
$I_p^\mathrm{cmd}$ | [p.u.] | Active-current command                | Signal port `ipcmd`; system base

## Model Equations

Functions: [`linseg`](../../../../CommonMath.md#linear-segment), [`min`](../../../../CommonMath.md#minimum), [`ramp`](../../../../CommonMath.md#ramp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  I_L &= \text{linseg}(V_M;\, V_\mathrm{zero}, V_\mathrm{brk}, I_\mathrm{LVPL1}) + K_L\,\text{ramp}(V_M - V_\mathrm{brk}) \\
  f_p &= \text{rrpwr}\left(I_p, \dfrac{1}{T_\mathrm{cmd}}(k_\mathrm{base} I_p^\mathrm{cmd} - I_p);\, R_p\right) \\
  I_p^\mathrm{net} &= I_p\,\text{linseg}(E_C;\, V_{A0}, V_{A1}, 1) \\
  I_q^\mathrm{net} &= \dfrac{1 - s_\mathrm{FC}}{X''}(E_q - E_C) + s_\mathrm{FC}E_q - I_q^\mathrm{extra}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{E}_q + \dfrac{1}{T_\mathrm{cmd}}\left[(1 - s_\mathrm{FC})E_q^\mathrm{cmd} + s_\mathrm{FC}k_\mathrm{base}I_q^\mathrm{cmd} - E_q\right] \\
  0 &= -\dot{I}_p + \text{min}\left(f_p, \dfrac{1}{\epsilon_T}(I_L - I_p)\right) \\
  0 &= -\dot{V}_M + \dfrac{1}{T_\mathrm{cmd}}(E_C - V_M)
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

### Input Initialization

```math
\begin{aligned}
  V_r, V_i &\leftarrow \text{terminal bus voltage} \\
  I_r, I_i &\leftarrow \text{terminal current of the state file}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  P^\mathrm{br} &\leftarrow V_r I_r + V_i I_i \\
  Q^\mathrm{br} &\leftarrow V_i I_r - V_r I_i \\
  V_M &\leftarrow E_C \\
  I_p &\leftarrow \dfrac{k_\mathrm{base} P^\mathrm{br}}{E_C\,\text{linseg}(E_C;\, V_{A0}, V_{A1}, 1)} \\
  f_p &\leftarrow \text{root of } \dot I_p = 0 \\
  I_q^\mathrm{extra} &\leftarrow V^\mathrm{lim} - E_C - \text{ramp}^{-1}(V^\mathrm{lim} - E_C) \\
  I_s &\leftarrow \dfrac{k_\mathrm{base} Q^\mathrm{br}}{E_C} + I_q^\mathrm{extra} \\
  E''_q &\leftarrow E_C + X'' I_s \\
  E_q &\leftarrow (1 - s_\mathrm{FC})E''_q + s_\mathrm{FC}I_s
\end{aligned}
```

Initialization rejects $E_C$ outside $[V_{A1}, V^\mathrm{lim})$ and $I_p$ above
$I_L$.

### Output Initialization

```math
\begin{aligned}
  E_q^\mathrm{cmd} &\leftarrow E''_q \\
  I_q^\mathrm{cmd} &\leftarrow \dfrac{I_s}{k_\mathrm{base}} \\
  I_p^\mathrm{cmd} &\leftarrow \dfrac{1}{k_\mathrm{base}}(I_p + T_\mathrm{cmd} f_p)
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|------------------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | $P^\mathrm{br}$ (system base)
`q`     | [p.u.] | Reactive power into the bus           | $Q^\mathrm{br}$ (system base)
