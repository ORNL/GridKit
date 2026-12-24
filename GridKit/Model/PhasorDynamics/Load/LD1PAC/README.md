# LD1PAC

LD1PAC is a performance model of aggregate single-phase air-conditioner
compressors with contactors and thermal relays. The model covers the running
motors, the configuration that data sets select by a stall delay of 9999 s.

## Notes

- `Tstall` must be at least 9999. Stalling after a delay and restarting
  (`Vstall`, `Frst`, `Vrst`, `Trst`) need timers and are not modeled. Motors A
  and B of Fig. 1 differ only after a stall and are one motor here.
- The motor is on the stall curve while the running curve needs more power than
  the stall curve gives, and returns to the running curve when the voltage
  recovers, as the page specifies before the stall timer expires. The page
  finds the voltage of this transition by iteration.
- `Vc1on` and `Vc2on` must equal `Vc1off` and `Vc2off`. A contactor that closes
  at a higher voltage than it opens needs memory.
- `fuvr` must be 0. The undervoltage relays (`uvtr1`, `uvtr2`, `ttr1`, `ttr2`)
  are not modeled.
- The thermal relays see the motor current behind the contactors,
  $K_\mathrm{con}$ times the current of the running motors.
- The thermal relays disconnect the fraction that the temperature sets. The
  page gives no rule for reconnection, so the fraction returns when the motor
  cools.
- $Q_0$ uses $K_{Q1}$ and $N_{Q1}$, so that `CompPF` is the power factor at 1
  p.u., as in the WECC specification. The page prints $K_{P1}$ and $N_{P1}$
  there.
- The network sees the admittance of the motor at the filtered voltage, so a
  solution exists at any voltage. The shunt susceptance $B_\mathrm{sh}$, the
  shunt of the page, supplies the rest of the initial reactive power.
- The state file gives the motor current. The load split `Pul` is not a
  parameter.

## Block Diagram

![LD1PAC load block diagram](../../../../../docs/Figures/PhasorDynamics/LD1PAC/diagram.png)

Figure 1: LD1PAC load model. Figure courtesy of the
[PowerWorld LD1PAC model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Load%20Characteristic%20LD1PAC.htm).

## Model Parameters

Symbol             | Units  | JSON     | Description                                               | Typical Value | Note
-------------------|--------|----------|-----------------------------------------------------------|---------------|-----------------------------------------------------------------------------------------------------
$T_V$              | [s]    | `TV`     | Voltage measurement time constant                         | 0.02          |
$T_f$              | [s]    | `Tf`     | Frequency measurement time constant                       | 0.05          |
$p_\mathrm{f}$     | [-]    | `CompPF` | Power factor at a voltage of 1 p.u.                       | 0.98          |
$R_\mathrm{stall}$ | [p.u.] | `Rstall` | Stall resistance                                          | 0.1           |
$X_\mathrm{stall}$ | [p.u.] | `Xstall` | Stall reactance                                           | 0.1           |
$T_\mathrm{stall}$ | [s]    | `Tstall` | Stall time delay                                          | 9999.0        | At least 9999, no stalling
$L_\mathrm{fadj}$  | [-]    | `LFadj`  | Adjustment of the breakdown voltage to the loading factor | 0.0           |
$K_{P1}$           | [p.u.] | `KP1`    | Active-power coefficient above breakdown                  | 0.0           |
$K_{P2}$           | [p.u.] | `KP2`    | Active-power coefficient below breakdown                  | 12.0          |
$N_{P1}$           | [-]    | `NP1`    | Active-power exponent above breakdown                     | 1.0           |
$N_{P2}$           | [-]    | `NP2`    | Active-power exponent below breakdown                     | 3.2           |
$K_{Q1}$           | [p.u.] | `KQ1`    | Reactive-power coefficient above breakdown                | 6.0           |
$K_{Q2}$           | [p.u.] | `KQ2`    | Reactive-power coefficient below breakdown                | 11.0          |
$N_{Q1}$           | [-]    | `NQ1`    | Reactive-power exponent above breakdown                   | 2.0           |
$N_{Q2}$           | [-]    | `NQ2`    | Reactive-power exponent below breakdown                   | 2.5           |
$V_\mathrm{brk}$   | [p.u.] | `Vbrk`   | Breakdown voltage                                         | 0.86          |
$K_\mathrm{pf}$    | [p.u.] | `CmpKpf` | Active-power frequency sensitivity                        | 1.0           |
$K_\mathrm{qf}$    | [p.u.] | `CmpKqf` | Reactive-power frequency sensitivity                      | -3.3          |
$V_\mathrm{c1off}$ | [p.u.] | `Vc1off` | Voltage at which contactors start to open                 | 0.5           |
$V_\mathrm{c2off}$ | [p.u.] | `Vc2off` | Voltage at which all contactors are open                  | 0.4           |
$V_\mathrm{c1on}$  | [p.u.] | `Vc1on`  | Voltage at which all contactors are closed                | 0.5           | Must equal `Vc1off`
$V_\mathrm{c2on}$  | [p.u.] | `Vc2on`  | Voltage at which contactors start to close                | 0.4           | Must equal `Vc2off`
$T_\mathrm{th}$    | [s]    | `Tth`    | Heating time constant                                     | 15.0          |
$\theta_1$         | [p.u.] | `Th1t`   | Temperature at which relays start to trip                 | 0.7           |
$\theta_2$         | [p.u.] | `Th2t`   | Temperature at which all relays have tripped              | 1.9           |
$f_\mathrm{uvr}$   | [-]    | `fuvr`   | Fraction with undervoltage relays                         | 0.0           | Must be 0
$S^\mathrm{base}$  | [MVA]  | `MBase`  | Motor power base                                          | 0.0           | 0 selects the initial active power; a negative value divides it by its magnitude, the loading factor

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_V, T_f\} \\
  R_\mathrm{stall}, K_{P2}, V_\mathrm{c2off}, V_\mathrm{c2on} &\ge 0 \\
  0 < p_\mathrm{f} &\le 1 \\
  X_\mathrm{stall} &> 0 \\
  T_\mathrm{stall} &\ge 9999 \\
  N_{P1}, N_{P2}, N_{Q1}, N_{Q2} &> 0 \\
  V_\mathrm{c2off} &< V_\mathrm{c1off} \\
  V_\mathrm{c1on} = V_\mathrm{c1off},\; V_\mathrm{c2on} &= V_\mathrm{c2off} \\
  T_\mathrm{th} &> 0 \\
  0 < \theta_1 &< \theta_2 \\
  0 < V_\mathrm{brk}^\ast &< 1 \\
  f_\mathrm{uvr} &= 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  G_\mathrm{stall} &= \dfrac{R_\mathrm{stall}}{R_\mathrm{stall}^2 + X_\mathrm{stall}^2} \\
  B_\mathrm{stall} &= \dfrac{X_\mathrm{stall}}{R_\mathrm{stall}^2 + X_\mathrm{stall}^2} \\
  V_\mathrm{brk}^\ast &= \begin{cases} V_\mathrm{brk} & S^\mathrm{base} \ge 0 \\
  V_\mathrm{brk}\left[1 + L_\mathrm{fadj}(|S^\mathrm{base}| - 1)\right] & S^\mathrm{base} < 0 \end{cases}
\end{aligned}
```

## Model Ports

Name   | Port  | Init  | Description
-------|-------|-------|---------------------------------
`bus`  | Bus   | Known | Terminal bus voltage
`freq` | Input | Known | Bus frequency, absolute per unit

## Model Variables

### Internal Variables

#### Differential

Symbol         | Units  | Description                  | Note
---------------|--------|------------------------------|-----
$V_\mathrm{f}$ | [p.u.] | Filtered terminal voltage    |
$f_\Delta$     | [p.u.] | Filtered frequency deviation |
$\theta$       | [p.u.] | Motor temperature            |

#### Algebraic

Symbol | Units  | Description                           | Note
-------|--------|---------------------------------------|------------
$I_r$  | [p.u.] | Terminal current, real component      | System base
$I_i$  | [p.u.] | Terminal current, imaginary component | System base

### External Variables

#### Differential

None.

#### Algebraic

Symbol | Units  | Description                           | Note
-------|--------|---------------------------------------|-------------------
$V_r$  | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$  | [p.u.] | Terminal voltage, imaginary component | Bus input
$f$    | [p.u.] | Bus frequency, absolute per unit      | Signal port `freq`

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`linseg`](../../../../CommonMath.md#linear-segment), [`ramp`](../../../../CommonMath.md#ramp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_\mathrm{up} &= \text{ramp}(V_\mathrm{f} - V_\mathrm{brk}^\ast) \\
  V_\mathrm{dn} &= \text{ramp}(V_\mathrm{brk}^\ast - V_\mathrm{f}) \\
  P_\mathrm{run} &= (P_0 + K_{P1} V_\mathrm{up}^{N_{P1}} + K_{P2} V_\mathrm{dn}^{N_{P2}})(1 + K_\mathrm{pf}f_\Delta) \\
  Q_\mathrm{run} &= (Q_0 + K_{Q1} V_\mathrm{up}^{N_{Q1}} + K_{Q2} V_\mathrm{dn}^{N_{Q2}})(1 + K_\mathrm{qf}f_\Delta) \\
  s_\mathrm{st} &= \text{above}(P_\mathrm{run};\, G_\mathrm{stall} V_\mathrm{f}^2) \\
  G_\mathrm{m} &= (1 - s_\mathrm{st})\dfrac{P_\mathrm{run}}{V_\mathrm{f}^2} + s_\mathrm{st} G_\mathrm{stall} \\
  B_\mathrm{m} &= (1 - s_\mathrm{st})\dfrac{Q_\mathrm{run}}{V_\mathrm{f}^2} + s_\mathrm{st} B_\mathrm{stall} \\
  K_\mathrm{con} &= \text{linseg}(V_\mathrm{f};\, V_\mathrm{c2off}, V_\mathrm{c1off}, 1) \\
  K_\mathrm{on} &= K_\mathrm{con}\left[1 - \text{linseg}(\theta;\, \theta_1, \theta_2, 1)\right] \\
  G &= K_\mathrm{on} G_\mathrm{m} \\
  B &= K_\mathrm{on} B_\mathrm{m} + B_\mathrm{sh}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_\mathrm{f} + \dfrac{1}{T_V}(E_C - V_\mathrm{f}) \\
  0 &= -\dot{f}_\Delta + \dfrac{1}{T_f}(f - 1 - f_\Delta) \\
  0 &= -\dot{\theta} + \dfrac{1}{T_\mathrm{th}}\left[R_\mathrm{stall}K_\mathrm{con}^2V_\mathrm{f}^2(G_\mathrm{m}^2 + B_\mathrm{m}^2) - \theta\right]
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{base} I_r - G V_r - B V_i \\
  0 &= -k_\mathrm{base} I_i - G V_i + B V_r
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

Symbol | Units  | JSON         | Description                                                    | Default
-------|--------|--------------|----------------------------------------------------------------|--------
$I_r$  | [p.u.] | `ir`         | Initial real terminal current into the bus on system base      |
$I_i$  | [p.u.] | `ii`         | Initial imaginary terminal current into the bus on system base |
       | -      | `in_service` | Initial service status                                         | `true`
$f$    | [p.u.] | `freq`       | Bus frequency, absolute per unit                               | 1.0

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
  P_\mathrm{init} &\leftarrow -(V_r I_r + V_i I_i) \\
  k_\mathrm{base} &\leftarrow \begin{cases} S^\mathrm{sys} / S^\mathrm{base} & S^\mathrm{base} > 0 \\ 1 / P_\mathrm{init} & S^\mathrm{base} = 0 \\ |S^\mathrm{base}| / P_\mathrm{init} & S^\mathrm{base} < 0 \end{cases} \\
  V_\mathrm{f} &\leftarrow E_C \\
  f_\Delta &\leftarrow f - 1 \\
  P_\mathrm{m} &\leftarrow k_\mathrm{base}P_\mathrm{init} \\
  Q_0 &\leftarrow \dfrac{\sqrt{1 - p_\mathrm{f}^2}}{p_\mathrm{f}}P_\mathrm{m} - K_{Q1}(1 - V_\mathrm{brk}^\ast)^{N_{Q1}} \\
  V_\mathrm{dn} &\leftarrow \text{ramp}(V_\mathrm{brk}^\ast - V_\mathrm{f}) \\
  V_\mathrm{up} &\leftarrow \text{ramp}(V_\mathrm{f} - V_\mathrm{brk}^\ast) \\
  Q_\mathrm{run} &\leftarrow (Q_0 + K_{Q1} V_\mathrm{up}^{N_{Q1}} + K_{Q2} V_\mathrm{dn}^{N_{Q2}})(1 + K_\mathrm{qf}f_\Delta) \\
  P_0 &\leftarrow \dfrac{P_\mathrm{m}}{1 + K_\mathrm{pf}f_\Delta} - K_{P1} V_\mathrm{up}^{N_{P1}} - K_{P2} V_\mathrm{dn}^{N_{P2}} \\
  P_\mathrm{run} &\leftarrow (P_0 + K_{P1} V_\mathrm{up}^{N_{P1}} + K_{P2} V_\mathrm{dn}^{N_{P2}})(1 + K_\mathrm{pf}f_\Delta) \\
  s_\mathrm{st} &\leftarrow \text{above}(P_\mathrm{run};\, G_\mathrm{stall} V_\mathrm{f}^2) \\
  B_\mathrm{m} &\leftarrow (1 - s_\mathrm{st})\dfrac{Q_\mathrm{run}}{V_\mathrm{f}^2} + s_\mathrm{st} B_\mathrm{stall} \\
  G_\mathrm{m} &\leftarrow (1 - s_\mathrm{st})\dfrac{P_\mathrm{run}}{V_\mathrm{f}^2} + s_\mathrm{st} G_\mathrm{stall} \\
  K_\mathrm{con} &\leftarrow \text{linseg}(V_\mathrm{f};\, V_\mathrm{c2off}, V_\mathrm{c1off}, 1) \\
  \theta &\leftarrow R_\mathrm{stall}K_\mathrm{con}^2V_\mathrm{f}^2(G_\mathrm{m}^2 + B_\mathrm{m}^2) \\
  K_\mathrm{on} &\leftarrow K_\mathrm{con}\left[1 - \text{linseg}(\theta;\, \theta_1, \theta_2, 1)\right] \\
  B_\mathrm{sh} &\leftarrow -\dfrac{k_\mathrm{base}}{E_C^2}(V_i I_r - V_r I_i) - K_\mathrm{on} B_\mathrm{m}
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|--------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | System base
`q`     | [p.u.] | Reactive power into the bus           | System base
`temp`  | [p.u.] | Motor temperature                     | $\theta$
