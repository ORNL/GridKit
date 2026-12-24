# DGPV

DGPV is the PowerWorld model of distributed photovoltaic generation at a load.
It supplies constant power up to a current limit, scaled by smooth voltage and
frequency cut-out. It is [PVD1](../PVD1/README.md) without droop and current
lags, and it limits both current components in proportion.

## Notes

- `Vrflag` and `Frflag` must be 1: all generation reconnects when the voltage
  or the frequency recovers. Partial and permanent cut-out need the memory of
  the lowest value and are not modeled.
- The connected fraction follows the voltage and the frequency through a 1 ms
  lag.
- The model is separate from the load and connects to the same bus.
  $P_\mathrm{init}$ and $Q_\mathrm{init}$ of Fig. 1 are the ports `pref` and
  `qref`.
- The frequency cut-out is evaluated in rad/s.

## Block Diagram

![DGPV converter block diagram](../../../../../docs/Figures/PhasorDynamics/DGPV/diagram.png)

Figure 1: DGPV converter model. Figure courtesy of the
[PowerWorld DGPV model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Distributed%20Generation%20DGPV.htm).

## Model Parameters

Symbol            | Units  | JSON     | Description                                        | Typical Value | Note
------------------|--------|----------|----------------------------------------------------|---------------|----------
$S^\mathrm{base}$ | [MVA]  | `mva`    | Component power base                               | 100.0         |
$I^{\max}$        | [p.u.] | `Imax`   | Apparent current limit                             | 1.2           |
$V_{t0}$          | [p.u.] | `Vt0`    | Voltage below which all generation is cut out      | 0.88          |
$V_{t1}$          | [p.u.] | `Vt1`    | Voltage below which cut-out starts                 | 0.9           |
$V_{t2}$          | [p.u.] | `Vt2`    | Voltage above which cut-out starts                 | 1.1           |
$V_{t3}$          | [p.u.] | `Vt3`    | Voltage above which all generation is cut out      | 1.2           |
$r_V$             | [-]    | `Vrflag` | Fraction that reconnects after a voltage cut-out   | 1.0           | Must be 1
$f_{t0}$          | [p.u.] | `Ft0`    | Frequency below which all generation is cut out    | 0.9917        |
$f_{t1}$          | [p.u.] | `Ft1`    | Frequency below which cut-out starts               | 0.995         |
$f_{t2}$          | [p.u.] | `Ft2`    | Frequency above which cut-out starts               | 1.005         |
$f_{t3}$          | [p.u.] | `Ft3`    | Frequency above which all generation is cut out    | 1.0083        |
$r_f$             | [-]    | `Frflag` | Fraction that reconnects after a frequency cut-out | 1.0           | Must be 1

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  S^\mathrm{base} &> 0 \\
  I^{\max} &> 0 \\
  V_{t0} &< V_{t1} < V_{t2} < V_{t3} \\
  r_V &= 1 \\
  f_{t0} &< f_{t1} < f_{t2} < f_{t3} \\
  r_f &= 1
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  V_T^{\min} &= 0.01 \\
  T_F &= 10^{-3} \\
  \omega_0 &= 2\pi f^\mathrm{base}
\end{aligned}
```

## Model Ports

Name      | Port   | Init  | Description
----------|--------|-------|--------------------------------------
`bus`     | Bus    | Known | Terminal bus voltage
`freq`    | Input  | Known | Bus frequency, absolute per unit
`pref`    | Input  | Known | Active-power reference
`qref`    | Input  | Known | Reactive-power reference
`ir`      | Output | Known | Terminal current, real component
`ii`      | Output | Known | Terminal current, imaginary component
`pbranch` | Output | Known | Active power into the bus
`qbranch` | Output | Known | Reactive power into the bus

## Model Variables

### Internal Variables

#### Differential

Symbol | Units | Description        | Note
-------|-------|--------------------|-----
$F$    | [-]   | Connected fraction |

#### Algebraic

Symbol          | Units  | Description                           | Note
----------------|--------|---------------------------------------|-----------------------------------------
$I_r$           | [p.u.] | Terminal current, real component      | System base; published through `ir`
$I_i$           | [p.u.] | Terminal current, imaginary component | System base; published through `ii`
$P^\mathrm{br}$ | [p.u.] | Active power into the bus             | System base; published through `pbranch`
$Q^\mathrm{br}$ | [p.u.] | Reactive power into the bus           | System base; published through `qbranch`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                           | Note
-----------------|--------|---------------------------------------|--------------------------------
$V_r$            | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$            | [p.u.] | Terminal voltage, imaginary component | Bus input
$f$              | [p.u.] | Bus frequency, absolute per unit      | Signal port `freq`
$P^\mathrm{ref}$ | [p.u.] | Active-power reference                | Signal port `pref`; system base
$Q^\mathrm{ref}$ | [p.u.] | Reactive-power reference              | Signal port `qref`; system base

## Model Equations

Functions: [`linseg`](../../../../CommonMath.md#linear-segment), [`max`](../../../../CommonMath.md#maximum), [`ramp`](../../../../CommonMath.md#ramp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_D &= \text{max}(E_C, V_T^{\min}) \\
  F_V &= \text{linseg}(E_C;\, V_{t0}, V_{t1}, 1)\left[1 - \text{linseg}(E_C;\, V_{t2}, V_{t3}, 1)\right] \\
  F_f &= \text{linseg}(\omega_0 f;\, \omega_0 f_{t0}, \omega_0 f_{t1}, 1)\left[1 - \text{linseg}(\omega_0 f;\, \omega_0 f_{t2}, \omega_0 f_{t3}, 1)\right] \\
  I_p^\mathrm{cmd} &= \dfrac{k_\mathrm{base}P^\mathrm{ref}}{V_D} \\
  I_q^\mathrm{cmd} &= \dfrac{k_\mathrm{base}Q^\mathrm{ref}}{V_D} \\
  k_I &= \dfrac{I^{\max}}{\sqrt{(I^{\max})^2 + \text{ramp}\left((I_p^\mathrm{cmd})^2 + (I_q^\mathrm{cmd})^2 - (I^{\max})^2\right)}} \\
  I_p &= F k_I I_p^\mathrm{cmd} \\
  I_q &= F k_I I_q^\mathrm{cmd}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{F} + \dfrac{1}{T_F}(F_V F_f - F)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{base} E_C I_r + V_r I_p + V_i I_q \\
  0 &= -k_\mathrm{base} E_C I_i + V_i I_p - V_r I_q \\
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

Symbol           | Units  | JSON         | Description                                                    | Default
-----------------|--------|--------------|----------------------------------------------------------------|--------
$I_r$            | [p.u.] | `ir`         | Initial real terminal current into the bus on system base      |
$I_i$            | [p.u.] | `ii`         | Initial imaginary terminal current into the bus on system base |
                 | -      | `in_service` | Initial service status                                         | `true`
$P^\mathrm{br}$  | [p.u.] | `pbranch`    | Active power into the bus                                      |
$Q^\mathrm{br}$  | [p.u.] | `qbranch`    | Reactive power into the bus                                    |
$f$              | [p.u.] | `freq`       | Bus frequency, absolute per unit                               | 1.0
$P^\mathrm{ref}$ | [p.u.] | `pref`       | Active-power reference                                         | 0.0
$Q^\mathrm{ref}$ | [p.u.] | `qref`       | Reactive-power reference                                       | 0.0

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
  F_f &\leftarrow \text{linseg}(\omega_0 f;\, \omega_0 f_{t0}, \omega_0 f_{t1}, 1)\left[1 - \text{linseg}(\omega_0 f;\, \omega_0 f_{t2}, \omega_0 f_{t3}, 1)\right] \\
  F_V &\leftarrow \text{linseg}(E_C;\, V_{t0}, V_{t1}, 1)\left[1 - \text{linseg}(E_C;\, V_{t2}, V_{t3}, 1)\right] \\
  F &\leftarrow F_V F_f
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|------------------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | $P^\mathrm{br}$ (system base)
`q`     | [p.u.] | Reactive power into the bus           | $Q^\mathrm{br}$ (system base)
`cut`   | [-]    | Connected fraction                    | $F$
