# PVD1

PVD1 is the WECC aggregate model of distributed photovoltaic generation, with
voltage and frequency droop, a current limit, and smooth voltage and frequency
cut-out.

## Notes

- `Vrflag` and `Frflag` must be 1: all generation reconnects when the voltage
  or the frequency recovers. Partial and permanent cut-out need the memory of
  the lowest value and are not modeled.
- $V_\mathrm{comp}$ adds $j X_c I$ for a current into the bus, as in Fig. 1.
- `Dqdv` is the slope of reactive power against voltage and `fdbd` is the
  frequency reference minus the frequency at which the droop starts. Neither
  may be positive.
- `paux` is $P_\mathrm{ext}$ in Fig. 1.
- The frequency functions are evaluated in rad/s.
- `qmin` and `accel` are not used by PowerWorld and are omitted.

## Block Diagram

![PVD1 converter block diagram](../../../../../docs/Figures/PhasorDynamics/PVD1/diagram.png)

Figure 1: PVD1 converter model. Figure courtesy of the
[PowerWorld PVD1 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Machine%20Model%20PVD1.htm).

## Model Parameters

Symbol            | Units     | JSON     | Description                                        | Typical Value | Note
------------------|-----------|----------|----------------------------------------------------|---------------|-------------------------------------------------------
$S^\mathrm{base}$ | [MVA]     | `mva`    | Component power base                               | 100.0         |
$s_\mathrm{PQ}$   | [boolean] | `Pqflag` | Current priority flag                              | `false`       | 0 reactive-current priority; 1 active-current priority
$X_c$             | [p.u.]    | `Xc`     | Line drop compensation reactance                   | 0.0           |
$Q^{\max}$        | [p.u.]    | `Qmx`    | Maximum reactive power of the voltage droop        | 0.328         |
$Q^{\min}$        | [p.u.]    | `Qmn`    | Minimum reactive power of the voltage droop        | -0.328        |
$V_0$             | [p.u.]    | `V0`     | Lower limit of the voltage droop deadband          | 0.9           |
$V_1$             | [p.u.]    | `V1`     | Upper limit of the voltage droop deadband          | 1.1           |
$D_\mathrm{qv}$   | [p.u.]    | `Dqdv`   | Voltage droop slope                                | 0.0           | Not positive
$f_\mathrm{db}$   | [p.u.]    | `fdbd`   | Overfrequency droop deadband                       | -0.0006       | Not positive
$D_\mathrm{dn}$   | [p.u.]    | `Ddn`    | Down-regulation droop gain                         | 20.0          |
$I^{\max}$        | [p.u.]    | `Imax`   | Apparent current limit                             | 1.2           |
$V_{t0}$          | [p.u.]    | `Vt0`    | Voltage below which all generation is cut out      | 0.88          |
$V_{t1}$          | [p.u.]    | `Vt1`    | Voltage below which cut-out starts                 | 0.9           |
$V_{t2}$          | [p.u.]    | `Vt2`    | Voltage above which cut-out starts                 | 1.1           |
$V_{t3}$          | [p.u.]    | `Vt3`    | Voltage above which all generation is cut out      | 1.2           |
$r_V$             | [-]       | `Vrflag` | Fraction that reconnects after a voltage cut-out   | 1.0           | Must be 1
$f_{t0}$          | [p.u.]    | `Ft0`    | Frequency below which all generation is cut out    | 0.9917        |
$f_{t1}$          | [p.u.]    | `Ft1`    | Frequency below which cut-out starts               | 0.995         |
$f_{t2}$          | [p.u.]    | `Ft2`    | Frequency above which cut-out starts               | 1.005         |
$f_{t3}$          | [p.u.]    | `Ft3`    | Frequency above which all generation is cut out    | 1.0083        |
$r_f$             | [-]       | `Frflag` | Fraction that reconnects after a frequency cut-out | 1.0           | Must be 1
$T_g$             | [s]       | `Tg`     | Inverter current lag time constant                 | 0.02          |
$T_f$             | [s]       | `Tf`     | Frequency measurement lag time constant            | 0.05          |
$V_T^{\max}$      | [p.u.]    | `Vtmax`  | Voltage limit of the reactive-current management   | 1.2           |
$V_{A1}$          | [p.u.]    | `Lvpnt1` | Voltage of full active current                     | 0.8           |
$V_{A0}$          | [p.u.]    | `lvpnt0` | Voltage of zero active current                     | 0.4           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_g, T_f\} \\
  S^\mathrm{base} &> 0 \\
  D_\mathrm{dn}, V_{A0} &\ge 0 \\
  s_\mathrm{PQ} &\in \{0, 1\} \\
  Q^{\min} &< 0 < Q^{\max} \\
  V_0 &< V_1 \\
  D_\mathrm{qv} &\le 0 \\
  f_\mathrm{db} &\le 0 \\
  I^{\max} &> 0 \\
  V_{t0} &< V_{t1} < V_{t2} < V_{t3} \\
  r_V &= 1 \\
  f_{t0} &< f_{t1} < f_{t2} < f_{t3} \\
  r_f &= 1 \\
  V_{A0} &< V_{A1} < V_T^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  V_T^{\min} &= 0.01 \\
  \omega_0 &= 2\pi f^\mathrm{base}
\end{aligned}
```

## Model Ports

Name      | Port   | Init  | Description
----------|--------|-------|---------------------------------------
`bus`     | Bus    | Known | Terminal bus voltage
`freq`    | Input  | Known | Bus frequency, absolute per unit
`freqref` | Input  | Known | Frequency reference, absolute per unit
`paux`    | Input  | Known | Auxiliary power input
`pref`    | Input  | Known | Active-power reference
`qref`    | Input  | Known | Reactive-power reference
`ir`      | Output | Known | Terminal current, real component
`ii`      | Output | Known | Terminal current, imaginary component
`pbranch` | Output | Known | Active power into the bus
`qbranch` | Output | Known | Reactive power into the bus

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description        | Note
-------|--------|--------------------|---------------------------------------------------------
$I_q$  | [p.u.] | Reactive current   | State 1 in Fig. 1; component base; positive into the bus
$I_p$  | [p.u.] | Active current     | State 2 in Fig. 1; component base
$f_M$  | [p.u.] | Filtered frequency | State 3 in Fig. 1

#### Algebraic

Symbol               | Units  | Description                                              | Note
---------------------|--------|----------------------------------------------------------|-----------------------------------------
$V_\mathrm{comp}$    | [p.u.] | Compensated voltage                                      |
$I_\mathrm{rem}$     | [p.u.] | Remaining current on the other axis                      | Component base
$I_p^{\lim}$         | [p.u.] | Limited active current                                   | Component base
$I_q^{\lim}$         | [p.u.] | Limited reactive current                                 | Component base
$I_q^\mathrm{extra}$ | [p.u.] | Reactive current absorbed by the high-voltage management | Component base
$I_r$                | [p.u.] | Terminal current, real component                         | System base; published through `ir`
$I_i$                | [p.u.] | Terminal current, imaginary component                    | System base; published through `ii`
$P^\mathrm{br}$      | [p.u.] | Active power into the bus                                | System base; published through `pbranch`
$Q^\mathrm{br}$      | [p.u.] | Reactive power into the bus                              | System base; published through `qbranch`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                            | Note
-----------------|--------|----------------------------------------|--------------------------------
$V_r$            | [p.u.] | Terminal voltage, real component       | Bus input
$V_i$            | [p.u.] | Terminal voltage, imaginary component  | Bus input
$f$              | [p.u.] | Bus frequency, absolute per unit       | Signal port `freq`
$f_\mathrm{ref}$ | [p.u.] | Frequency reference, absolute per unit | Signal port `freqref`
$P^\mathrm{aux}$ | [p.u.] | Auxiliary power input                  | Signal port `paux`; system base
$P^\mathrm{ref}$ | [p.u.] | Active-power reference                 | Signal port `pref`; system base
$Q^\mathrm{ref}$ | [p.u.] | Reactive-power reference               | Signal port `qref`; system base

## Model Equations

Functions: [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`linseg`](../../../../CommonMath.md#linear-segment), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_{cr} &= V_r - X_c k_\mathrm{base} I_i \\
  V_{ci} &= V_i + X_c k_\mathrm{base} I_r \\
  F_V &= \text{linseg}(E_C;\, V_{t0}, V_{t1}, 1)\left[1 - \text{linseg}(E_C;\, V_{t2}, V_{t3}, 1)\right] \\
  F_f &= \text{linseg}(\omega_0 f_M;\, \omega_0 f_{t0}, \omega_0 f_{t1}, 1)\left[1 - \text{linseg}(\omega_0 f_M;\, \omega_0 f_{t2}, \omega_0 f_{t3}, 1)\right] \\
  P_\mathrm{drp} &= \dfrac{D_\mathrm{dn}}{\omega_0}\text{min}\left(\omega_0(f_\mathrm{ref} - f_M - f_\mathrm{db}), 0\right) \\
  Q_\mathrm{drp} &= \text{clamp}\left(D_\mathrm{qv}\,\text{deadband2}(V_\mathrm{comp};\, V_0, V_1);\, Q^{\min}, Q^{\max}\right) \\
  V_D &= \text{max}(E_C, V_T^{\min}) \\
  F &= F_V F_f \\
  I_p^\mathrm{cmd} &= F I_p^{\lim} \\
  I_q^\mathrm{cmd} &= F I_q^{\lim} \\
  I_\mathrm{pr} &= \text{clamp}\left(I_q^\mathrm{cmd} + s_\mathrm{PQ}(I_p^\mathrm{cmd} - I_q^\mathrm{cmd});\, -I^{\max}, I^{\max}\right) \\
  I_p^{\max} &= I_\mathrm{rem} + s_\mathrm{PQ}(I^{\max} - I_\mathrm{rem}) \\
  I_q^{\max} &= I^{\max} + s_\mathrm{PQ}(I_\mathrm{rem} - I^{\max}) \\
  I_p^\mathrm{net} &= I_p\,\text{linseg}(E_C;\, V_{A0}, V_{A1}, 1) \\
  I_q^\mathrm{net} &= I_q - I_q^\mathrm{extra}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{I}_q + \dfrac{1}{T_g}(I_q^\mathrm{cmd} - I_q) \\
  0 &= -\dot{I}_p + \dfrac{1}{T_g}(I_p^\mathrm{cmd} - I_p) \\
  0 &= -\dot{f}_M + \dfrac{1}{T_f}(f - f_M)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_\mathrm{comp} + \sqrt{V_{cr}^2 + V_{ci}^2} \\
  0 &= -I_\mathrm{rem} + \sqrt{\text{max}\left((I^{\max})^2 - I_\mathrm{pr}^2, 0\right)} \\
  0 &= -I_p^{\lim} + \text{min}\left(\text{max}\left(\dfrac{1}{V_D}\left[k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) + P_\mathrm{drp}\right], 0\right), I_p^{\max}\right) \\
  0 &= -I_q^{\lim} + \text{min}\left(\text{max}\left(\dfrac{1}{V_D}(k_\mathrm{base} Q^\mathrm{ref} + Q_\mathrm{drp}), -I_q^{\max}\right), I_q^{\max}\right) \\
  0 &= -\text{min}(I_q^\mathrm{extra}, V_T^{\max} - E_C) \\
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

Symbol           | Units  | JSON         | Description                                                    | Default
-----------------|--------|--------------|----------------------------------------------------------------|--------
$I_r$            | [p.u.] | `ir`         | Initial real terminal current into the bus on system base      |
$I_i$            | [p.u.] | `ii`         | Initial imaginary terminal current into the bus on system base |
                 | -      | `in_service` | Initial service status                                         | `true`
$P^\mathrm{br}$  | [p.u.] | `pbranch`    | Active power into the bus                                      |
$Q^\mathrm{br}$  | [p.u.] | `qbranch`    | Reactive power into the bus                                    |
$f$              | [p.u.] | `freq`       | Bus frequency, absolute per unit                               | 1.0
$f_\mathrm{ref}$ | [p.u.] | `freqref`    | Frequency reference, absolute per unit                         | 1.0
$P^\mathrm{aux}$ | [p.u.] | `paux`       | Auxiliary power input                                          | 0.0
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
  f_M &\leftarrow f \\
  V_{ci} &\leftarrow V_i + X_c k_\mathrm{base} I_r \\
  V_{cr} &\leftarrow V_r - X_c k_\mathrm{base} I_i \\
  V_\mathrm{comp} &\leftarrow \sqrt{V_{cr}^2 + V_{ci}^2} \\
  I_p &\leftarrow \dfrac{k_\mathrm{base} P^\mathrm{br}}{E_C\,\text{linseg}(E_C;\, V_{A0}, V_{A1}, 1)} \\
  I_q^\mathrm{extra} &\leftarrow 0 \\
  I_q &\leftarrow \dfrac{k_\mathrm{base} Q^\mathrm{br}}{E_C} + I_q^\mathrm{extra} \\
  I_\mathrm{rem} &\leftarrow \sqrt{\text{max}\left((I^{\max})^2 - I_\mathrm{pr}^2, 0\right)} \\
  I_p^{\max} &\leftarrow I_\mathrm{rem} + s_\mathrm{PQ}(I^{\max} - I_\mathrm{rem}) \\
  P_\mathrm{drp} &\leftarrow \dfrac{D_\mathrm{dn}}{\omega_0}\text{min}\left(\omega_0(f_\mathrm{ref} - f_M - f_\mathrm{db}), 0\right) \\
  V_D &\leftarrow \text{max}(E_C, V_T^{\min}) \\
  I_p^{\lim} &\leftarrow \text{min}\left(\text{max}\left(\dfrac{1}{V_D}\left[k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) + P_\mathrm{drp}\right], 0\right), I_p^{\max}\right) \\
  I_q^{\max} &\leftarrow I^{\max} + s_\mathrm{PQ}(I_\mathrm{rem} - I^{\max}) \\
  Q_\mathrm{drp} &\leftarrow \text{clamp}\left(D_\mathrm{qv}\,\text{deadband2}(V_\mathrm{comp};\, V_0, V_1);\, Q^{\min}, Q^{\max}\right) \\
  I_q^{\lim} &\leftarrow \text{min}\left(\text{max}\left(\dfrac{1}{V_D}(k_\mathrm{base} Q^\mathrm{ref} + Q_\mathrm{drp}), -I_q^{\max}\right), I_q^{\max}\right)
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|------------------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | $P^\mathrm{br}$ (system base)
`q`     | [p.u.] | Reactive power into the bus           | $Q^\mathrm{br}$ (system base)
