# CBEST

CBEST is the EPRI battery energy storage model. It follows an active-power
order, regulates the terminal voltage with the remaining current, and
integrates the energy taken from and stored in the battery.

## Notes

- The active-power reference `pref` is $P_\mathrm{init}$ in Fig. 1.
- The auxiliary signal `vs` is added to the reference, as in Fig. 1.
- Active power has priority. The reactive-current limit moves with the active
  current and acts on the regulator state through a 1 ms lag.
- The energy states start at zero and do not limit the power. They are not at
  rest with a nonzero active power.

## Block Diagram

![CBEST converter block diagram](../../../../../docs/Figures/PhasorDynamics/CBEST/diagram.png)

Figure 1: CBEST converter model. Figure courtesy of the
[PowerWorld CBEST model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Machine%20Model%20CBEST.htm).

## Model Parameters

Symbol                 | Units    | JSON       | Description               | Typical Value | Note
-----------------------|----------|------------|---------------------------|---------------|-----------
$S^\mathrm{base}$      | [MVA]    | `mva`      | Component power base      | 100.0         |
$P^{\max}$             | [p.u.]   | `Pmax`     | Maximum active power      | 1.0           |
$\eta_\mathrm{out}$    | [-]      | `OutEff`   | Output efficiency         | 1.1           | At least 1
$\eta_\mathrm{in}$     | [-]      | `InEff`    | Input efficiency          | 0.9           | At most 1
$I_\mathrm{ac}^{\max}$ | [p.u.]   | `Iacmaxpu` | Maximum current           | 1.2           |
$K_\mathrm{AVR}$       | [p.u./s] | `Kavr`     | Regulator gain            | 25.0          |
$T_1$                  | [s]      | `T1`       | First lead time constant  | 0.1           |
$T_2$                  | [s]      | `T2`       | Second lead time constant | 0.1           |
$T_3$                  | [s]      | `T3`       | First lag time constant   | 0.1           |
$T_4$                  | [s]      | `T4`       | Second lag time constant  | 0.1           |
$V^{\max}$             | [p.u.]   | `Vmax`     | Maximum lead-lag output   | 0.2           |
$V^{\min}$             | [p.u.]   | `Vmin`     | Minimum lead-lag output   | -0.2          |
$D$                    | [p.u.]   | `Droop`    | Current droop             | 0.03          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_3, T_4\} \\
  S^\mathrm{base} &> 0 \\
  T_1, T_2, D &\ge 0 \\
  P^{\max} &> 0 \\
  \eta_\mathrm{out} &\ge 1 \\
  0 &\le \eta_\mathrm{in} \le 1 \\
  I_\mathrm{ac}^{\max} &> 0 \\
  K_\mathrm{AVR} &> 0 \\
  V^{\min} &< 0 < V^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}}
\end{aligned}
```

## Model Ports

Name      | Port   | Init  | Description
----------|--------|-------|--------------------------------------
`bus`     | Bus    | Known | Terminal bus voltage
`pref`    | Input  | Known | Active-power reference
`paux`    | Input  | Known | Auxiliary power input
`vref`    | Input  | Known | Voltage-control reference
`vs`      | Input  | Known | Auxiliary voltage signal
`ir`      | Output | Known | Terminal current, real component
`ii`      | Output | Known | Terminal current, imaginary component
`pbranch` | Output | Known | Active power into the bus
`qbranch` | Output | Known | Reactive power into the bus

## Model Variables

### Internal Variables

#### Differential

Symbol           | Units    | Description                                    | Note
-----------------|----------|------------------------------------------------|---------------------------------------------------------
$x_1$            | [p.u.]   | First lead-lag state                           | State 1 in Fig. 1
$x_2$            | [p.u.]   | Second lead-lag state                          | State 2 in Fig. 1
$I_q$            | [p.u.]   | Reactive current                               | State 3 in Fig. 1; component base; positive into the bus
$E_\mathrm{out}$ | [p.u. s] | Energy taken from the battery during discharge | State 4 in Fig. 1; system base
$E_\mathrm{in}$  | [p.u. s] | Energy stored in the battery during charge     | State 5 in Fig. 1; system base; not positive

#### Algebraic

Symbol          | Units  | Description                           | Note
----------------|--------|---------------------------------------|-----------------------------------------
$P_\mathrm{ac}$ | [p.u.] | Limited active power                  | Component base
$I_q^{\max}$    | [p.u.] | Reactive-current limit                | Component base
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
$P^\mathrm{ref}$ | [p.u.] | Active-power reference                | Signal port `pref`; system base
$P^\mathrm{aux}$ | [p.u.] | Auxiliary power input                 | Signal port `paux`; system base
$V_\mathrm{ref}$ | [p.u.] | Voltage-control reference             | Signal port `vref`
$V_S$            | [p.u.] | Auxiliary voltage signal              | Signal port `vs`

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`below`](../../../../CommonMath.md#below), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  P^{\lim} &= I_\mathrm{ac}^{\max} E_C \\
  I_p &= \dfrac{P_\mathrm{ac}}{E_C} \\
  I_p' &= \text{clamp}(I_p;\, -I_\mathrm{ac}^{\max}, I_\mathrm{ac}^{\max}) \\
  e_V &= V_\mathrm{ref} - E_C + V_S - D I_q \\
  y_1 &= \text{leadlag}(e_V, x_1; T_1, T_3) \\
  y_2 &= \text{clamp}(\text{leadlag}(y_1, x_2; T_2, T_4);\, V^{\min}, V^{\max}) \\
  r^{\max} &= \dfrac{1}{\epsilon_T}(I_q^{\max} - I_q) \\
  r^{\min} &= \dfrac{1}{\epsilon_T}(-I_q^{\max} - I_q)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_1 + \dfrac{1}{T_3}(e_V - x_1) \\
  0 &= -\dot{x}_2 + \dfrac{1}{T_4}(y_1 - x_2) \\
  0 &= -\dot{I}_q + \text{min}(\text{max}(K_\mathrm{AVR} y_2, r^{\min}), r^{\max}) \\
  0 &= -\dot{E}_\mathrm{out} + \eta_\mathrm{out} P^\mathrm{br}\,\text{above}(P^\mathrm{br};\, 0) \\
  0 &= -\dot{E}_\mathrm{in} + \eta_\mathrm{in} P^\mathrm{br}\,\text{below}(P^\mathrm{br};\, 0)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -P_\mathrm{ac} + \text{min}\left(\text{max}\left(\text{clamp}(k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux});\, -P^{\max}, P^{\max}), -P^{\lim}\right), P^{\lim}\right) \\
  0 &= -I_q^{\max} + \sqrt{\text{max}\left((I_\mathrm{ac}^{\max})^2 - (I_p')^2, 0\right)} \\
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
$P^\mathrm{aux}$ | [p.u.] | `paux`       | Auxiliary power input                                          | 0.0
$V_S$            | [p.u.] | `vs`         | Auxiliary voltage signal                                       | 0.0
$P^\mathrm{ref}$ | [p.u.] | `pref`       | Active-power reference                                         | 0.0
$V_\mathrm{ref}$ | [p.u.] | `vref`       | Voltage-control reference                                      | 0.0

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
  P^{\lim} &\leftarrow I_\mathrm{ac}^{\max} E_C \\
  P_\mathrm{ac} &\leftarrow \text{min}\left(\text{max}\left(\text{clamp}(k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux});\, -P^{\max}, P^{\max}), -P^{\lim}\right), P^{\lim}\right) \\
  I_p &\leftarrow \dfrac{P_\mathrm{ac}}{E_C} \\
  I_p' &\leftarrow \text{clamp}(I_p;\, -I_\mathrm{ac}^{\max}, I_\mathrm{ac}^{\max}) \\
  I_q^{\max} &\leftarrow \sqrt{\text{max}\left((I_\mathrm{ac}^{\max})^2 - (I_p')^2, 0\right)} \\
  I_q &\leftarrow \dfrac{k_\mathrm{base} Q^\mathrm{br}}{E_C} \\
  e_V &\leftarrow V_\mathrm{ref} - E_C + V_S - D I_q \\
  x_1 &\leftarrow e_V \\
  y_1 &\leftarrow x_1 \\
  x_2 &\leftarrow y_1 \\
  E_\mathrm{out} &\leftarrow 0 \\
  E_\mathrm{in} &\leftarrow 0
\end{aligned}
```

## Monitors

Monitor | Units    | Description                           | Note
--------|----------|---------------------------------------|------------------------------
`ir`    | [p.u.]   | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.]   | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.]   | Active power into the bus             | $P^\mathrm{br}$ (system base)
`q`     | [p.u.]   | Reactive power into the bus           | $Q^\mathrm{br}$ (system base)
`e`     | [p.u. s] | Net energy taken from the battery     | System base
