# CSTATT

CSTATT is a static condenser (STATCOM) that regulates its terminal voltage with
an internal voltage behind a reactance and voltage-dependent current limits.

## Notes

- The device injects reactive current only. A positive $I_q$ supplies reactive
  power to the bus.
- The auxiliary signal `vs` is subtracted from the reference, as in Fig. 1.
- Limits that move with the terminal voltage act on the current at once and on
  the internal voltage state through a 1 ms lag.

## Block Diagram

![CSTATT converter block diagram](../../../../../docs/Figures/PhasorDynamics/CSTATT/diagram.png)

Figure 1: CSTATT converter model. Figure courtesy of the
[PowerWorld CSTATT model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Machine%20Model%20CSTATT.htm).

## Model Parameters

Symbol            | Units    | JSON      | Description                                     | Typical Value | Note
------------------|----------|-----------|-------------------------------------------------|---------------|-----
$S^\mathrm{base}$ | [MVA]    | `mva`     | Component power base                            | 100.0         |
$T_1$             | [s]      | `T1`      | First lead time constant                        | 0.1           |
$T_2$             | [s]      | `T2`      | Second lead time constant                       | 0.1           |
$T_3$             | [s]      | `T3`      | First lag time constant                         | 0.1           |
$T_4$             | [s]      | `T4`      | Second lag time constant                        | 0.1           |
$K$               | [p.u./s] | `K`       | Integrator gain                                 | 25.0          |
$D$               | [p.u.]   | `DROOP`   | Current droop                                   | 0.03          |
$V^{\max}$        | [p.u.]   | `Vmax`    | Maximum lead-lag output                         | 999.0         |
$V^{\min}$        | [p.u.]   | `Vmin`    | Minimum lead-lag output                         | -999.0        |
$I_C^{\max}$      | [p.u.]   | `ICMAX`   | Maximum capacitive current                      | 1.25          |
$I_L^{\max}$      | [p.u.]   | `ILMAX`   | Maximum inductive current                       | 1.25          |
$V_\mathrm{cut}$  | [p.u.]   | `VCutOff` | Voltage below which the current limits decrease | 0.2           |
$E^{\lim}$        | [p.u.]   | `Elimit`  | Maximum internal voltage                        | 1.2           |
$X_t$             | [p.u.]   | `Xt`      | Internal (transformer) reactance                | 0.1           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_3, T_4\} \\
  S^\mathrm{base} &> 0 \\
  T_1, T_2, D &\ge 0 \\
  K &> 0 \\
  V^{\min} &< 0 < V^{\max} \\
  I_C^{\max}, I_L^{\max} &> 0 \\
  V_\mathrm{cut} &> 0 \\
  X_t &> 0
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
`vref`    | Input  | Known | Voltage-control reference
`vs`      | Input  | Known | Auxiliary voltage signal
`ir`      | Output | Known | Terminal current, real component
`ii`      | Output | Known | Terminal current, imaginary component
`qbranch` | Output | Known | Reactive power into the bus

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description           | Note
-------|--------|-----------------------|------------------
$x_1$  | [p.u.] | First lead-lag state  | State 1 in Fig. 1
$x_2$  | [p.u.] | Second lead-lag state | State 2 in Fig. 1
$E$    | [p.u.] | Internal voltage      | State 3 in Fig. 1

#### Algebraic

Symbol          | Units  | Description                           | Note
----------------|--------|---------------------------------------|-----------------------------------------
$I_q$           | [p.u.] | Limited reactive current              | Component base
$I_r$           | [p.u.] | Terminal current, real component      | System base; published through `ir`
$I_i$           | [p.u.] | Terminal current, imaginary component | System base; published through `ii`
$Q^\mathrm{br}$ | [p.u.] | Reactive power into the bus           | System base; published through `qbranch`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                           | Note
-----------------|--------|---------------------------------------|-------------------
$V_r$            | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$            | [p.u.] | Terminal voltage, imaginary component | Bus input
$V_\mathrm{ref}$ | [p.u.] | Voltage-control reference             | Signal port `vref`
$V_S$            | [p.u.] | Auxiliary voltage signal              | Signal port `vs`

## Model Equations

Functions: [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  k_V &= \text{min}\left(\dfrac{E_C}{V_\mathrm{cut}}, 1\right) \\
  I^{\max} &= \text{min}\left(k_V I_C^{\max}, \dfrac{1}{X_t}(E^{\lim} - E_C)\right) \\
  I^{\min} &= -k_V I_L^{\max} \\
  e_V &= V_\mathrm{ref} - E_C - V_S - D I_q \\
  y_1 &= \text{leadlag}(e_V, x_1; T_1, T_3) \\
  y_2 &= \text{clamp}(\text{leadlag}(y_1, x_2; T_2, T_4);\, V^{\min}, V^{\max}) \\
  r^{\max} &= \dfrac{1}{\epsilon_T}(E_C + X_t I^{\max} - E) \\
  r^{\min} &= \dfrac{1}{\epsilon_T}(E_C + X_t I^{\min} - E)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_1 + \dfrac{1}{T_3}(e_V - x_1) \\
  0 &= -\dot{x}_2 + \dfrac{1}{T_4}(y_1 - x_2) \\
  0 &= -\dot{E} + \text{min}(\text{max}(K y_2, r^{\min}), r^{\max})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -I_q + \text{min}\left(\text{max}\left(\dfrac{1}{X_t}(E - E_C), I^{\min}\right), I^{\max}\right) \\
  0 &= -k_\mathrm{base} E_C I_r + V_i I_q \\
  0 &= -k_\mathrm{base} E_C I_i - V_r I_q \\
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
$Q^\mathrm{br}$  | [p.u.] | `qbranch`    | Reactive power into the bus                                    |
$V_S$            | [p.u.] | `vs`         | Auxiliary voltage signal                                       | 0.0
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
  I_q &\leftarrow \dfrac{k_\mathrm{base} Q^\mathrm{br}}{E_C} \\
  e_V &\leftarrow V_\mathrm{ref} - E_C - V_S - D I_q \\
  x_1 &\leftarrow e_V \\
  y_1 &\leftarrow x_1 \\
  x_2 &\leftarrow y_1 \\
  E &\leftarrow E_C + X_t I_q
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|------------------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | System base
`q`     | [p.u.] | Reactive power into the bus           | $Q^\mathrm{br}$ (system base)
`e`     | [p.u.] | Internal voltage                      | $E$
