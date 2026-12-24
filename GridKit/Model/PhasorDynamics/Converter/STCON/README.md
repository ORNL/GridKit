# STCON

STCON is a static synchronous condenser (STATCOM) that regulates its terminal
voltage with an inverter voltage behind a reactance. Two limiter states move
the limits of the inverter voltage when the current exceeds its limit.

## Notes

- The device injects reactive current only. A positive $I_q$ supplies reactive
  power to the bus.
- The regulated voltage $V_\mathrm{ctr}$ is the terminal voltage. `vs` is
  $V_\mathrm{sig}$ in Fig. 1, and `qref` replaces `Qset`: it acts only with a
  positive `Kqi`.
- The proportional and integral paths are added; Fig. 1 marks their junction as
  a product.
- With inductive output and a current above `Imax` the lower limit rises. Fig.
  1 draws the current error with the sign of the capacitive case, which would
  lower it.
- The limits do not move while the current is between `Imax` - `Imxeps` and
  `Imax`, and while the voltage is below `vthresh` with the current below
  `Imax`.
- `Ta` and `Tb` (unused in PowerWorld) and the solution parameter `Accel` are
  not parameters.

## Block Diagram

![STCON converter block diagram](../../../../../docs/Figures/PhasorDynamics/STCON/diagram.png)

Figure 1: STCON converter model. Figure courtesy of the
[PowerWorld STCON model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Machine%20Model%20STCON.htm).

## Model Parameters

Symbol            | Units    | JSON      | Description                                                      | Typical Value | Note
------------------|----------|-----------|------------------------------------------------------------------|---------------|-----
$S^\mathrm{base}$ | [MVA]    | `mva`     | Component power base                                             | 100.0         |
$R$               | [p.u.]   | `R`       | Current droop                                                    | 0.02          |
$T_f$             | [s]      | `Tf`      | Voltage and current transducer time constant                     | 0.01          |
$K_P$             | [p.u.]   | `Kp`      | Proportional gain                                                | 0.0           |
$K_I$             | [p.u./s] | `Ki`      | Integral gain                                                    | 10.0          |
$X_t$             | [p.u.]   | `Xt`      | Internal (transformer) reactance                                 | 0.1           |
$V^{\min}$        | [p.u.]   | `Vmin`    | Minimum inverter voltage                                         | 0.8           |
$V^{\max}$        | [p.u.]   | `Vmax`    | Maximum inverter voltage                                         | 1.2           |
$K_\mathrm{IL}$   | [1/s]    | `Kil`     | Current limiter gain                                             | 10.0          |
$I^{\max}$        | [p.u.]   | `Imax`    | Current limit                                                    | 1.0           |
$K_\mathrm{QI}$   | [p.u./s] | `Kqi`     | Reactive-power control gain                                      | 0.0           |
$\Delta I$        | [p.u.]   | `Imxeps`  | Current margin for the release of the limiter                    | 0.05          |
$V_\mathrm{th}$   | [p.u.]   | `vthresh` | Voltage above which the inverter limits return to their settings | 0.5           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_f\} \\
  S^\mathrm{base} &> 0 \\
  R, K_P, K_\mathrm{QI}, \Delta I &\ge 0 \\
  K_I &> 0 \\
  K_\mathrm{IL} &> 0 \\
  X_t &> 0 \\
  V^{\min} &< V^{\max} \\
  I^{\max} &> \Delta I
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
`qref`    | Input  | Known | Reactive-power reference
`ir`      | Output | Known | Terminal current, real component
`ii`      | Output | Known | Terminal current, imaginary component
`qbranch` | Output | Known | Reactive power into the bus

## Model Variables

### Internal Variables

#### Differential

Symbol     | Units  | Description                         | Note
-----------|--------|-------------------------------------|----------------------------------
$x_1$      | [p.u.] | Voltage transducer state            | State 1 in Fig. 1
$x_2$      | [p.u.] | Voltage regulator integrator        | State 2 in Fig. 1
$U^{\max}$ | [p.u.] | Upper limit of the inverter voltage | State 3 in Fig. 1
$U^{\min}$ | [p.u.] | Lower limit of the inverter voltage | State 4 in Fig. 1
$I_s$      | [p.u.] | Filtered current magnitude          | State 5 in Fig. 1; component base
$x_6$      | [p.u.] | Reactive-power control integrator   | State 6 in Fig. 1

#### Algebraic

Symbol           | Units  | Description                           | Note
-----------------|--------|---------------------------------------|--------------------------------------------
$V_\mathrm{int}$ | [p.u.] | Inverter voltage                      |
$I_q$            | [p.u.] | Reactive current                      | $i_\mathrm{term}$ in Fig. 1; component base
$I_r$            | [p.u.] | Terminal current, real component      | System base; published through `ir`
$I_i$            | [p.u.] | Terminal current, imaginary component | System base; published through `ii`
$Q^\mathrm{br}$  | [p.u.] | Reactive power into the bus           | System base; published through `qbranch`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                           | Note
-----------------|--------|---------------------------------------|--------------------------------
$V_r$            | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$            | [p.u.] | Terminal voltage, imaginary component | Bus input
$V_\mathrm{ref}$ | [p.u.] | Voltage-control reference             | Signal port `vref`
$V_S$            | [p.u.] | Auxiliary voltage signal              | Signal port `vs`
$Q^\mathrm{ref}$ | [p.u.] | Reactive-power reference              | Signal port `qref`; system base

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`below`](../../../../CommonMath.md#below), [`clamp`](../../../../CommonMath.md#clamp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  e_V &= V_\mathrm{ref} + V_S + x_6 - x_1 \\
  s_C &= \text{above}(I_q;\, 0) \\
  r_I &= K_\mathrm{IL}\,\text{above}(I_s;\, I^{\max})(I_s - I^{\max}) \\
  k_R &= K_\mathrm{IL}\,\text{below}(I_s;\, I^{\max} - \Delta I)\,\text{above}(E_C;\, V_\mathrm{th})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_1 + \dfrac{1}{T_f}(E_C + R I_q - x_1) \\
  0 &= -\dot{x}_2 + \text{antiwindup}(x_2, K_I e_V;\, V^{\min}, V^{\max}) \\
  0 &= -\dot{U}^{\max} + s_C\left[k_R(V^{\max} - U^{\max}) - r_I\right] + (1 - s_C)K_\mathrm{IL}(V^{\max} - U^{\max}) \\
  0 &= -\dot{U}^{\min} + (1 - s_C)\left[k_R(V^{\min} - U^{\min}) + r_I\right] + s_C K_\mathrm{IL}(V^{\min} - U^{\min}) \\
  0 &= -\dot{I}_s + \dfrac{1}{T_f}(|I_q| - I_s) \\
  0 &= -\dot{x}_6 + K_\mathrm{QI} k_\mathrm{base}(Q^\mathrm{ref} - Q^\mathrm{br})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_\mathrm{int} + \text{clamp}(K_P e_V + x_2;\, U^{\min}, U^{\max}) \\
  0 &= -I_q + \dfrac{1}{X_t}(V_\mathrm{int} - E_C) \\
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
  U^{\max} &\leftarrow V^{\max} \\
  U^{\min} &\leftarrow V^{\min} \\
  I_q &\leftarrow \dfrac{k_\mathrm{base} Q^\mathrm{br}}{E_C} \\
  I_s &\leftarrow |I_q| \\
  x_1 &\leftarrow E_C + R I_q \\
  V_\mathrm{int} &\leftarrow E_C + X_t I_q \\
  x_2 &\leftarrow V_\mathrm{int} \\
  x_6 &\leftarrow 0
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|------------------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | System base
`q`     | [p.u.] | Reactive power into the bus           | $Q^\mathrm{br}$ (system base)
`vint`  | [p.u.] | Inverter voltage                      | $V_\mathrm{int}$
`iq`    | [p.u.] | Reactive current                      | $I_q$ (component base)
