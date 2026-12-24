# CSVGN3

CSVGN3 is a static shunt compensator with a fixed capacitor and a
thyristor-controlled reactor that regulates its terminal voltage. A voltage
override sets the reactor to its limits at a large voltage error.

## Notes

- The device injects reactive current only. A positive susceptance supplies
  reactive power to the bus.
- The auxiliary signal `vs` is subtracted from the voltage, as in Fig. 1: a
  positive `vs` increases the susceptance.
- $V^{\min}$ and $V^{\max}$ limit the output of the regulator and not its
  states.
- The regulated voltage is the terminal voltage. The model CSVGN4, which
  differs only in the regulated bus, is this model.
- The switch of the voltage override acts on the susceptance through a 1 ms
  lag.

## Block Diagram

![CSVGN3 converter block diagram](../../../../../docs/Figures/PhasorDynamics/CSVGN3/diagram.png)

Figure 1: CSVGN3 converter model. Figure courtesy of the
[PowerWorld CSVGN3 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Machine%20Model%20CSVGN3.htm).

## Model Parameters

Symbol            | Units  | JSON    | Description                 | Typical Value | Note
------------------|--------|---------|-----------------------------|---------------|-----
$S^\mathrm{base}$ | [MVA]  | `mva`   | Component power base        | 100.0         |
$K$               | [p.u.] | `K`     | Regulator gain              | 100.0         |
$T_1$             | [s]    | `T1`    | First lead time constant    | 0.0           |
$T_2$             | [s]    | `T2`    | Second lead time constant   | 0.0           |
$T_3$             | [s]    | `T3`    | First lag time constant     | 3.0           |
$T_4$             | [s]    | `T4`    | Second lag time constant    | 0.02          |
$T_5$             | [s]    | `T5`    | Thyristor lag time constant | 0.03          |
$R^{\min}$        | [Mvar] | `Rmin`  | Minimum reactor output      | 0.0           |
$V^{\max}$        | [p.u.] | `Vmax`  | Maximum regulator output    | 1.0           |
$V^{\min}$        | [p.u.] | `Vmin`  | Minimum regulator output    | 0.0           |
$C^\mathrm{base}$ | [Mvar] | `CBase` | Capacitor size              | 50.0          |
$V_\mathrm{ov}$   | [p.u.] | `Vov`   | Override voltage            | 0.2           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_3, T_4, T_5\} \\
  S^\mathrm{base} &> 0 \\
  T_1, T_2, C^\mathrm{base} &\ge 0 \\
  K &> 0 \\
  V^{\min} &< V^{\max} \\
  R^{\min} &< S^\mathrm{base} \\
  V_\mathrm{ov} &> 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  B_C &= \dfrac{C^\mathrm{base}}{S^\mathrm{base}} \\
  r^{\min} &= \dfrac{R^{\min}}{S^\mathrm{base}}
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

Symbol | Units  | Description            | Note
-------|--------|------------------------|----------------------------------
$x_1$  | [p.u.] | First regulator state  | State 1 in Fig. 1 scaled by $K$
$x_2$  | [p.u.] | Second regulator state | State 2 in Fig. 1 scaled by $K$
$x_3$  | [p.u.] | Thyristor state        | State 3 in Fig. 1; component base
$B$    | [p.u.] | Susceptance            | Component base

#### Algebraic

Symbol          | Units  | Description                           | Note
----------------|--------|---------------------------------------|-----------------------------------------
$e_V$           | [p.u.] | Voltage error                         |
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

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`below`](../../../../CommonMath.md#below), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  y_1 &= \text{leadlag}(K e_V, x_1; T_1, T_3) \\
  y_2 &= \text{clamp}(\text{leadlag}(y_1, x_2; T_2, T_4);\, V^{\min}, V^{\max}) \\
  s^{\max} &= \text{above}(e_V;\, V_\mathrm{ov}) \\
  s^{\min} &= \text{below}(e_V;\, -V_\mathrm{ov}) \\
  x_R &= x_3 + s^{\max}(1 - x_3) + s^{\min}(r^{\min} - x_3)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_1 + \dfrac{1}{T_3}(K e_V - x_1) \\
  0 &= -\dot{x}_2 + \dfrac{1}{T_4}(y_1 - x_2) \\
  0 &= -\dot{x}_3 + \text{antiwindup}\left(x_3, \dfrac{1}{T_5}(y_2 - x_3);\, r^{\min}, 1\right) \\
  0 &= -\dot{B} + \dfrac{1}{\epsilon_T}(B_C - x_R - B)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + E_C - V_\mathrm{ref} - V_S \\
  0 &= -k_\mathrm{base} I_r + V_i B \\
  0 &= -k_\mathrm{base} I_i - V_r B \\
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
  e_V &\leftarrow E_C - V_\mathrm{ref} - V_S \\
  s^{\max} &\leftarrow \text{above}(e_V;\, V_\mathrm{ov}) \\
  s^{\min} &\leftarrow \text{below}(e_V;\, -V_\mathrm{ov}) \\
  x_1 &\leftarrow K e_V \\
  y_1 &\leftarrow x_1 \\
  x_2 &\leftarrow y_1 \\
  y_2 &\leftarrow \text{clamp}(x_2;\, V^{\min}, V^{\max}) \\
  x_3 &\leftarrow \min\left(\max\left(y_2, r^{\min}\right), 1\right) \\
  x_R &\leftarrow x_3 + s^{\max}(1 - x_3) + s^{\min}(r^{\min} - x_3) \\
  B &\leftarrow B_C - x_R
\end{aligned}
```

A limited state starts within its limits.

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|------------------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | System base
`q`     | [p.u.] | Reactive power into the bus           | $Q^\mathrm{br}$ (system base)
`b`     | [p.u.] | Susceptance                           | $B$ (component base)
