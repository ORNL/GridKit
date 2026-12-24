# BPAEF

BPAEF is the BPA type EF excitation-system model of Westinghouse brushless
rotating-alternator exciters with a proportional-integral voltage regulator,
rate feedback of the exciter field current, and a limited field voltage.

## Notes

- `vs` is $V_\mathrm{SO}$ in Fig. 1.
- PowerWorld lists no parameter names for this model. The names follow the
  labels of Fig. 1.
- Fig. 1 does not define $S_E$. It is given by two points, as in the other
  exciters.

## Block Diagram

![BPAEF exciter block diagram](../../../../../docs/Figures/PhasorDynamics/BPAEF/diagram.png)

Figure 1: BPAEF exciter model. Figure courtesy of the
[PowerWorld BPAEF model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20BPA%20EF.htm).

## Model Parameters

Symbol                 | Units    | JSON     | Description                               | Typical Value | Note
-----------------------|----------|----------|-------------------------------------------|---------------|-----
$K_A$                  | [p.u./s] | `Ka`     | Voltage-regulator integral gain           | 20.0          |
$T_A$                  | [s]      | `Ta`     | Voltage-regulator numerator time constant | 1.0           |
$V_R^{\max}$           | [p.u.]   | `Vrmax`  | Maximum voltage-regulator output          | 7.3           |
$V_R^{\min}$           | [p.u.]   | `Vrmin`  | Minimum voltage-regulator output          | -7.3          |
$K_E$                  | [p.u.]   | `Ke`     | Exciter field resistance constant         | 1.0           |
$T_E$                  | [s]      | `Te`     | Exciter time constant                     | 0.8           |
$E_1$                  | [p.u.]   | `E1`     | First saturation voltage point            | 4.18          |
$S_E(E_1)$             | [p.u.]   | `SE1`    | Saturation coefficient at E1              | 0.1           |
$E_2$                  | [p.u.]   | `E2`     | Second saturation voltage point           | 3.14          |
$S_E(E_2)$             | [p.u.]   | `SE2`    | Saturation coefficient at E2              | 0.03          |
$E_\mathrm{fd}^{\max}$ | [p.u.]   | `Efdmax` | Maximum field voltage                     | 5.0           |
$K_F$                  | [p.u.]   | `Kf`     | Rate feedback gain                        | 0.03          |
$T_F$                  | [s]      | `Tf`     | Rate feedback time constant               | 1.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_E, T_F\} \\
  T_A &\ge 0 \\
  K_A &> 0 \\
  V_R^{\min} &< V_R^{\max} \\
  E_\mathrm{fd}^{\max} &> 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

The saturation points are disabled with $S_E(E_1) = S_E(E_2) = 0$ or satisfy

```math
\begin{aligned}
  E_1, E_2 &> 0 \\
  S_E(E_1), S_E(E_2) &\ge 0 \\
  (E_2 - E_1)(S_E(E_2) - S_E(E_1)) &> 0
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
  C &= \sqrt{\dfrac{E_2 S_E(E_2)}{E_1 S_E(E_1)}} \\
  S_A &= \dfrac{C E_1 - E_2}{C - 1} \\
  S_B &= \dfrac{E_1 S_E(E_1)}{(E_1 - S_A)^2}
\end{aligned}
```

A zero saturation value at one point places $S_A$ at that point.

## Model Ports

Name   | Port   | Init    | Description
-------|--------|---------|-------------------------------
`bus`  | Bus    | Known   | Terminal bus voltage
`vref` | Input  | Unknown | Voltage-control reference
`vs`   | Input  | Known   | Stabilizer input signal
`efd`  | Output | Known   | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol           | Units  | Description                      | Note
-----------------|--------|----------------------------------|------------------
$E_\mathrm{fd}'$ | [p.u.] | Exciter field voltage            | State 1 in Fig. 1
$x_R$            | [p.u.] | Voltage-regulator integral state | State 2 in Fig. 1
$x_F$            | [p.u.] | Rate feedback state              | State 3 in Fig. 1

#### Algebraic

Symbol          | Units  | Description                    | Note
----------------|--------|--------------------------------|------------------------
$V_R$           | [p.u.] | Voltage-regulator output       |
$V_\mathrm{FE}$ | [p.u.] | Exciter field-current feedback |
$E_\mathrm{fd}$ | [p.u.] | Field voltage                  | Published through `efd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                           | Note
-----------------|--------|---------------------------------------|-------------------
$V_r$            | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$            | [p.u.] | Terminal voltage, imaginary component | Bus input
$V_\mathrm{ref}$ | [p.u.] | Voltage-control reference             | Signal port `vref`
$V_S$            | [p.u.] | Stabilizer input signal               | Signal port `vs`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`qramp`](../../../../CommonMath.md#quadratic-ramp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_F &= \dfrac{K_F}{T_F}(V_\mathrm{FE} - x_F) \\
  e_V &= V_\mathrm{ref} + V_S - E_C - V_F \\
  u_R &= K_A T_A e_V + x_R
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{E}_\mathrm{fd}' + \dfrac{1}{T_E}(V_R - V_\mathrm{FE}) \\
  0 &= -\dot{x}_R + \text{antiwindup}\left(u_R, K_A e_V;\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_F}(V_\mathrm{FE} - x_F)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_R + \text{clamp}(u_R;\, V_R^{\min}, V_R^{\max}) \\
  0 &= -V_\mathrm{FE} + K_E E_\mathrm{fd}' + S_B\,\text{qramp}(E_\mathrm{fd}' - S_A) \\
  0 &= -E_\mathrm{fd} + \text{clamp}(E_\mathrm{fd}';\, 0, E_\mathrm{fd}^{\max})
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  V_r, V_i &\leftarrow \text{terminal bus voltage} \\
  E_\mathrm{fd} &\leftarrow \text{field voltage} \\
  V_S &\leftarrow \text{stabilizer input signal or 0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  E_\mathrm{fd}' &\leftarrow \text{clamp}^{-1}(E_\mathrm{fd};\, 0, E_\mathrm{fd}^{\max}) \\
  V_\mathrm{FE} &\leftarrow K_E E_\mathrm{fd}' + S_B\,\text{qramp}(E_\mathrm{fd}' - S_A) \\
  V_R &\leftarrow V_\mathrm{FE} \\
  e_V &\leftarrow 0 \\
  x_R &\leftarrow \text{clamp}^{-1}(V_R;\, V_R^{\min}, V_R^{\max}) \\
  x_F &\leftarrow V_\mathrm{FE}
\end{aligned}
```

Initialization rejects $V_R$ or $E_\mathrm{fd}$ outside its limits.

### Output Initialization

```math
\begin{aligned}
  V_\mathrm{ref} &\leftarrow e_V + E_C - V_S
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor | Units  | Description                    | Note
--------|--------|--------------------------------|----------------
`efd`   | [p.u.] | Field-voltage output           | $E_\mathrm{fd}$
`vr`    | [p.u.] | Voltage-regulator output       | $V_R$
`vfe`   | [p.u.] | Exciter field-current feedback | $V_\mathrm{FE}$
