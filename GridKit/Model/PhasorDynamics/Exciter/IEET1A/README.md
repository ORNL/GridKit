# IEET1A

IEET1A is a modified IEEE type 1 excitation-system model without a voltage
transducer lag. The rate feedback is taken from the exciter field current and
the field voltage is limited.

## Notes

- PowerWorld lists no $E_2$; the second saturation point is
  $E_\mathrm{fd}^{\max}$, as in PSS/E.

## Block Diagram

![IEET1A exciter block diagram](../../../../../docs/Figures/PhasorDynamics/IEET1A/diagram.png)

Figure 1: IEET1A exciter model. Figure courtesy of the
[PowerWorld IEET1A model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20IEET1A.htm).

## Model Parameters

Symbol                      | Units  | JSON     | Description                                | Typical Value | Note
----------------------------|--------|----------|--------------------------------------------|---------------|---------------------------------------------------
$K_A$                       | [p.u.] | `Ka`     | Voltage-regulator gain                     | 100.0         |
$T_A$                       | [s]    | `Ta`     | Voltage-regulator time constant            | 0.05          |
$V_R^{\max}$                | [p.u.] | `Vrmax`  | Maximum voltage-regulator output           | 6.6           |
$V_R^{\min}$                | [p.u.] | `Vrmin`  | Minimum voltage-regulator output           | -6.6          |
$K_E$                       | [p.u.] | `Ke`     | Exciter field resistance line slope margin | 1.0           | 0: set at initialization for $V_R = V_R^{\max}/10$
$T_E$                       | [s]    | `Te`     | Exciter time constant                      | 0.8           |
$K_F$                       | [p.u.] | `Kf`     | Rate feedback gain                         | 0.05          |
$T_F$                       | [s]    | `Tf`     | Rate feedback time constant                | 1.0           |
$E_\mathrm{fd}^{\min}$      | [p.u.] | `Efdmin` | Minimum field voltage                      | 0.0           |
$E_1$                       | [p.u.] | `E1`     | First saturation voltage point             | 3.15          |
$S_E(E_1)$                  | [p.u.] | `SE1`    | Saturation coefficient at E1               | 0.05          |
$E_\mathrm{fd}^{\max}$      | [p.u.] | `Efdmax` | Maximum field voltage                      | 4.2           |
$S_E(E_\mathrm{fd}^{\max})$ | [p.u.] | `SE2`    | Saturation coefficient at Efdmax           | 0.3           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_A, T_E, T_F\} \\
  K_A &> 0 \\
  V_R^{\min} &< V_R^{\max} \\
  E_\mathrm{fd}^{\min} &< E_\mathrm{fd}^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

The saturation points are disabled with $S_E(E_1) = S_E(E_\mathrm{fd}^{\max}) = 0$ or satisfy

```math
\begin{aligned}
  E_1, E_\mathrm{fd}^{\max} &> 0 \\
  S_E(E_1), S_E(E_\mathrm{fd}^{\max}) &\ge 0 \\
  (E_\mathrm{fd}^{\max} - E_1)(S_E(E_\mathrm{fd}^{\max}) - S_E(E_1)) &> 0
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
  s_\mathrm{uel} &= \begin{cases} 1 & \text{signal \texttt{vuel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  s_\mathrm{oel} &= \begin{cases} 1 & \text{signal \texttt{voel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  C &= \sqrt{\dfrac{E_\mathrm{fd}^{\max} S_E(E_\mathrm{fd}^{\max})}{E_1 S_E(E_1)}} \\
  S_A &= \dfrac{C E_1 - E_\mathrm{fd}^{\max}}{C - 1} \\
  S_B &= \dfrac{E_1 S_E(E_1)}{(E_1 - S_A)^2}
\end{aligned}
```

A zero saturation value at one point places $S_A$ at that point.

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|-------------------------------
`bus`  | Bus    | Known | Terminal bus voltage
`vref` | Input  | Known | Voltage-control reference
`vs`   | Input  | Known | Stabilizer input signal
`vuel` | Input  | Known | Under-excitation limiter input
`voel` | Input  | Known | Over-excitation limiter input
`efd`  | Output | Known | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol           | Units  | Description              | Note
-----------------|--------|--------------------------|------------------
$E_\mathrm{fd}'$ | [p.u.] | Exciter field voltage    | State 1 in Fig. 1
$V_R$            | [p.u.] | Voltage-regulator output | State 2 in Fig. 1
$x_F$            | [p.u.] | Rate feedback state      | State 3 in Fig. 1

#### Algebraic

Symbol          | Units  | Description                    | Note
----------------|--------|--------------------------------|------------------------
$e_V$           | [p.u.] | Voltage error                  |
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
$V_\mathrm{uel}$ | [p.u.] | Under-excitation limiter input        | Signal port `vuel`
$V_\mathrm{oel}$ | [p.u.] | Over-excitation limiter input         | Signal port `voel`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`qramp`](../../../../CommonMath.md#quadratic-ramp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_F &= \dfrac{K_F}{T_F}(V_\mathrm{FE} - x_F)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{E}_\mathrm{fd}' + \dfrac{1}{T_E}(V_R - V_\mathrm{FE}) \\
  0 &= -\dot{V}_R + \text{antiwindup}\left(V_R, \dfrac{1}{T_A}\left[K_A e_V - V_R\right];\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_F}(V_\mathrm{FE} - x_F)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + V_\mathrm{ref} + V_S + s_\mathrm{uel} V_\mathrm{uel} + s_\mathrm{oel} V_\mathrm{oel} - E_C - V_F \\
  0 &= -V_\mathrm{FE} + K_E^\mathrm{eff} E_\mathrm{fd}' + S_B\,\text{qramp}(E_\mathrm{fd}' - S_A) \\
  0 &= -E_\mathrm{fd} + \text{clamp}(E_\mathrm{fd}';\, E_\mathrm{fd}^{\min}, E_\mathrm{fd}^{\max})
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol           | Units  | JSON   | Description                    | Default
-----------------|--------|--------|--------------------------------|--------
$E_\mathrm{fd}$  | [p.u.] | `efd`  | Field-voltage output           |
$V_S$            | [p.u.] | `vs`   | Stabilizer input signal        | 0.0
$V_\mathrm{uel}$ | [p.u.] | `vuel` | Under-excitation limiter input | 0.0
$V_\mathrm{oel}$ | [p.u.] | `voel` | Over-excitation limiter input  | 0.0
$V_\mathrm{ref}$ | [p.u.] | `vref` | Voltage-control reference      | 0.0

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
  E_\mathrm{fd}' &\leftarrow E_\mathrm{fd} \\
  s_E &\leftarrow S_B\,\text{qramp}(E_\mathrm{fd}' - S_A) \\
  K_E^\mathrm{eff} &\leftarrow \begin{cases} K_E & K_E \ne 0 \\ \dfrac{1}{E_\mathrm{fd}'}\left(\dfrac{V_R^{\max}}{10} - s_E\right) & K_E = 0 \end{cases} \\
  V_\mathrm{FE} &\leftarrow K_E^\mathrm{eff} E_\mathrm{fd}' + S_B\,\text{qramp}(E_\mathrm{fd}' - S_A) \\
  x_F &\leftarrow V_\mathrm{FE} \\
  V_F &\leftarrow 0 \\
  e_V &\leftarrow V_\mathrm{ref} + V_S + s_\mathrm{uel} V_\mathrm{uel} + s_\mathrm{oel} V_\mathrm{oel} - E_C - V_F \\
  V_R &\leftarrow \min\left(\max\left(K_A e_V, V_R^{\min}\right), V_R^{\max}\right)
\end{aligned}
```

A limited state starts within its limits.

## Monitors

Monitor | Units  | Description                    | Note
--------|--------|--------------------------------|----------------
`efd`   | [p.u.] | Field-voltage output           | $E_\mathrm{fd}$
`vr`    | [p.u.] | Voltage-regulator output       | $V_R$
`vfe`   | [p.u.] | Exciter field-current feedback | $V_\mathrm{FE}$
