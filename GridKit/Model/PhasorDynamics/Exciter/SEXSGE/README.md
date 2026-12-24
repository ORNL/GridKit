# SEXSGE

SEXSGE is the SEXS_GE model of PowerWorld, the PSLF form of the simplified
excitation-system model with a lead-lag, a proportional-integral stage, and a
limited exciter lag.

## Notes

- PowerWorld lists the ratio `Ta_Tb`; $T_A$ is that ratio times $T_B$, as in
  SEXS-PTI.
- The proportional-integral stage is not limited and winds up while the exciter
  lag is at a limit.

## Block Diagram

![SEXSGE exciter block diagram](../../../../../docs/Figures/PhasorDynamics/SEXSGE/diagram.png)

Figure 1: SEXSGE exciter model. Figure courtesy of the
[PowerWorld SEXSGE model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20SEXS_GE.htm).

## Model Parameters

Symbol                 | Units  | JSON     | Description                                   | Typical Value | Note
-----------------------|--------|----------|-----------------------------------------------|---------------|-----
$T_A$                  | [s]    | `Ta`     | Lead-lag numerator time constant              | 1.0           |
$T_B$                  | [s]    | `Tb`     | Lead-lag denominator time constant            | 10.0          |
$K$                    | [p.u.] | `K`      | Exciter gain                                  | 100.0         |
$T_E$                  | [s]    | `Te`     | Exciter time constant                         | 0.05          |
$E^{\min}$             | [p.u.] | `Emin`   | Minimum output of the exciter lag             | -5.0          |
$E^{\max}$             | [p.u.] | `Emax`   | Maximum output of the exciter lag             | 6.0           |
$K_C$                  | [p.u.] | `Kc`     | Gain of the proportional-integral stage       | 1.0           |
$T_C$                  | [s]    | `Tc`     | Reset time of the proportional-integral stage | 5.0           |
$E_\mathrm{fd}^{\min}$ | [p.u.] | `Efdmin` | Minimum field voltage                         | -4.5          |
$E_\mathrm{fd}^{\max}$ | [p.u.] | `Efdmax` | Maximum field voltage                         | 5.5           |
$T_R$                  | [s]    | `Tr`     | Voltage transducer time constant              | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_B, T_E, T_R\} \\
  T_A &\ge 0 \\
  K &> 0 \\
  K_C &> 0 \\
  T_C &> 0 \\
  E^{\min} &< E^{\max} \\
  E_\mathrm{fd}^{\min} &< E_\mathrm{fd}^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  s_\mathrm{uel} &= \begin{cases} 1 & \text{signal \texttt{vuel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  s_\mathrm{oel} &= \begin{cases} 1 & \text{signal \texttt{voel} attached} \\ 0 & \text{otherwise} \end{cases}
\end{aligned}
```

## Model Ports

Name   | Port   | Init    | Description
-------|--------|---------|-------------------------------
`bus`  | Bus    | Known   | Terminal bus voltage
`vref` | Input  | Unknown | Voltage-control reference
`vs`   | Input  | Known   | Stabilizer input signal
`vuel` | Input  | Known   | Under-excitation limiter input
`voel` | Input  | Known   | Over-excitation limiter input
`efd`  | Output | Known   | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol           | Units  | Description               | Note
-----------------|--------|---------------------------|------------------
$E_\mathrm{fd}'$ | [p.u.] | Exciter lag output        | State 1 in Fig. 1
$V_C$            | [p.u.] | Filtered terminal voltage | State 2 in Fig. 1
$x_\mathrm{LL}$  | [p.u.] | Lead-lag state            | State 3 in Fig. 1
$x_I$            | [p.u.] | Integral state            | State 4 in Fig. 1

#### Algebraic

Symbol          | Units  | Description   | Note
----------------|--------|---------------|------------------------
$e_V$           | [p.u.] | Voltage error |
$E_\mathrm{fd}$ | [p.u.] | Field voltage | Published through `efd`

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

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_\mathrm{LL} &= \text{leadlag}(e_V, x_\mathrm{LL}; T_A, T_B)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{E}_\mathrm{fd}' + \text{antiwindup}\left(E_\mathrm{fd}', \dfrac{1}{T_E}\left[K(K_C V_\mathrm{LL} + x_I) - E_\mathrm{fd}'\right];\, E^{\min}, E^{\max}\right) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{x}_\mathrm{LL} + \dfrac{1}{T_B}(e_V - x_\mathrm{LL}) \\
  0 &= -\dot{x}_I + \dfrac{K_C}{T_C} V_\mathrm{LL}
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + V_\mathrm{ref} + V_S + s_\mathrm{uel} V_\mathrm{uel} + s_\mathrm{oel} V_\mathrm{oel} - V_C \\
  0 &= -E_\mathrm{fd} + \text{clamp}(E_\mathrm{fd}';\, E_\mathrm{fd}^{\min}, E_\mathrm{fd}^{\max})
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
  V_S &\leftarrow \text{stabilizer input signal or 0} \\
  V_\mathrm{uel} &\leftarrow \text{under-excitation limiter input} \\
  V_\mathrm{oel} &\leftarrow \text{over-excitation limiter input}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  E_\mathrm{fd}' &\leftarrow \text{clamp}^{-1}(E_\mathrm{fd};\, E_\mathrm{fd}^{\min}, E_\mathrm{fd}^{\max}) \\
  x_I &\leftarrow \dfrac{E_\mathrm{fd}'}{K} \\
  e_V &\leftarrow 0 \\
  x_\mathrm{LL} &\leftarrow e_V \\
  V_C &\leftarrow E_C
\end{aligned}
```

Initialization rejects $E_\mathrm{fd}$ or $E_\mathrm{fd}'$ outside its limits.

### Output Initialization

```math
\begin{aligned}
  V_\mathrm{ref} &\leftarrow e_V + V_C - V_S - V_\mathrm{uel} - V_\mathrm{oel}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor | Units  | Description          | Note
--------|--------|----------------------|-----------------
`efd`   | [p.u.] | Field-voltage output | $E_\mathrm{fd}$
`efdp`  | [p.u.] | Exciter lag output   | $E_\mathrm{fd}'$
