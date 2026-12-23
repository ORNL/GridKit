# EXBBC

EXBBC is a static transformer-fed excitation-system model with a lead-lag
stage, a limited regulator whose transient gain is reduced by a lagged
feedback, and a supplementary signal that enters at one of two points.

## Notes

- The supplementary signal is subtracted from $V_R$ when `Sisig` is 1, as in
  Fig. 1.

## Block Diagram

![EXBBC exciter block diagram](../../../../../docs/Figures/PhasorDynamics/EXBBC/diagram.png)

Figure 1: EXBBC exciter model. Figure courtesy of the
[PowerWorld EXBBC model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20EXBBC.htm).

## Model Parameters

Symbol                 | Units     | JSON     | Description                                     | Typical Value | Note
-----------------------|-----------|----------|-------------------------------------------------|---------------|--------------------------------------
$T_F$                  | [s]       | `Tf`     | Voltage transducer time constant                | 0.02          |
$T_1$                  | [s]       | `T1`     | Regulator denominator time constant             | 10.0          |
$T_2$                  | [s]       | `T2`     | Regulator numerator time constant               | 1.0           |
$T_3$                  | [s]       | `T3`     | Lead-lag numerator time constant                | 0.05          |
$T_4$                  | [s]       | `T4`     | Lead-lag denominator time constant              | 0.02          |
$K$                    | [p.u.]    | `K`      | Steady-state regulator gain                     | 200.0         |
$V_R^{\min}$           | [p.u.]    | `Vrmin`  | Minimum regulator output                        | -5.0          |
$V_R^{\max}$           | [p.u.]    | `Vrmax`  | Maximum regulator output                        | 6.0           |
$E_\mathrm{fd}^{\min}$ | [p.u.]    | `Eefmin` | Minimum field voltage at rated terminal voltage | -4.5          |
$E_\mathrm{fd}^{\max}$ | [p.u.]    | `Eefmax` | Maximum field voltage at rated terminal voltage | 5.5           |
$X_E$                  | [p.u.]    | `Xe`     | Excitation transformer effective reactance      | 0.05          |
$I_\mathrm{sig}$       | [integer] | `Sisig`  | Supplementary signal routing                    | 0             | 0: voltage error, 1: regulator output

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_F, T_1, T_2, T_4\} \\
  T_3, X_E &\ge 0 \\
  I_\mathrm{sig} &\in \{0, 1\} \\
  K &> 0 \\
  V_R^{\min} &< V_R^{\max} \\
  E_\mathrm{fd}^{\min} &< E_\mathrm{fd}^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  s_\mathrm{sig} &= \begin{cases} 1 & I_\mathrm{sig} = 1\\ 0 & \text{otherwise} \end{cases} \\
  K_T &= K \dfrac{T_2}{T_1} \\
  s_\mathrm{uel} &= \begin{cases} 1 & \text{signal \texttt{vuel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  s_\mathrm{oel} &= \begin{cases} 1 & \text{signal \texttt{voel} attached} \\ 0 & \text{otherwise} \end{cases}
\end{aligned}
```

## Model Ports

Name   | Port   | Init    | Description
-------|--------|---------|-------------------------------
`bus`  | Bus    | Known   | Terminal bus voltage
`ifd`  | Input  | Known   | Machine field current
`vref` | Input  | Unknown | Voltage-control reference
`vs`   | Input  | Known   | Stabilizer input signal
`vuel` | Input  | Known   | Under-excitation limiter input
`voel` | Input  | Known   | Over-excitation limiter input
`efd`  | Output | Known   | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description               | Note
----------------|--------|---------------------------|-----
$V_C$           | [p.u.] | Filtered terminal voltage |
$x_\mathrm{LL}$ | [p.u.] | Lead-lag state            |
$x_B$           | [p.u.] | Regulator feedback state  |

#### Algebraic

Symbol          | Units  | Description      | Note
----------------|--------|------------------|------------------------
$e_V$           | [p.u.] | Voltage error    |
$V_R$           | [p.u.] | Regulator output |
$E_\mathrm{fd}$ | [p.u.] | Field voltage    | Published through `efd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                           | Note
-----------------|--------|---------------------------------------|-------------------
$V_r$            | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$            | [p.u.] | Terminal voltage, imaginary component | Bus input
$I_\mathrm{fd}$  | [p.u.] | Machine field current                 | Signal port `ifd`
$V_\mathrm{ref}$ | [p.u.] | Voltage-control reference             | Signal port `vref`
$V_S$            | [p.u.] | Stabilizer input signal               | Signal port `vs`
$V_\mathrm{uel}$ | [p.u.] | Under-excitation limiter input        | Signal port `vuel`
$V_\mathrm{oel}$ | [p.u.] | Over-excitation limiter input         | Signal port `voel`

## Model Equations

Functions: [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_\mathrm{sup} &= V_S + s_\mathrm{uel} V_\mathrm{uel} + s_\mathrm{oel} V_\mathrm{oel} \\
  V_\mathrm{LL} &= \text{leadlag}(e_V, x_\mathrm{LL}; T_3, T_4) \\
  V_\mathrm{FB} &= \dfrac{1}{K}\left(\dfrac{T_1}{T_2} - 1\right) x_B
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_C + \dfrac{1}{T_F}(E_C - V_C) \\
  0 &= -\dot{x}_\mathrm{LL} + \dfrac{1}{T_4}(e_V - x_\mathrm{LL}) \\
  0 &= -\dot{x}_B + \dfrac{1}{T_2}(V_R - x_B)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + V_\mathrm{ref} + (1 - s_\mathrm{sig}) V_\mathrm{sup} - V_C \\
  0 &= -V_R + \text{clamp}\left(K_T(V_\mathrm{LL} + V_\mathrm{FB});\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -E_\mathrm{fd} + \text{clamp}(V_R - s_\mathrm{sig} V_\mathrm{sup};\, E_C E_\mathrm{fd}^{\min}, E_C E_\mathrm{fd}^{\max}) - X_E I_\mathrm{fd}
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
  I_\mathrm{fd} &\leftarrow \text{machine field current or 0} \\
  V_S &\leftarrow \text{stabilizer input signal or 0} \\
  V_\mathrm{uel} &\leftarrow \text{under-excitation limiter input} \\
  V_\mathrm{oel} &\leftarrow \text{over-excitation limiter input}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  V_L &\leftarrow E_\mathrm{fd} + X_E I_\mathrm{fd} \\
  V_R &\leftarrow \text{clamp}^{-1}(V_L;\, E_C E_\mathrm{fd}^{\min}, E_C E_\mathrm{fd}^{\max}) + s_\mathrm{sig} V_\mathrm{sup} \\
  x_B &\leftarrow V_R \\
  e_V &\leftarrow \dfrac{1}{K_T}\,\text{clamp}^{-1}(V_R;\, V_R^{\min}, V_R^{\max}) - V_\mathrm{FB} \\
  x_\mathrm{LL} &\leftarrow e_V \\
  V_C &\leftarrow E_C
\end{aligned}
```

Initialization rejects $V_L$ or $V_R$ outside its limits.

### Output Initialization

```math
\begin{aligned}
  V_\mathrm{ref} &\leftarrow e_V + V_C - (1 - s_\mathrm{sig}) V_\mathrm{sup}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor | Units  | Description          | Note
--------|--------|----------------------|----------------
`efd`   | [p.u.] | Field-voltage output | $E_\mathrm{fd}$
`vr`    | [p.u.] | Regulator output     | $V_R$
