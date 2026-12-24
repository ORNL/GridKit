# CELIN

CELIN is the ELIN excitation-system model. A voltage regulator with
proportional, integral, and derivative paths sets the reference of a
field-current regulator, which acts together with a minimum and a maximum
field-current limiter on the exciter supply voltage.

## Notes

- PowerWorld does not define the stabilizer block $F(s)$ of Fig. 1. The
  stabilizer is not modeled: `K2` and `K12` must be 0, `T1` to `T6`, `p_PSS`,
  and `A_PSS` are left out, and $V_S$ takes the place of the output of $F(s)$
  ahead of the limit $V_\mathrm{ss}^{\lim}$.
- `Upmax`, `Upmin`, and `Alpha` are `Up+`, `Up-`, and `alpha` of PowerWorld.
  `Spare` is left out.
- The exciter state $E$ and the saturation points are normalized by
  $E_\mathrm{fd}^\mathrm{nom}$.

## Block Diagram

![CELIN exciter block diagram](../../../../../docs/Figures/PhasorDynamics/CELIN/diagram.png)

Figure 1: CELIN exciter model. Figure courtesy of the
[PowerWorld CELIN model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20CELIN.htm).

## Model Parameters

Symbol                       | Units  | JSON          | Description                                                       | Typical Value | Note
-----------------------------|--------|---------------|-------------------------------------------------------------------|---------------|-----------------
$S^\mathrm{rate}$            | [MVA]  | `mva`         | Machine power base                                                | 100.0         | Machine rating
$T_\mathrm{R1}$              | [s]    | `TR1`         | Terminal-voltage filter time constant                             | 0.01          |
$T_\mathrm{R2}$              | [s]    | `TR2`         | Active-power compensation filter time constant                    | 0.01          |
$T_\mathrm{R3}$              | [s]    | `TR3`         | Reactive-power compensation filter time constant                  | 0.01          |
$\alpha$                     | [p.u.] | `Alpha`       | Active-power compensation gain                                    | 0.0           |
$\beta$                      | [p.u.] | `Beta`        | Reactive-power compensation gain                                  | 0.0           |
$T_\mathrm{E2}$              | [s]    | `TE2`         | Exciter field time constant                                       | 0.5           |
$E_\mathrm{fd}^\mathrm{nom}$ | [p.u.] | `NomEFD`      | Nominal full-load field voltage                                   | 2.5           |
$K_\mathrm{E2}$              | [p.u.] | `KE2`         | Exciter field resistance constant                                 | 1.0           |
$T_\mathrm{R4}$              | [s]    | `TR4`         | Exciter field-current filter time constant                        | 0.01          |
$K_{12}$                     | [p.u.] | `K12`         | Stabilizer gain of the lagged path                                | 0.0           | Must be 0
$K_2$                        | [p.u.] | `K2`          | Stabilizer gain of the direct path                                | 0.0           | Must be 0
$V_\mathrm{ss}^{\lim}$       | [p.u.] | `Psslim`      | Stabilizer output limit                                           | 0.1           |
$K_1$                        | [p.u.] | `K1`          | Voltage-regulator gain                                            | 20.0          |
$K_\mathrm{IEC}$             | [p.u.] | `KIEC`        | Limit scale of the regulator input and the field-current limiters | 2.0           |
$K_\mathrm{D1}$              | [p.u.] | `KD1`         | Derivative gain                                                   | 0.1           |
$T_\mathrm{B1}$              | [s]    | `TB1`         | Derivative time constant                                          | 0.05          |
$T_{11}$                     | [s]    | `T11`         | Voltage-regulator integrator time constant                        | 2.0           | 0: no integrator
$I_\mathrm{PID}^{\max}$      | [p.u.] | `LIMMAX_PID1` | Maximum voltage-regulator output                                  | 2.0           |
$I_\mathrm{PID}^{\min}$      | [p.u.] | `LIMMIN_PID1` | Minimum voltage-regulator output                                  | -1.0          |
$K_{21}$                     | [p.u.] | `K21`         | Field-current regulator gain                                      | 10.0          |
$U_P^{\max}$                 | [p.u.] | `Upmax`       | Maximum field-current regulator output                            | 5.0           |
$U_P^{\min}$                 | [p.u.] | `Upmin`       | Minimum field-current regulator output                            | -4.0          |
$K_3$                        | [p.u.] | `K3`          | Minimum field-current limiter gain                                | 1.0           |
$T_{13}$                     | [s]    | `T13`         | Minimum field-current limiter integrator time constant            | 1.0           | 0: no integrator
$K_4$                        | [p.u.] | `K4`          | Maximum field-current limiter gain                                | 1.0           |
$T_{14}$                     | [s]    | `T14`         | Maximum field-current limiter integrator time constant            | 1.0           | 0: no integrator
$K_\mathrm{ETB}$             | [p.u.] | `KETB`        | Exciter supply gain                                               | 1.0           |
$T_E$                        | [s]    | `TE`          | Exciter supply time constant                                      | 0.01          |
$X_P$                        | [p.u.] | `Xp`          | Exciter supply reactance                                          | 1.0           |
$I_\mathrm{ef}^{\max}$       | [p.u.] | `Iefmax1`     | Maximum exciter field current                                     | 1.6           |
$I_{11}^{\max}$              | [p.u.] | `Iefmax2`     | Maximum voltage-regulator integrator output                       | 1.8           |
$I_\mathrm{ef}^{\min}$       | [p.u.] | `Iefmin`      | Minimum exciter field current                                     | 0.0           |
$E_1$                        | [p.u.] | `E1`          | First saturation voltage point                                    | 1.0           |
$S_E(E_1)$                   | [p.u.] | `SE1`         | Saturation coefficient at E1                                      | 0.03          |
$E_2$                        | [p.u.] | `E2`          | Second saturation voltage point                                   | 1.4           |
$S_E(E_2)$                   | [p.u.] | `SE2`         | Saturation coefficient at E2                                      | 0.1           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{R1}, T_\mathrm{R2}, T_\mathrm{R3}, T_\mathrm{E2}, T_\mathrm{R4}, T_\mathrm{B1}, T_E\} \\
  S^\mathrm{rate} &> 0 \\
  T_{11}, K_3, T_{13}, K_4, T_{14}, X_P &\ge 0 \\
  K_2 &= K_{12} = 0 \\
  V_\mathrm{ss}^{\lim} &\ge 0 \\
  E_\mathrm{fd}^\mathrm{nom} &> 0 \\
  K_1 &> 0 \\
  K_\mathrm{IEC} &> 0 \\
  K_{21} &> 0 \\
  K_\mathrm{ETB} &> 0 \\
  I_\mathrm{PID}^{\min} &< I_\mathrm{PID}^{\max} \\
  U_P^{\min} &< U_P^{\max} \\
  I_\mathrm{ef}^{\min} &< I_\mathrm{ef}^{\max} \\
  I_{11}^{\max} &> 0 \\
  K_3 &> 0 \text{ or } T_{13} > 0 \\
  K_4 &> 0 \text{ or } T_{14} > 0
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
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{rate}} \\
  K_\mathrm{I11} &= \begin{cases} 1/T_{11} & T_{11} > 0 \\
  0 & T_{11} = 0 \end{cases} \\
  K_\mathrm{I13} &= \begin{cases} 1/T_{13} & T_{13} > 0 \\
  0 & T_{13} = 0 \end{cases} \\
  K_\mathrm{I14} &= \begin{cases} 1/T_{14} & T_{14} > 0 \\
  0 & T_{14} = 0 \end{cases} \\
  I_\mathrm{lim} &= 3.56K_\mathrm{IEC} \\
  C &= \sqrt{\dfrac{E_2 S_E(E_2)}{E_1 S_E(E_1)}} \\
  S_A &= \dfrac{C E_1 - E_2}{C - 1} \\
  S_B &= \dfrac{E_1 S_E(E_1)}{(E_1 - S_A)^2}
\end{aligned}
```

A zero saturation value at one point places $S_A$ at that point.

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|----------------------------------------------
`bus`  | Bus    | Known | Terminal bus voltage
`ir`   | Input  | Known | Machine terminal current, real component
`ii`   | Input  | Known | Machine terminal current, imaginary component
`vref` | Input  | Known | Voltage-control reference
`vs`   | Input  | Known | Stabilizer input signal
`efd`  | Output | Known | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description                                  | Note
----------------|--------|----------------------------------------------|---------------------------------------
$E$             | [p.u.] | Normalized field voltage                     | State 1 in Fig. 1
$V_C$           | [p.u.] | Filtered terminal voltage                    | State 7 in Fig. 1
$x_W$           | [p.u.] | Filtered active power per terminal voltage   | State 8 in Fig. 1, divided by $\alpha$
$x_B$           | [p.u.] | Filtered reactive power per terminal voltage | State 9 in Fig. 1, divided by $\beta$
$x_D$           | [p.u.] | Derivative state                             | State 10 in Fig. 1
$x_{11}$        | [p.u.] | Voltage-regulator integrator output          | State 11 in Fig. 1
$x_E$           | [p.u.] | Exciter supply state                         | State 12 in Fig. 1
$x_{13}$        | [p.u.] | Minimum field-current limiter integral state | State 13 in Fig. 1
$x_{14}$        | [p.u.] | Maximum field-current limiter integral state | State 14 in Fig. 1
$I_\mathrm{ef}$ | [p.u.] | Filtered exciter field current               | State 15 in Fig. 1

#### Algebraic

Symbol            | Units  | Description                            | Note
------------------|--------|----------------------------------------|------------------------
$u_1$             | [p.u.] | Limited voltage-regulator input        |
$I_\mathrm{eref}$ | [p.u.] | Exciter field-current reference        |
$V_R$             | [p.u.] | Limited field-current regulator output |
$U_E$             | [p.u.] | Limited exciter supply voltage         |
$I_E$             | [p.u.] | Exciter field current                  |
$E_\mathrm{fd}$   | [p.u.] | Field voltage                          | Published through `efd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                                   | Note
-----------------|--------|-----------------------------------------------|------------------------------
$V_r$            | [p.u.] | Terminal voltage, real component              | Bus input
$V_i$            | [p.u.] | Terminal voltage, imaginary component         | Bus input
$I_r$            | [p.u.] | Machine terminal current, real component      | Signal port `ir`; system base
$I_i$            | [p.u.] | Machine terminal current, imaginary component | Signal port `ii`; system base
$V_\mathrm{ref}$ | [p.u.] | Voltage-control reference                     | Signal port `vref`
$V_S$            | [p.u.] | Stabilizer input signal                       | Signal port `vs`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`qramp`](../../../../CommonMath.md#quadratic-ramp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_\mathrm{ss} &= \text{clamp}(V_S;\, -V_\mathrm{ss}^{\lim}, V_\mathrm{ss}^{\lim}) \\
  e_V &= V_\mathrm{ref} + V_\mathrm{ss} + \alpha x_W + \beta x_B - V_C \\
  u_D &= \text{clamp}\left(\dfrac{K_\mathrm{D1}}{T_\mathrm{B1}}(u_1 - x_D);\, I_\mathrm{PID}^{\min}, I_\mathrm{PID}^{\max}\right) \\
  e_{13} &= I_\mathrm{ef}^{\min} - I_\mathrm{ef} \\
  e_{14} &= I_\mathrm{ef}^{\max} - I_\mathrm{ef} \\
  I_{13} &= \text{clamp}(K_3 e_{13} + x_{13};\, 0, I_\mathrm{lim}) \\
  I_{14} &= \text{clamp}(K_4 e_{14} + x_{14};\, -I_\mathrm{lim}, 0)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{E} + \dfrac{1}{T_\mathrm{E2}}(U_E - X_P I_E - I_E) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_\mathrm{R1}}(E_C - V_C) \\
  0 &= -\dot{x}_W + \dfrac{1}{T_\mathrm{R2}}\left(k_\mathrm{base}\dfrac{V_r I_r + V_i I_i}{E_C} - x_W\right) \\
  0 &= -\dot{x}_B + \dfrac{1}{T_\mathrm{R3}}\left(k_\mathrm{base}\dfrac{V_i I_r - V_r I_i}{E_C} - x_B\right) \\
  0 &= -\dot{x}_D + \dfrac{1}{T_\mathrm{B1}}(u_1 - x_D) \\
  0 &= -\dot{x}_{11} + \text{antiwindup}(x_{11}, K_\mathrm{I11} u_1;\, 0, I_{11}^{\max}) \\
  0 &= -\dot{x}_E + \text{antiwindup}\left(x_E, \dfrac{1}{T_E}(K_\mathrm{ETB} V_R - x_E);\, E_C U_P^{\min}, E_C U_P^{\max}\right) \\
  0 &= -\dot{x}_{13} + \text{antiwindup}(x_{13}, K_\mathrm{I13} e_{13};\, 0, I_\mathrm{lim}) \\
  0 &= -\dot{x}_{14} + \text{antiwindup}(x_{14}, K_\mathrm{I14} e_{14};\, -I_\mathrm{lim}, 0) \\
  0 &= -\dot{I}_\mathrm{ef} + \dfrac{1}{T_\mathrm{R4}}(I_E - I_\mathrm{ef})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -u_1 + \text{clamp}(K_1 e_V;\, -2K_\mathrm{IEC}, 2K_\mathrm{IEC}) \\
  0 &= -I_\mathrm{eref} + \text{clamp}(u_1 + u_D + x_{11};\, I_\mathrm{PID}^{\min}, I_\mathrm{PID}^{\max}) \\
  0 &= -V_R + \text{clamp}\left[K_{21}(I_\mathrm{eref} - I_\mathrm{ef} + I_{13} + I_{14});\, U_P^{\min}, U_P^{\max}\right] \\
  0 &= -U_E + \text{clamp}(x_E;\, E_C U_P^{\min}, E_C U_P^{\max}) \\
  0 &= -I_E + K_\mathrm{E2} E + S_B\,\text{qramp}(E - S_A) \\
  0 &= -E_\mathrm{fd} + E_\mathrm{fd}^\mathrm{nom} E
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol           | Units  | JSON   | Description                                   | Default
-----------------|--------|--------|-----------------------------------------------|--------
$E_\mathrm{fd}$  | [p.u.] | `efd`  | Field-voltage output                          |
$I_r$            | [p.u.] | `ir`   | Machine terminal current, real component      | 0.0
$I_i$            | [p.u.] | `ii`   | Machine terminal current, imaginary component | 0.0
$V_S$            | [p.u.] | `vs`   | Stabilizer input signal                       | 0.0
$V_\mathrm{ref}$ | [p.u.] | `vref` | Voltage-control reference                     | 0.0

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
  V_C &\leftarrow E_C \\
  V_\mathrm{ss} &\leftarrow \text{clamp}(V_S;\, -V_\mathrm{ss}^{\lim}, V_\mathrm{ss}^{\lim}) \\
  x_B &\leftarrow k_\mathrm{base}\dfrac{V_i I_r - V_r I_i}{E_C} \\
  x_W &\leftarrow k_\mathrm{base}\dfrac{V_r I_r + V_i I_i}{E_C} \\
  e_V &\leftarrow V_\mathrm{ref} + V_\mathrm{ss} + \alpha x_W + \beta x_B - V_C \\
  u_1 &\leftarrow \text{clamp}(K_1 e_V;\, -2K_\mathrm{IEC}, 2K_\mathrm{IEC}) \\
  x_D &\leftarrow u_1 \\
  E &\leftarrow \dfrac{E_\mathrm{fd}}{E_\mathrm{fd}^\mathrm{nom}} \\
  I_E &\leftarrow K_\mathrm{E2} E + S_B\,\text{qramp}(E - S_A) \\
  I_\mathrm{ef} &\leftarrow I_E \\
  U_E &\leftarrow (1 + X_P) I_E \\
  x_E &\leftarrow U_E \\
  V_R &\leftarrow \dfrac{x_E}{K_\mathrm{ETB}} \\
  x_{13} &\leftarrow \begin{cases} -0.15 & T_{13} > 0 \\ 0 & T_{13} = 0 \end{cases} \\
  x_{14} &\leftarrow \begin{cases} 0.15 & T_{14} > 0 \\ 0 & T_{14} = 0 \end{cases} \\
  e_{14} &\leftarrow I_\mathrm{ef}^{\max} - I_\mathrm{ef} \\
  I_{14} &\leftarrow \text{clamp}(K_4 e_{14} + x_{14};\, -I_\mathrm{lim}, 0) \\
  e_{13} &\leftarrow I_\mathrm{ef}^{\min} - I_\mathrm{ef} \\
  I_{13} &\leftarrow \text{clamp}(K_3 e_{13} + x_{13};\, 0, I_\mathrm{lim}) \\
  I_\mathrm{eref} &\leftarrow \dfrac{1}{K_{21}}V_R + I_\mathrm{ef} - I_{13} - I_{14} \\
  u_\mathrm{sum} &\leftarrow I_\mathrm{eref} - \text{clamp}(0;\, I_\mathrm{PID}^{\min}, I_\mathrm{PID}^{\max}) \\
  x_{11} &\leftarrow \begin{cases} u_\mathrm{sum} & T_{11} > 0 \\ 0 & T_{11} = 0 \end{cases}
\end{aligned}
```

## Monitors

Monitor | Units  | Description                            | Note
--------|--------|----------------------------------------|------------------
`efd`   | [p.u.] | Field-voltage output                   | $E_\mathrm{fd}$
`ie`    | [p.u.] | Exciter field current                  | $I_E$
`ieref` | [p.u.] | Exciter field-current reference        | $I_\mathrm{eref}$
`vr`    | [p.u.] | Limited field-current regulator output | $V_R$
