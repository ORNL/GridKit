# ESST5B

ESST5B is the IEEE ST5B potential-source static excitation-system model with
two lead-lag stages whose time constants depend on whether the voltage error,
the over-excitation limiter, or the under-excitation limiter is in control.

## Notes

- $K_R$ is applied ahead of the gates, so the lead-lag states equal those of
  Fig. 1 times $K_R$ and their limits are $V_R^{\min}$ and $V_R^{\max}$.
- The coinciding limits of the second lead-lag stages and of $K_R$ are applied
  once, at $V_R$.

## Block Diagram

![ESST5B exciter block diagram](../../../../../docs/Figures/PhasorDynamics/ESST5B/diagram.png)

Figure 1: ESST5B exciter model. Figure courtesy of the
[PowerWorld ESST5B model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20ESST5B%20and%20ST5B.htm).

## Model Parameters

Symbol       | Units  | JSON    | Description                                | Typical Value | Note
-------------|--------|---------|--------------------------------------------|---------------|-----
$T_R$        | [s]    | `Tr`    | Voltage transducer time constant           | 0.0           |
$K_R$        | [p.u.] | `Kr`    | Regulator gain                             | 200.0         |
$T_1$        | [s]    | `T1`    | Firing circuit time constant               | 0.004         |
$K_C$        | [p.u.] | `Kc`    | Rectifier regulation factor                | 0.004         |
$V_R^{\max}$ | [p.u.] | `Vrmax` | Maximum regulator output                   | 5.0           |
$V_R^{\min}$ | [p.u.] | `Vrmin` | Minimum regulator output                   | -4.0          |
$T_{C1}$     | [s]    | `Tc1`   | First regulator lead time constant         | 0.8           |
$T_{B1}$     | [s]    | `Tb1`   | First regulator lag time constant          | 6.0           |
$T_{C2}$     | [s]    | `Tc2`   | Second regulator lead time constant        | 0.08          |
$T_{B2}$     | [s]    | `Tb2`   | Second regulator lag time constant         | 0.01          |
$T_{OC1}$    | [s]    | `Toc1`  | First over-excitation lead time constant   | 0.1           |
$T_{OB1}$    | [s]    | `Tob1`  | First over-excitation lag time constant    | 2.0           |
$T_{OC2}$    | [s]    | `Toc2`  | Second over-excitation lead time constant  | 0.08          |
$T_{OB2}$    | [s]    | `Tob2`  | Second over-excitation lag time constant   | 0.08          |
$T_{UC1}$    | [s]    | `Tuc1`  | First under-excitation lead time constant  | 2.0           |
$T_{UB1}$    | [s]    | `Tub1`  | First under-excitation lag time constant   | 10.0          |
$T_{UC2}$    | [s]    | `Tuc2`  | Second under-excitation lead time constant | 0.1           |
$T_{UB2}$    | [s]    | `Tub2`  | Second under-excitation lag time constant  | 0.05          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_1, T_{B1}, T_{B2}, T_{OB1}, T_{OB2}, T_{UB1}, T_{UB2}\} \\
  K_C, T_{C1}, T_{C2}, T_{OC1}, T_{OC2}, T_{UC1}, T_{UC2} &\ge 0 \\
  K_R &> 0 \\
  V_R^{\min} &< V_R^{\max}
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

Name   | Port   | Init  | Description
-------|--------|-------|-------------------------------
`bus`  | Bus    | Known | Terminal bus voltage
`ifd`  | Input  | Known | Machine field current
`vref` | Input  | Known | Voltage-control reference
`vs`   | Input  | Known | Stabilizer input signal
`vuel` | Input  | Known | Under-excitation limiter input
`voel` | Input  | Known | Over-excitation limiter input
`efd`  | Output | Known | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol   | Units  | Description                            | Note
---------|--------|----------------------------------------|------------------
$x_E$    | [p.u.] | Field-voltage state                    | State 1 in Fig. 1
$V_C$    | [p.u.] | Filtered terminal voltage              | State 2 in Fig. 1
$x_1$    | [p.u.] | First regulator lead-lag state         | State 3 in Fig. 1
$x_2$    | [p.u.] | Second regulator lead-lag state        | State 4 in Fig. 1
$x_{U1}$ | [p.u.] | First under-excitation lead-lag state  | State 5 in Fig. 1
$x_{U2}$ | [p.u.] | Second under-excitation lead-lag state | State 6 in Fig. 1
$x_{O1}$ | [p.u.] | First over-excitation lead-lag state   | State 7 in Fig. 1
$x_{O2}$ | [p.u.] | Second over-excitation lead-lag state  | State 8 in Fig. 1

#### Algebraic

Symbol          | Units  | Description         | Note
----------------|--------|---------------------|------------------------
$e_R$           | [p.u.] | Gated control error | Includes $K_R$
$V_R$           | [p.u.] | Regulator output    |
$E_\mathrm{fd}$ | [p.u.] | Field voltage       | Published through `efd`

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

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum), [`sigmoid`](../../../../CommonMath.md#logistic-function).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  e_K &= K_R(V_\mathrm{ref} - V_C) \\
  V_\mathrm{HV} &= e_K + s_\mathrm{uel}\left[\text{max}(e_K, K_R V_\mathrm{uel}) - e_K\right] \\
  s_O &= s_\mathrm{oel}\,\text{sigmoid}(V_\mathrm{HV} - K_R V_\mathrm{oel}) \\
  s_U &= (1 - s_O) s_\mathrm{uel}\,\text{sigmoid}(K_R V_\mathrm{uel} - e_K) \\
  V_1 &= \text{clamp}\left(\text{leadlag}(e_R, x_1; T_{C1}, T_{B1});\, V_R^{\min}, V_R^{\max}\right) \\
  V_{U1} &= \text{clamp}\left(\text{leadlag}(e_R, x_{U1}; T_{UC1}, T_{UB1});\, V_R^{\min}, V_R^{\max}\right) \\
  V_{O1} &= \text{clamp}\left(\text{leadlag}(e_R, x_{O1}; T_{OC1}, T_{OB1});\, V_R^{\min}, V_R^{\max}\right) \\
  V_2 &= \text{leadlag}(V_1, x_2; T_{C2}, T_{B2}) \\
  V_{U2} &= \text{leadlag}(V_{U1}, x_{U2}; T_{UC2}, T_{UB2}) \\
  V_{O2} &= \text{leadlag}(V_{O1}, x_{O2}; T_{OC2}, T_{OB2})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_E + \text{antiwindup}\left(x_E, \dfrac{1}{T_1}(V_R - K_C I_\mathrm{fd} - x_E);\, E_C V_R^{\min}, E_C V_R^{\max}\right) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{x}_1 + \text{antiwindup}\left(x_1, \dfrac{1}{T_{B1}}(e_R - x_1);\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -\dot{x}_2 + \text{antiwindup}\left(x_2, \dfrac{1}{T_{B2}}(V_1 - x_2);\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -\dot{x}_{U1} + \text{antiwindup}\left(x_{U1}, \dfrac{1}{T_{UB1}}(e_R - x_{U1});\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -\dot{x}_{U2} + \text{antiwindup}\left(x_{U2}, \dfrac{1}{T_{UB2}}(V_{U1} - x_{U2});\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -\dot{x}_{O1} + \text{antiwindup}\left(x_{O1}, \dfrac{1}{T_{OB1}}(e_R - x_{O1});\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -\dot{x}_{O2} + \text{antiwindup}\left(x_{O2}, \dfrac{1}{T_{OB2}}(V_{O1} - x_{O2});\, V_R^{\min}, V_R^{\max}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_R + V_\mathrm{HV} + s_\mathrm{oel}\left[\text{min}(V_\mathrm{HV}, K_R V_\mathrm{oel}) - V_\mathrm{HV}\right] + K_R V_S \\
  0 &= -V_R + \text{clamp}\left(V_2 + s_O(V_{O2} - V_2) + s_U(V_{U2} - V_2);\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -E_\mathrm{fd} + \text{clamp}(x_E;\, E_C V_R^{\min}, E_C V_R^{\max})
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol           | Units  | JSON   | Description                    | Default
-----------------|--------|--------|--------------------------------|--------
$E_\mathrm{fd}$  | [p.u.] | `efd`  | Field-voltage output           |
$I_\mathrm{fd}$  | [p.u.] | `ifd`  | Machine field current          | 0.0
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
  V_C &\leftarrow E_C \\
  e_K &\leftarrow K_R(V_\mathrm{ref} - V_C) \\
  V_\mathrm{HV} &\leftarrow e_K + s_\mathrm{uel}\left[\text{max}(e_K, K_R V_\mathrm{uel}) - e_K\right] \\
  s_O &\leftarrow s_\mathrm{oel}\,\text{sigmoid}(V_\mathrm{HV} - K_R V_\mathrm{oel}) \\
  s_U &\leftarrow (1 - s_O) s_\mathrm{uel}\,\text{sigmoid}(K_R V_\mathrm{uel} - e_K) \\
  e_R &\leftarrow V_\mathrm{HV} + s_\mathrm{oel}\left[\text{min}(V_\mathrm{HV}, K_R V_\mathrm{oel}) - V_\mathrm{HV}\right] + K_R V_S \\
  x_1 &\leftarrow \min\left(\max\left(e_R, V_R^{\min}\right), V_R^{\max}\right) \\
  V_1 &\leftarrow \text{clamp}\left(\text{leadlag}(e_R, x_1; T_{C1}, T_{B1});\, V_R^{\min}, V_R^{\max}\right) \\
  x_2 &\leftarrow \min\left(\max\left(V_1, V_R^{\min}\right), V_R^{\max}\right) \\
  V_2 &\leftarrow \text{leadlag}(V_1, x_2; T_{C2}, T_{B2}) \\
  x_{O1} &\leftarrow \min\left(\max\left(e_R, V_R^{\min}\right), V_R^{\max}\right) \\
  V_{O1} &\leftarrow \text{clamp}\left(\text{leadlag}(e_R, x_{O1}; T_{OC1}, T_{OB1});\, V_R^{\min}, V_R^{\max}\right) \\
  x_{O2} &\leftarrow \min\left(\max\left(V_{O1}, V_R^{\min}\right), V_R^{\max}\right) \\
  V_{O2} &\leftarrow \text{leadlag}(V_{O1}, x_{O2}; T_{OC2}, T_{OB2}) \\
  x_{U1} &\leftarrow \min\left(\max\left(e_R, V_R^{\min}\right), V_R^{\max}\right) \\
  V_{U1} &\leftarrow \text{clamp}\left(\text{leadlag}(e_R, x_{U1}; T_{UC1}, T_{UB1});\, V_R^{\min}, V_R^{\max}\right) \\
  x_{U2} &\leftarrow \min\left(\max\left(V_{U1}, V_R^{\min}\right), V_R^{\max}\right) \\
  V_{U2} &\leftarrow \text{leadlag}(V_{U1}, x_{U2}; T_{UC2}, T_{UB2}) \\
  V_R &\leftarrow \text{clamp}\left(V_2 + s_O(V_{O2} - V_2) + s_U(V_{U2} - V_2);\, V_R^{\min}, V_R^{\max}\right) \\
  x_E &\leftarrow \min\left(\max\left(V_R - K_C I_\mathrm{fd}, E_C V_R^{\min}\right), E_C V_R^{\max}\right)
\end{aligned}
```

A limited state starts within its limits.

## Monitors

Monitor | Units  | Description          | Note
--------|--------|----------------------|----------------
`efd`   | [p.u.] | Field-voltage output | $E_\mathrm{fd}$
`vr`    | [p.u.] | Regulator output     | $V_R$
