# ST5C

ST5C is the IEEE 421.5-2016 potential-source static excitation-system model
with two lead-lag stages whose time constants depend on whether the voltage
error, the over-excitation limiter, or the under-excitation limiter is in
control, and with selectable limiter input locations.

## Notes

- $K_R$ is applied ahead of the lead-lag stages, so their states equal those of
  Fig. 1 times $K_R$ and the limits are $V_R^{\min}$ and $V_R^{\max}$.
- The coinciding limits of the last lead-lag stages and of $K_R$ are applied
  once, at $V_R$.
- $s_U$ and $s_O$ replace the switches $\mathrm{SW}_\mathrm{UEL}$ and
  $\mathrm{SW}_\mathrm{OEL}$; a limiter is active when its signal takes over
  its gate, so a limiter at the summing junction never switches.
- Limiter signals at the summing junction are added to the voltage error, so an
  over-excitation limiter must supply a negative signal there.
- `vscl` is the summation signal of the stator-current limiter; `vscluel` and
  `vscloel` are its take-over signals.
- `SCL` selects the stator-current limiter location drawn in Fig. 1; the
  PowerWorld parameter list has no name for it.

## Block Diagram

![ST5C exciter block diagram](../../../../../docs/Figures/PhasorDynamics/ST5C/diagram.png)

Figure 1: ST5C exciter model. Figure courtesy of the
[PowerWorld ST5C model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20ST5C.htm).

## Model Parameters

Symbol           | Units     | JSON    | Description                                         | Typical Value | Note
-----------------|-----------|---------|-----------------------------------------------------|---------------|--------------------------------------------------------------
$I_\mathrm{oel}$ | [integer] | `OEL`   | Over-excitation limiter input location              | 1             | 0: ignored, 1: voltage error, 2: gates at the regulator input
$I_\mathrm{uel}$ | [integer] | `UEL`   | Under-excitation limiter input location             | 1             | 0: ignored, 1: voltage error, 2: gates at the regulator input
$I_\mathrm{scl}$ | [integer] | `SCL`   | Stator-current limiter input location               | 1             | 0: ignored, 1: voltage error, 2: gates at the regulator input
$T_R$            | [s]       | `Tr`    | Voltage transducer time constant                    | 0.0           |
$T_{C1}$         | [s]       | `Tc1`   | Regulator numerator time constant, stage 1          | 0.8           |
$T_{B1}$         | [s]       | `Tb1`   | Regulator denominator time constant, stage 1        | 6.0           |
$T_{C2}$         | [s]       | `Tc2`   | Regulator numerator time constant, stage 2          | 0.08          |
$T_{B2}$         | [s]       | `Tb2`   | Regulator denominator time constant, stage 2        | 0.01          |
$K_R$            | [p.u.]    | `Kr`    | Regulator gain                                      | 200.0         |
$V_R^{\max}$     | [p.u.]    | `Vrmax` | Maximum regulator output                            | 5.0           |
$V_R^{\min}$     | [p.u.]    | `Vrmin` | Minimum regulator output                            | -4.0          |
$T_1$            | [s]       | `T1`    | Firing circuit time constant                        | 0.01          |
$K_C$            | [p.u.]    | `Kc`    | Rectifier regulation factor                         | 0.004         |
$T_{UC1}$        | [s]       | `Tuc1`  | Under-excitation numerator time constant, stage 1   | 2.0           |
$T_{UB1}$        | [s]       | `Tub1`  | Under-excitation denominator time constant, stage 1 | 10.0          |
$T_{UC2}$        | [s]       | `Tuc2`  | Under-excitation numerator time constant, stage 2   | 0.1           |
$T_{UB2}$        | [s]       | `Tub2`  | Under-excitation denominator time constant, stage 2 | 0.05          |
$T_{OC1}$        | [s]       | `Toc1`  | Over-excitation numerator time constant, stage 1    | 0.1           |
$T_{OB1}$        | [s]       | `Tob1`  | Over-excitation denominator time constant, stage 1  | 2.0           |
$T_{OC2}$        | [s]       | `Toc2`  | Over-excitation numerator time constant, stage 2    | 0.08          |
$T_{OB2}$        | [s]       | `Tob2`  | Over-excitation denominator time constant, stage 2  | 0.08          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_{B1}, T_{B2}, T_1, T_{UB1}, T_{UB2}, T_{OB1}, T_{OB2}\} \\
  T_{C1}, T_{C2}, K_C, T_{UC1}, T_{UC2}, T_{OC1}, T_{OC2} &\ge 0 \\
  I_\mathrm{oel} &\in \{0, 1, 2\} \\
  I_\mathrm{uel} &\in \{0, 1, 2\} \\
  I_\mathrm{scl} &\in \{0, 1, 2\} \\
  K_R &> 0 \\
  V_R^{\min} &< V_R^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  s_{\mathrm{oel},k} &= \begin{cases} 1 & I_\mathrm{oel} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2\} \\
  s_{\mathrm{uel},k} &= \begin{cases} 1 & I_\mathrm{uel} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2\} \\
  s_{\mathrm{scl},k} &= \begin{cases} 1 & I_\mathrm{scl} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2\} \\
  s_\mathrm{uel} &= \begin{cases} 1 & \text{signal \texttt{vuel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  s_\mathrm{oel} &= \begin{cases} 1 & \text{signal \texttt{voel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  s_\mathrm{sclu} &= \begin{cases} 1 & \text{signal \texttt{vscluel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  s_\mathrm{sclo} &= \begin{cases} 1 & \text{signal \texttt{vscloel} attached} \\ 0 & \text{otherwise} \end{cases}
\end{aligned}
```

## Model Ports

Name      | Port   | Init  | Description
----------|--------|-------|---------------------------------------------------
`bus`     | Bus    | Known | Terminal bus voltage
`ifd`     | Input  | Known | Machine field current
`vref`    | Input  | Known | Voltage-control reference
`vs`      | Input  | Known | Stabilizer input signal
`vuel`    | Input  | Known | Under-excitation limiter input
`voel`    | Input  | Known | Over-excitation limiter input
`vscl`    | Input  | Known | Stator-current limiter summation input
`vscluel` | Input  | Known | Stator-current limiter under-excitation gate input
`vscloel` | Input  | Known | Stator-current limiter over-excitation gate input
`efd`     | Output | Known | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol   | Units  | Description                              | Note
---------|--------|------------------------------------------|------------------
$x_E$    | [p.u.] | Field-voltage state                      | State 1 in Fig. 1
$V_C$    | [p.u.] | Filtered terminal voltage                | State 2 in Fig. 1
$x_{1}$  | [p.u.] | Regulator lead-lag state, stage 1        | State 3 in Fig. 1
$x_{2}$  | [p.u.] | Regulator lead-lag state, stage 2        | State 4 in Fig. 1
$x_{U1}$ | [p.u.] | Under-excitation lead-lag state, stage 1 | State 5 in Fig. 1
$x_{U2}$ | [p.u.] | Under-excitation lead-lag state, stage 2 | State 6 in Fig. 1
$x_{O1}$ | [p.u.] | Over-excitation lead-lag state, stage 1  | State 7 in Fig. 1
$x_{O2}$ | [p.u.] | Over-excitation lead-lag state, stage 2  | State 8 in Fig. 1

#### Algebraic

Symbol          | Units  | Description            | Note
----------------|--------|------------------------|------------------------
$V_\mathrm{HV}$ | [p.u.] | High-value gate output |
$V_\mathrm{LV}$ | [p.u.] | Low-value gate output  |
$V_R$           | [p.u.] | Regulator output       |
$E_\mathrm{fd}$ | [p.u.] | Field voltage          | Published through `efd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol            | Units  | Description                                        | Note
------------------|--------|----------------------------------------------------|----------------------
$V_r$             | [p.u.] | Terminal voltage, real component                   | Bus input
$V_i$             | [p.u.] | Terminal voltage, imaginary component              | Bus input
$I_\mathrm{fd}$   | [p.u.] | Machine field current                              | Signal port `ifd`
$V_\mathrm{ref}$  | [p.u.] | Voltage-control reference                          | Signal port `vref`
$V_S$             | [p.u.] | Stabilizer input signal                            | Signal port `vs`
$V_\mathrm{uel}$  | [p.u.] | Under-excitation limiter input                     | Signal port `vuel`
$V_\mathrm{oel}$  | [p.u.] | Over-excitation limiter input                      | Signal port `voel`
$V_\mathrm{scl}$  | [p.u.] | Stator-current limiter summation input             | Signal port `vscl`
$V_\mathrm{sclu}$ | [p.u.] | Stator-current limiter under-excitation gate input | Signal port `vscluel`
$V_\mathrm{sclo}$ | [p.u.] | Stator-current limiter over-excitation gate input  | Signal port `vscloel`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum), [`sigmoid`](../../../../CommonMath.md#logistic-function).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  e_V &= V_\mathrm{ref} + s_{\mathrm{uel},1} V_\mathrm{uel} + s_{\mathrm{oel},1} V_\mathrm{oel} + s_{\mathrm{scl},1} V_\mathrm{scl} - V_C \\
  V_\mathrm{H} &= e_V + s_\mathrm{uel} s_{\mathrm{uel},2}\left[\dfrac{1}{K_R}\text{max}(K_R e_V, K_R V_\mathrm{uel}) - e_V\right] \\
  V_\mathrm{L} &= V_\mathrm{HV} + s_\mathrm{oel} s_{\mathrm{oel},2}\left[\dfrac{1}{K_R}\text{min}(K_R V_\mathrm{HV}, K_R V_\mathrm{oel}) - V_\mathrm{HV}\right] \\
  e_R &= K_R(V_\mathrm{LV} + V_S) \\
  s_O &= s_\mathrm{oel} s_{\mathrm{oel},2}\,\text{sigmoid}(K_R(V_\mathrm{HV} - V_\mathrm{oel})) \\
  s_U &= (1 - s_O) s_\mathrm{uel} s_{\mathrm{uel},2}\,\text{sigmoid}(K_R(V_\mathrm{uel} - e_V)) \\
  V_{2} &= \text{leadlag}(e_R, x_{2}; T_{C2}, T_{B2}) \\
  V_{1} &= \text{leadlag}(V_{2}, x_{1}; T_{C1}, T_{B1}) \\
  V_{U2} &= \text{leadlag}(e_R, x_{U2}; T_{UC2}, T_{UB2}) \\
  V_{U1} &= \text{leadlag}(V_{U2}, x_{U1}; T_{UC1}, T_{UB1}) \\
  V_{O2} &= \text{leadlag}(e_R, x_{O2}; T_{OC2}, T_{OB2}) \\
  V_{O1} &= \text{leadlag}(V_{O2}, x_{O1}; T_{OC1}, T_{OB1})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_E + \text{antiwindup}\left(x_E, \dfrac{1}{T_1}(V_R - K_C I_\mathrm{fd} - x_E);\, E_C V_R^{\min}, E_C V_R^{\max}\right) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{x}_{1} + \text{antiwindup}\left(x_{1}, \dfrac{1}{T_{B1}}(V_{2} - x_{1});\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -\dot{x}_{2} + \dfrac{1}{T_{B2}}(e_R - x_{2}) \\
  0 &= -\dot{x}_{U1} + \text{antiwindup}\left(x_{U1}, \dfrac{1}{T_{UB1}}(V_{U2} - x_{U1});\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -\dot{x}_{U2} + \dfrac{1}{T_{UB2}}(e_R - x_{U2}) \\
  0 &= -\dot{x}_{O1} + \text{antiwindup}\left(x_{O1}, \dfrac{1}{T_{OB1}}(V_{O2} - x_{O1});\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -\dot{x}_{O2} + \dfrac{1}{T_{OB2}}(e_R - x_{O2})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_\mathrm{HV} + V_\mathrm{H} + s_\mathrm{sclu} s_{\mathrm{scl},2}\left[\dfrac{1}{K_R}\text{max}(K_R V_\mathrm{H}, K_R V_\mathrm{sclu}) - V_\mathrm{H}\right] \\
  0 &= -V_\mathrm{LV} + V_\mathrm{L} + s_\mathrm{sclo} s_{\mathrm{scl},2}\left[\dfrac{1}{K_R}\text{min}(K_R V_\mathrm{L}, K_R V_\mathrm{sclo}) - V_\mathrm{L}\right] \\
  0 &= -V_R + \text{clamp}\left(V_1 + s_O(V_{O1} - V_1) + s_U(V_{U1} - V_1);\, V_R^{\min}, V_R^{\max}\right) \\
  0 &= -E_\mathrm{fd} + \text{clamp}(x_E;\, E_C V_R^{\min}, E_C V_R^{\max})
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol            | Units  | JSON      | Description                                        | Default
------------------|--------|-----------|----------------------------------------------------|--------
$E_\mathrm{fd}$   | [p.u.] | `efd`     | Field-voltage output                               |
$I_\mathrm{fd}$   | [p.u.] | `ifd`     | Machine field current                              | 0.0
$V_S$             | [p.u.] | `vs`      | Stabilizer input signal                            | 0.0
$V_\mathrm{uel}$  | [p.u.] | `vuel`    | Under-excitation limiter input                     | 0.0
$V_\mathrm{oel}$  | [p.u.] | `voel`    | Over-excitation limiter input                      | 0.0
$V_\mathrm{scl}$  | [p.u.] | `vscl`    | Stator-current limiter summation input             | 0.0
$V_\mathrm{sclu}$ | [p.u.] | `vscluel` | Stator-current limiter under-excitation gate input | 0.0
$V_\mathrm{sclo}$ | [p.u.] | `vscloel` | Stator-current limiter over-excitation gate input  | 0.0
$V_\mathrm{ref}$  | [p.u.] | `vref`    | Voltage-control reference                          | 0.0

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
  e_V &\leftarrow V_\mathrm{ref} + s_{\mathrm{uel},1} V_\mathrm{uel} + s_{\mathrm{oel},1} V_\mathrm{oel} + s_{\mathrm{scl},1} V_\mathrm{scl} - V_C \\
  V_\mathrm{H} &\leftarrow e_V + s_\mathrm{uel} s_{\mathrm{uel},2}\left[\dfrac{1}{K_R}\text{max}(K_R e_V, K_R V_\mathrm{uel}) - e_V\right] \\
  V_\mathrm{HV} &\leftarrow V_\mathrm{H} + s_\mathrm{sclu} s_{\mathrm{scl},2}\left[\dfrac{1}{K_R}\text{max}(K_R V_\mathrm{H}, K_R V_\mathrm{sclu}) - V_\mathrm{H}\right] \\
  s_O &\leftarrow s_\mathrm{oel} s_{\mathrm{oel},2}\,\text{sigmoid}(K_R(V_\mathrm{HV} - V_\mathrm{oel})) \\
  s_U &\leftarrow (1 - s_O) s_\mathrm{uel} s_{\mathrm{uel},2}\,\text{sigmoid}(K_R(V_\mathrm{uel} - e_V)) \\
  V_\mathrm{L} &\leftarrow V_\mathrm{HV} + s_\mathrm{oel} s_{\mathrm{oel},2}\left[\dfrac{1}{K_R}\text{min}(K_R V_\mathrm{HV}, K_R V_\mathrm{oel}) - V_\mathrm{HV}\right] \\
  V_\mathrm{LV} &\leftarrow V_\mathrm{L} + s_\mathrm{sclo} s_{\mathrm{scl},2}\left[\dfrac{1}{K_R}\text{min}(K_R V_\mathrm{L}, K_R V_\mathrm{sclo}) - V_\mathrm{L}\right] \\
  e_R &\leftarrow K_R(V_\mathrm{LV} + V_S) \\
  x_{2} &\leftarrow e_R \\
  V_{2} &\leftarrow x_{2} \\
  x_{1} &\leftarrow \min\left(\max\left(V_{2}, V_R^{\min}\right), V_R^{\max}\right) \\
  V_{1} &\leftarrow \text{leadlag}(V_{2}, x_{1}; T_{C1}, T_{B1}) \\
  x_{O2} &\leftarrow e_R \\
  V_{O2} &\leftarrow x_{O2} \\
  x_{O1} &\leftarrow \min\left(\max\left(V_{O2}, V_R^{\min}\right), V_R^{\max}\right) \\
  V_{O1} &\leftarrow \text{leadlag}(V_{O2}, x_{O1}; T_{OC1}, T_{OB1}) \\
  x_{U2} &\leftarrow e_R \\
  V_{U2} &\leftarrow x_{U2} \\
  x_{U1} &\leftarrow \min\left(\max\left(V_{U2}, V_R^{\min}\right), V_R^{\max}\right) \\
  V_{U1} &\leftarrow \text{leadlag}(V_{U2}, x_{U1}; T_{UC1}, T_{UB1}) \\
  V_R &\leftarrow \text{clamp}\left(V_1 + s_O(V_{O1} - V_1) + s_U(V_{U1} - V_1);\, V_R^{\min}, V_R^{\max}\right) \\
  x_E &\leftarrow \min\left(\max\left(V_R - K_C I_\mathrm{fd}, E_C V_R^{\min}\right), E_C V_R^{\max}\right)
\end{aligned}
```

A limited state starts within its limits.

## Monitors

Monitor | Units  | Description          | Note
--------|--------|----------------------|----------------
`efd`   | [p.u.] | Field-voltage output | $E_\mathrm{fd}$
`vr`    | [p.u.] | Regulator output     | $V_R$
