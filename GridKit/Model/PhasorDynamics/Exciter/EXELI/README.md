# EXELI

EXELI is a static transformer-fed excitation-system model. A PI voltage
controller sets the field-current reference of a proportional current
controller, and a stabilizer driven by electrical power is included.

## Notes

- The controller integrator follows the sensed field current when they differ
  by more than $D_\mathrm{PNF}$.
- The third-order washout of Fig. 1 is evaluated from three cascaded lags,
  $x_1$, $x_2$, and $x_3$.

## Block Diagram

![EXELI exciter block diagram](../../../../../docs/Figures/PhasorDynamics/EXELI/diagram.png)

Figure 1: EXELI exciter model. Figure courtesy of the
[PowerWorld EXELI model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20EXELI.htm).

## Model Parameters

Symbol            | Units  | JSON    | Description                                | Typical Value | Note
------------------|--------|---------|--------------------------------------------|---------------|---------------
$S^\mathrm{rate}$ | [MVA]  | `mva`   | Machine power base                         | 100.0         | Machine rating
$T_\mathrm{FV}$   | [s]    | `Tfv`   | Voltage transducer time constant           | 0.05          |
$T_\mathrm{FI}$   | [s]    | `Tfi`   | Current transducer time constant           | 0.0           |
$T_\mathrm{NU}$   | [s]    | `Tnu`   | Controller reset time constant             | 2.0           |
$V_\mathrm{PU}$   | [p.u.] | `Vpu`   | Voltage controller proportional gain       | 34.5          |
$V_\mathrm{PI}$   | [p.u.] | `Vpi`   | Current controller gain                    | 12.45         |
$V_\mathrm{PNF}$  | [p.u.] | `Vpnf`  | Controller follow-up gain                  | 2.0           |
$D_\mathrm{PNF}$  | [p.u.] | `Dpnf`  | Controller follow-up deadband              | 0.0           |
$E_F^{\min}$      | [p.u.] | `Efmin` | Minimum open-circuit excitation voltage    | -5.0          |
$E_F^{\max}$      | [p.u.] | `Efmax` | Maximum open-circuit excitation voltage    | 5.0           |
$X_E$             | [p.u.] | `Xe`    | Excitation transformer effective reactance | 0.06          |
$T_W$             | [s]    | `Tw`    | Stabilizer washout time constant           | 3.0           |
$K_\mathrm{S1}$   | [p.u.] | `Ks1`   | Stabilizer gain 1                          | 0.0           |
$K_\mathrm{S2}$   | [p.u.] | `Ks2`   | Stabilizer gain 2                          | 0.0           |
$T_\mathrm{S1}$   | [s]    | `Ts1`   | Stabilizer phase lag time constant         | 1.0           |
$T_\mathrm{S2}$   | [s]    | `Ts2`   | Stabilizer filter time constant            | 1.0           |
$S^{\max}$        | [p.u.] | `Smax`  | Stabilizer output limit                    | 0.1           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{FV}, T_\mathrm{FI}, T_\mathrm{NU}, T_W, T_\mathrm{S1}, T_\mathrm{S2}\} \\
  S^\mathrm{rate} &> 0 \\
  V_\mathrm{PNF}, D_\mathrm{PNF}, S^{\max} &\ge 0 \\
  V_\mathrm{PU} &> 0 \\
  V_\mathrm{PI} &> 0 \\
  E_F^{\min} &< E_F^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{rate}} \\
  s_\mathrm{uel} &= \begin{cases} 1 & \text{signal \texttt{vuel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  s_\mathrm{oel} &= \begin{cases} 1 & \text{signal \texttt{voel} attached} \\ 0 & \text{otherwise} \end{cases}
\end{aligned}
```

## Model Ports

Name    | Port   | Init  | Description
--------|--------|-------|--------------------------------
`bus`   | Bus    | Known | Terminal bus voltage
`ifd`   | Input  | Known | Machine field current; required
`pelec` | Input  | Known | Machine electrical power
`vref`  | Input  | Known | Voltage-control reference
`vs`    | Input  | Known | Stabilizer input signal
`vuel`  | Input  | Known | Under-excitation limiter input
`voel`  | Input  | Known | Over-excitation limiter input
`efd`   | Output | Known | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description                            | Note
-------|--------|----------------------------------------|----------------------------------
$x_R$  | [p.u.] | Field-current reference integral state | State 1 in Fig. 1
$V_C$  | [p.u.] | Filtered terminal voltage              | State 2 in Fig. 1
$I_F$  | [p.u.] | Filtered field current                 | State 3 in Fig. 1
$x_1$  | [p.u.] | First washout lag                      | State 4 in Fig. 1; component base
$x_2$  | [p.u.] | Second washout lag                     | State 5 in Fig. 1; component base
$x_3$  | [p.u.] | Third washout lag                      | State 6 in Fig. 1; component base
$x_4$  | [p.u.] | Stabilizer lag state                   | State 7 in Fig. 1
$x_5$  | [p.u.] | Stabilizer output washout state        | State 8 in Fig. 1

#### Algebraic

Symbol          | Units  | Description               | Note
----------------|--------|---------------------------|------------------------
$V_P$           | [p.u.] | Limited stabilizer signal |
$e_V$           | [p.u.] | Voltage error             |
$E_\mathrm{fd}$ | [p.u.] | Field voltage             | Published through `efd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                           | Note
-----------------|--------|---------------------------------------|---------------------------------
$V_r$            | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$            | [p.u.] | Terminal voltage, imaginary component | Bus input
$I_\mathrm{fd}$  | [p.u.] | Machine field current                 | Signal port `ifd`
$P_\mathrm{e}$   | [p.u.] | Machine electrical power              | Signal port `pelec`; system base
$V_\mathrm{ref}$ | [p.u.] | Voltage-control reference             | Signal port `vref`
$V_S$            | [p.u.] | Stabilizer input signal               | Signal port `vs`
$V_\mathrm{uel}$ | [p.u.] | Under-excitation limiter input        | Signal port `vuel`
$V_\mathrm{oel}$ | [p.u.] | Over-excitation limiter input         | Signal port `voel`

## Model Equations

Functions: [`clamp`](../../../../CommonMath.md#clamp), [`deadband1`](../../../../CommonMath.md#type-i-deadband).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  P_W &= k_\mathrm{base} P_\mathrm{e} - 3(x_1 - x_2) - x_3
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_R + \dfrac{1}{T_\mathrm{NU}}\left[V_\mathrm{PU} e_V + V_\mathrm{PNF}\,\text{deadband1}(I_F - x_R;\, -D_\mathrm{PNF}, D_\mathrm{PNF})\right] \\
  0 &= -\dot{V}_C + \dfrac{1}{T_\mathrm{FV}}(E_C - V_C) \\
  0 &= -\dot{I}_F + \dfrac{1}{T_\mathrm{FI}}(I_\mathrm{fd} - I_F) \\
  0 &= -\dot{x}_1 + \dfrac{1}{T_W}(k_\mathrm{base} P_\mathrm{e} - x_1) \\
  0 &= -\dot{x}_2 + \dfrac{1}{T_W}(x_1 - x_2) \\
  0 &= -\dot{x}_3 + \dfrac{1}{T_W}(x_2 - x_3) \\
  0 &= -\dot{x}_4 + \dfrac{1}{T_\mathrm{S1}}(K_\mathrm{S2} P_W - x_4) \\
  0 &= -\dot{x}_5 + \dfrac{1}{T_\mathrm{S2}}(K_\mathrm{S1} P_W + x_4 - x_5)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_P + \text{clamp}(x_5 - K_\mathrm{S1} P_W - x_4;\, -S^{\max}, S^{\max}) \\
  0 &= -e_V + V_\mathrm{ref} + V_S + s_\mathrm{uel} V_\mathrm{uel} + s_\mathrm{oel} V_\mathrm{oel} + V_P - V_C \\
  0 &= -E_\mathrm{fd} + \text{clamp}\left(V_\mathrm{PI}(V_\mathrm{PU} e_V + x_R - I_F) - X_E I_\mathrm{fd};\, E_F^{\min}, E_F^{\max}\right)
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol           | Units  | JSON    | Description                    | Default
-----------------|--------|---------|--------------------------------|--------
$E_\mathrm{fd}$  | [p.u.] | `efd`   | Field-voltage output           |
$I_\mathrm{fd}$  | [p.u.] | `ifd`   | Machine field current          | 0.0
$P_\mathrm{e}$   | [p.u.] | `pelec` | Machine electrical power       | 0.0
$V_S$            | [p.u.] | `vs`    | Stabilizer input signal        | 0.0
$V_\mathrm{uel}$ | [p.u.] | `vuel`  | Under-excitation limiter input | 0.0
$V_\mathrm{oel}$ | [p.u.] | `voel`  | Over-excitation limiter input  | 0.0
$V_\mathrm{ref}$ | [p.u.] | `vref`  | Voltage-control reference      | 0.0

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
  I_F &\leftarrow I_\mathrm{fd} \\
  V_C &\leftarrow E_C \\
  x_1 &\leftarrow k_\mathrm{base} P_\mathrm{e} \\
  x_2 &\leftarrow x_1 \\
  x_3 &\leftarrow x_2 \\
  P_W &\leftarrow 0 \\
  x_4 &\leftarrow 0 \\
  x_5 &\leftarrow 0 \\
  V_P &\leftarrow 0 \\
  e_V &\leftarrow V_\mathrm{ref} + V_S + s_\mathrm{uel} V_\mathrm{uel} + s_\mathrm{oel} V_\mathrm{oel} + V_P - V_C \\
  x_R &\leftarrow I_F + \dfrac{1}{V_\mathrm{PI}}(E_\mathrm{fd} + X_e I_\mathrm{fd}) - V_\mathrm{PU}e_V
\end{aligned}
```

## Monitors

Monitor | Units  | Description                            | Note
--------|--------|----------------------------------------|----------------
`efd`   | [p.u.] | Field-voltage output                   | $E_\mathrm{fd}$
`ifref` | [p.u.] | Field-current reference integral state | $x_R$
`vpss`  | [p.u.] | Limited stabilizer signal              | $V_P$
