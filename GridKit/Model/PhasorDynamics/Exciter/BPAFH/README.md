# BPAFH

BPAFH is the BPA type FH excitation-system model, the WSCC type H (AC3) model
of a self-excited rotating alternator with an uncontrolled rectifier, load
compensation, a minimum field-voltage limiter, and rate feedback of the field
voltage with two slopes.

## Notes

- $V_\mathrm{comp}$ is $V_C$ in Fig. 1, and $V_C$ is its filtered value.
- PowerWorld lists no parameter names for this model. The names follow the
  labels of Fig. 1.
- Fig. 1 does not define $S_E$. It is given by two points, as in the other
  exciters.

## Block Diagram

![BPAFH exciter block diagram](../../../../../docs/Figures/PhasorDynamics/BPAFH/diagram.png)

Figure 1: BPAFH exciter model. Figure courtesy of the
[PowerWorld BPAFH model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20BPA%20FH.htm).

## Model Parameters

Symbol            | Units  | JSON    | Description                              | Typical Value | Note
------------------|--------|---------|------------------------------------------|---------------|---------------
$S^\mathrm{rate}$ | [MVA]  | `mva`   | Machine power base                       | 100.0         | Machine rating
$R_C$             | [p.u.] | `Rc`    | Load compensation resistance             | 0.0           |
$X_C$             | [p.u.] | `Xc`    | Load compensation reactance              | 0.0           |
$T_R$             | [s]    | `Tr`    | Voltage transducer time constant         | 0.0           |
$T_B$             | [s]    | `Tb`    | Lead-lag denominator time constant       | 0.0           |
$T_C$             | [s]    | `Tc`    | Lead-lag numerator time constant         | 0.0           |
$K_A$             | [p.u.] | `Ka`    | Voltage-regulator gain                   | 45.62         |
$T_A$             | [s]    | `Ta`    | Voltage-regulator time constant          | 0.013         |
$V_A^{\max}$      | [p.u.] | `VaMax` | Maximum voltage-regulator output         | 1.0           |
$V_A^{\min}$      | [p.u.] | `VaMin` | Minimum voltage-regulator output         | -0.95         |
$K_\mathrm{LV}$   | [p.u.] | `Klv`   | Minimum field-voltage limiter gain       | 0.194         |
$V_\mathrm{LV}$   | [p.u.] | `Vlv`   | Minimum field voltage                    | 0.79          |
$T_E$             | [s]    | `Te`    | Exciter time constant                    | 1.17          |
$K_R$             | [p.u.] | `Kr`    | Field-voltage feedback gain              | 3.77          |
$K_F$             | [p.u.] | `Kf`    | Rate feedback gain below the break level | 0.143         |
$K_N$             | [p.u.] | `Kn`    | Rate feedback gain above the break level | 0.05          |
$E_\mathrm{fdn}$  | [p.u.] | `Efdn`  | Rate feedback break level                | 2.36          |
$T_F$             | [s]    | `Tf`    | Rate feedback time constant              | 1.0           |
$K_C$             | [p.u.] | `Kc`    | Rectifier loading factor                 | 0.104         |
$K_D$             | [p.u.] | `Kd`    | Demagnetizing factor                     | 0.499         |
$K_E$             | [p.u.] | `Ke`    | Exciter field resistance constant        | 1.0           |
$E_1$             | [p.u.] | `E1`    | First saturation voltage point           | 6.24          |
$S_E(E_1)$        | [p.u.] | `SE1`   | Saturation coefficient at E1             | 1.143         |
$E_2$             | [p.u.] | `E2`    | Second saturation voltage point          | 4.68          |
$S_E(E_2)$        | [p.u.] | `SE2`   | Saturation coefficient at E2             | 0.1           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_B, T_A, T_E, T_F\} \\
  S^\mathrm{rate} &> 0 \\
  T_C, K_\mathrm{LV}, K_C &\ge 0 \\
  K_A &> 0 \\
  K_R &> 0 \\
  V_A^{\min} &< V_A^{\max}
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
`ifd`  | Input  | Known | Machine field current
`vref` | Input  | Known | Voltage-control reference
`vs`   | Input  | Known | Stabilizer input signal
`efd`  | Output | Known | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description                           | Note
----------------|--------|---------------------------------------|------------------
$V_E$           | [p.u.] | Alternator voltage behind commutation | State 1 in Fig. 1
$V_C$           | [p.u.] | Filtered compensated voltage          | State 2 in Fig. 1
$V_A$           | [p.u.] | Voltage-regulator output              | State 3 in Fig. 1
$x_\mathrm{LL}$ | [p.u.] | Lead-lag state                        | State 4 in Fig. 1
$x_F$           | [p.u.] | Rate feedback state                   | State 5 in Fig. 1

#### Algebraic

Symbol          | Units  | Description                    | Note
----------------|--------|--------------------------------|------------------------
$e_V$           | [p.u.] | Voltage error                  |
$V_R$           | [p.u.] | Exciter field voltage          |
$V_\mathrm{FE}$ | [p.u.] | Exciter field-current feedback |
$E_\mathrm{fd}$ | [p.u.] | Field voltage                  | Published through `efd`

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
$I_\mathrm{fd}$  | [p.u.] | Machine field current                         | Signal port `ifd`
$V_\mathrm{ref}$ | [p.u.] | Voltage-control reference                     | Signal port `vref`
$V_S$            | [p.u.] | Stabilizer input signal                       | Signal port `vs`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`leadlag`](../../../../CommonMath.md#lead-lag), [`max`](../../../../CommonMath.md#maximum), [`qramp`](../../../../CommonMath.md#quadratic-ramp), [`ramp`](../../../../CommonMath.md#ramp).

The rectifier loading curve $f(I_N)$ is defined in
[Appendix A](#appendix-a-rectifier-loading).

The lower-limit rule $\text{awmin}$ is defined in
[Appendix B](#appendix-b-lower-limit-antiwindup).

```math
\begin{aligned}
  V_{\mathrm{comp},r} &= V_r + k_\mathrm{base}(R_C I_r - X_C I_i) \\
  V_{\mathrm{comp},i} &= V_i + k_\mathrm{base}(R_C I_i + X_C I_r) \\
  V_\mathrm{comp} &= \sqrt{V_{\mathrm{comp},r}^2 + V_{\mathrm{comp},i}^2} \\
  V_\mathrm{LL} &= \text{leadlag}(e_V, x_\mathrm{LL}; T_C, T_B) \\
  V_\mathrm{HV} &= \text{max}\left(K_A V_\mathrm{LL}, K_A K_\mathrm{LV}(V_\mathrm{LV} - E_\mathrm{fd})\right) \\
  V_N &= K_F E_\mathrm{fd} + (K_N - K_F)\,\text{ramp}(E_\mathrm{fd} - E_\mathrm{fdn}) \\
  V_F &= \dfrac{1}{T_F}(V_N - x_F)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_E + \text{awmin}\left(V_E, \dfrac{1}{T_E}(V_R - V_\mathrm{FE});\, 0\right) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(V_\mathrm{comp} - V_C) \\
  0 &= -\dot{V}_A + \text{antiwindup}\left(V_A, \dfrac{1}{T_A}(V_\mathrm{HV} - V_A);\, V_A^{\min}, V_A^{\max}\right) \\
  0 &= -\dot{x}_\mathrm{LL} + \dfrac{1}{T_B}(e_V - x_\mathrm{LL}) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_F}(V_N - x_F)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + V_\mathrm{ref} + V_S - V_C - V_F \\
  0 &= -V_R + K_R E_\mathrm{fd} V_A \\
  0 &= -V_\mathrm{FE} + K_E V_E + S_B\,\text{qramp}(V_E - S_A) + K_D I_\mathrm{fd} \\
  0 &= -E_\mathrm{fd} + V_E f\!\left(\dfrac{K_C I_\mathrm{fd}}{V_E}\right)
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
$I_\mathrm{fd}$  | [p.u.] | `ifd`  | Machine field current                         | 0.0
$V_S$            | [p.u.] | `vs`   | Stabilizer input signal                       | 0.0
$V_\mathrm{ref}$ | [p.u.] | `vref` | Voltage-control reference                     | 0.0
$V_E$            | [p.u.] | `ve`   | Alternator voltage behind commutation         |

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
  V_\mathrm{FE} &\leftarrow K_E V_E + S_B\,\text{qramp}(V_E - S_A) + K_D I_\mathrm{fd} \\
  V_{\mathrm{comp},i} &\leftarrow V_i + k_\mathrm{base}(R_C I_i + X_C I_r) \\
  V_{\mathrm{comp},r} &\leftarrow V_r + k_\mathrm{base}(R_C I_r - X_C I_i) \\
  V_\mathrm{comp} &\leftarrow \sqrt{V_{\mathrm{comp},r}^2 + V_{\mathrm{comp},i}^2} \\
  V_C &\leftarrow V_\mathrm{comp} \\
  V_N &\leftarrow K_F E_\mathrm{fd} + (K_N - K_F)\,\text{ramp}(E_\mathrm{fd} - E_\mathrm{fdn}) \\
  x_F &\leftarrow V_N \\
  V_F &\leftarrow 0 \\
  e_V &\leftarrow V_\mathrm{ref} + V_S - V_C - V_F \\
  x_\mathrm{LL} &\leftarrow e_V \\
  V_\mathrm{LL} &\leftarrow x_\mathrm{LL} \\
  V_\mathrm{HV} &\leftarrow \text{max}\left(K_A V_\mathrm{LL}, K_A K_\mathrm{LV}(V_\mathrm{LV} - E_\mathrm{fd})\right) \\
  V_A &\leftarrow \min\left(\max\left(V_\mathrm{HV}, V_A^{\min}\right), V_A^{\max}\right) \\
  V_R &\leftarrow K_R E_\mathrm{fd} V_A
\end{aligned}
```

A limited state starts within its limits.

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|----------------
`efd`   | [p.u.] | Field-voltage output                  | $E_\mathrm{fd}$
`ve`    | [p.u.] | Alternator voltage behind commutation | $V_E$
`vr`    | [p.u.] | Exciter field voltage                 | $V_R$
`vfe`   | [p.u.] | Exciter field-current feedback        | $V_\mathrm{FE}$

## Appendix A: Rectifier Loading

```math
\begin{aligned}
  f(I_N) =
    \begin{cases}
      1 & I_N \le 0 \\
      1 - \dfrac{I_N}{\sqrt{3}} & 0 < I_N \le \dfrac{\sqrt{3}}{4} \\
      \sqrt{\dfrac{3}{4} - I_N^2} & \dfrac{\sqrt{3}}{4} < I_N < \dfrac{3}{4} \\
      \sqrt{3}(1 - I_N) & \dfrac{3}{4} \le I_N \le 1 \\
      0 & I_N > 1
    \end{cases}
\end{aligned}
```

The model evaluates this curve with one smooth
[`clamp`](../../../../CommonMath.md#clamp) per mode.

## Appendix B: Lower-Limit Antiwindup

```math
\begin{aligned}
  \text{awmin}(x, f; \ell) =
    \begin{cases}
      f & x > \ell \\
      \text{max}(f, 0) & x \le \ell
    \end{cases}
\end{aligned}
```

The model evaluates this rule as
$\left[\text{above}(x; \ell) + (1 - \text{above}(x; \ell))\,\sigma(f)\right] f$ with the
smooth [`above`](../../../../CommonMath.md#above) and
[$\sigma$](../../../../CommonMath.md#logistic-function).
