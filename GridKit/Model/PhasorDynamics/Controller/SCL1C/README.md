# SCL1C

SCL1C is the IEEE 421.5-2016 summation-point stator current limiter. Above the
stator current limit, one PI controller lowers the excitation of an overexcited
machine and another raises the excitation of an underexcited machine.

## Notes

- $V_\mathrm{scl}$ is 0 when inactive, negative when limiting an overexcited
  machine, and positive when limiting an underexcited machine. It suits a
  summing junction.
- With `SW1` at 1, a negative $V_\mathrm{SCL}^{\min}$ delays the limiter,
  because the PI controllers rest at it and must travel to 0 first. With `SW1`
  at 2, their input is 0 while the limiter is inactive, so they start at 0.
- With `SW1` at 1, the reactive current must exceed $I_\mathrm{Qmin}$ in
  magnitude. With `SW1` at 2, the reactive power must exceed $V_\mathrm{db}$,
  and the PI controllers keep their value once the current is below its limit.
- The delay `TDSCL` is a timer and must be 0 when it is used, with `SW1` at 2
  and `SW2` at 0. The reactive power is measured through a 1 ms lag.
- PowerWorld lists the parameters of this model on the page of SCL2C.
- The rule $p$ raises a current to the exponent $K$ and keeps its sign.
- The rules $\text{clamp}_\mathrm{n}$ and $\text{antiwindup}_\mathrm{n}$ are
  defined in [Appendix A](#appendix-a-sharp-limits).

## Block Diagram

![SCL1C limiter block diagram](../../../../../docs/Figures/PhasorDynamics/SCL1C/diagram.png)

Figure 1: SCL1C limiter model. Figure courtesy of the
[PowerWorld SCL1C model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Stator%20Current%20Limiter:%20SCL1C.htm).

## Model Parameters

Symbol                  | Units      | JSON      | Description                       | Typical Value | Note
------------------------|------------|-----------|-----------------------------------|---------------|-----------------------------------------------------------------
$S^\mathrm{rate}$       | [MVA]      | `mva`     | Machine power base                | 100.0         | Machine rating
$I_\mathrm{SCL}^{\lim}$ | [p.u.]     | `ISCLim`  | Stator current limit              | 1.05          | Component base
$T_\mathrm{IT}$         | [s]        | `TIT`     | Stator-current time constant      | 0.005         |
$K$                     | [exponent] | `K`       | Exponent of the currents          | 1.0           |
$T_\mathrm{QSCL}$       | [s]        | `TQSL`    | Reactive-current time constant    | 0.0           |
$I_\mathrm{Qmin}$       | [p.u.]     | `IQmin`   | Dead band of the reactive current | 0.02          | Component base
$V_\mathrm{db}$         | [p.u.]     | `VSCLdb`  | Dead band of the reactive power   | 0.1           | Component base
$T_\mathrm{INV}$        | [s]        | `TINV`    | Inverse-time constant             | 10.0          |
$T_\mathrm{DSCL}$       | [s]        | `TDSCL`   | Fixed delay                       | 0.0           | Must be 0 when `SW1` is 2 and `SW2` is 0
$I_\mathrm{SW1}$        | [integer]  | `SW1`     | Reactive signal selector          | 1             | 1: reactive current (position A), 2: reactive power (position B)
$I_\mathrm{SW2}$        | [integer]  | `SW2`     | Delay selector                    | 1             | 0: fixed delay, otherwise inverse-time lag
$K_\mathrm{POEX}$       | [p.u.]     | `KPoex`   | Overexcited proportional gain     | 0.1           |
$K_\mathrm{IOEX}$       | [p.u./s]   | `KIoex`   | Overexcited integral gain         | 0.1           |
$K_\mathrm{PUEX}$       | [p.u.]     | `KPuex`   | Underexcited proportional gain    | 0.1           |
$K_\mathrm{IUEX}$       | [p.u./s]   | `KIuex`   | Underexcited integral gain        | 0.1           |
$V_\mathrm{SCL}^{\max}$ | [p.u.]     | `VSCLmax` | Maximum PI controller output      | 0.2           |
$V_\mathrm{SCL}^{\min}$ | [p.u.]     | `VSCLmin` | Minimum PI controller output      | -0.1          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{IT}, T_\mathrm{QSCL}, T_\mathrm{INV}\} \\
  S^\mathrm{rate} &> 0 \\
  I_\mathrm{Qmin}, V_\mathrm{db}, T_\mathrm{DSCL}, K_\mathrm{POEX}, K_\mathrm{IOEX}, K_\mathrm{PUEX}, K_\mathrm{IUEX} &\ge 0 \\
  I_\mathrm{SW1} &\in \{1, 2\} \\
  T_\mathrm{DSCL} &= 0 \quad \text{if } I_\mathrm{SW1} = 2 \text{ and } I_\mathrm{SW2} = 0 \\
  I_\mathrm{SCL}^{\lim}, K &> 0 \\
  K_\mathrm{POEX} + K_\mathrm{IOEX}, K_\mathrm{PUEX} + K_\mathrm{IUEX} &> 0 \\
  V_\mathrm{SCL}^{\min} \le 0 &< V_\mathrm{SCL}^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{rate}} \\
  s_Q &= \begin{cases} 1 & I_\mathrm{SW1} = 2 \\
  0 & \text{otherwise} \end{cases} \\
  s_\mathrm{inv} &= \begin{cases} 1 & I_\mathrm{SW2} \ne 0 \\
  0 & \text{otherwise} \end{cases} \\
  I_{\min} &= 10^{-3} \\
  T_Q &= 10^{-3}
\end{aligned}
```

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|--------------------------------------------------------
`bus`  | Bus    | Known | Terminal bus voltage
`ir`   | Input  | Known | Machine terminal current, real component; required
`ii`   | Input  | Known | Machine terminal current, imaginary component; required
`vscl` | Output | Known | Stator current limiter output; required

## Model Variables

### Internal Variables

#### Differential

Symbol            | Units  | Description                 | Note
------------------|--------|-----------------------------|---------------------------------------------
$I_Q$             | [p.u.] | Filtered reactive current   | State 1 in Fig. 1; positive when overexcited
$I_T$             | [p.u.] | Filtered stator current     | State 2 in Fig. 1; component base
$I_\mathrm{TINV}$ | [p.u.] | Inverse-time stator current | State 3 in Fig. 1; component base
$x_\mathrm{O}$    | [p.u.] | Overexcited integral state  | State 4 in Fig. 1
$x_\mathrm{U}$    | [p.u.] | Underexcited integral state | State 5 in Fig. 1
$Q_\mathrm{TF}$   | [p.u.] | Measured reactive power     | Component base

#### Algebraic

Symbol           | Units  | Description                       | Note
-----------------|--------|-----------------------------------|-------------------------
$e_\mathrm{O}$   | [p.u.] | Overexcited error                 | Positive when limiting
$e_\mathrm{U}$   | [p.u.] | Underexcited error                | Positive when limiting
$V_\mathrm{O}$   | [p.u.] | Overexcited PI controller output  |
$V_\mathrm{U}$   | [p.u.] | Underexcited PI controller output |
$V_\mathrm{scl}$ | [p.u.] | Limiter output                    | Published through `vscl`

### External Variables

#### Differential

None.

#### Algebraic

Symbol | Units  | Description                                   | Note
-------|--------|-----------------------------------------------|------------------------------
$V_r$  | [p.u.] | Terminal voltage, real component              | Bus input
$V_i$  | [p.u.] | Terminal voltage, imaginary component         | Bus input
$I_r$  | [p.u.] | Machine terminal current, real component      | Signal port `ir`; system base
$I_i$  | [p.u.] | Machine terminal current, imaginary component | Signal port `ii`; system base

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`min`](../../../../CommonMath.md#minimum).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  y_Q &= p(I_Q) \\
  I_\mathrm{SCLerr} &= p(I_T) - I_\mathrm{SCL}^{\lim} \\
  s_L &= \text{above}\left((1 - s_\mathrm{inv})I_\mathrm{SCLerr} + s_\mathrm{inv}(I_\mathrm{TINV} - I_\mathrm{SCL}^{\lim});\, 0\right) \\
  u_\mathrm{O} &= K_\mathrm{POEX} e_\mathrm{O} + x_\mathrm{O} \\
  u_\mathrm{U} &= K_\mathrm{PUEX} e_\mathrm{U} + x_\mathrm{U}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{I}_Q + \dfrac{1}{T_\mathrm{QSCL}}\left[\dfrac{k_\mathrm{base}}{E_C}(V_i I_r - V_r I_i) - I_Q\right] \\
  0 &= -\dot{I}_T + \dfrac{1}{T_\mathrm{IT}}\left[\sqrt{k_\mathrm{base}^2\left(I_r^2 + I_i^2\right) + I_{\min}^2} - I_T\right] \\
  0 &= -\dot{I}_\mathrm{TINV} + \dfrac{1}{T_\mathrm{INV}}\left[\sqrt{k_\mathrm{base}^2\left(I_r^2 + I_i^2\right) + I_{\min}^2} - I_\mathrm{TINV}\right] \\
  0 &= -\dot{x}_\mathrm{O} + K_\mathrm{IOEX}\,\text{antiwindup}_\mathrm{n}(u_\mathrm{O}, e_\mathrm{O};\, V_\mathrm{SCL}^{\min}, V_\mathrm{SCL}^{\max}) \\
  0 &= -\dot{x}_\mathrm{U} + K_\mathrm{IUEX}\,\text{antiwindup}_\mathrm{n}(u_\mathrm{U}, e_\mathrm{U};\, V_\mathrm{SCL}^{\min}, V_\mathrm{SCL}^{\max}) \\
  0 &= -\dot{Q}_\mathrm{TF} + \dfrac{1}{T_Q}\left[k_\mathrm{base}(V_i I_r - V_r I_i) - Q_\mathrm{TF}\right]
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_\mathrm{O} + (1 - s_Q)\,\text{min}(y_Q - I_\mathrm{Qmin}, I_\mathrm{SCLerr}) + s_Q s_L I_\mathrm{SCLerr}\,\text{above}(Q_\mathrm{TF};\, V_\mathrm{db}) \\
  0 &= -e_\mathrm{U} + (1 - s_Q)\,\text{min}(-y_Q - I_\mathrm{Qmin}, I_\mathrm{SCLerr}) + s_Q s_L I_\mathrm{SCLerr}\,\text{above}(-Q_\mathrm{TF};\, V_\mathrm{db}) \\
  0 &= -V_\mathrm{O} + \text{clamp}_\mathrm{n}(u_\mathrm{O};\, 0, V_\mathrm{SCL}^{\max}) \\
  0 &= -V_\mathrm{U} + \text{clamp}_\mathrm{n}(u_\mathrm{U};\, 0, V_\mathrm{SCL}^{\max}) \\
  0 &= -V_\mathrm{scl} + V_\mathrm{U} - V_\mathrm{O}
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol           | Units  | JSON   | Description                                   | Default
-----------------|--------|--------|-----------------------------------------------|--------
$V_\mathrm{scl}$ | [p.u.] | `vscl` | Stator current limiter output                 |
$I_r$            | [p.u.] | `ir`   | Machine terminal current, real component      | 0.0
$I_i$            | [p.u.] | `ii`   | Machine terminal current, imaginary component | 0.0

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
  I_Q &\leftarrow \dfrac{k_\mathrm{base}}{E_C}(V_i I_r - V_r I_i) \\
  I_T &\leftarrow \sqrt{k_\mathrm{base}^2\left(I_r^2 + I_i^2\right) + I_{\min}^2} \\
  I_\mathrm{TINV} &\leftarrow \sqrt{k_\mathrm{base}^2\left(I_r^2 + I_i^2\right) + I_{\min}^2} \\
  Q_\mathrm{TF} &\leftarrow k_\mathrm{base}(V_i I_r - V_r I_i) \\
  I_\mathrm{SCLerr} &\leftarrow p(I_T) - I_\mathrm{SCL}^{\lim} \\
  s_L &\leftarrow \text{above}\left((1 - s_\mathrm{inv})I_\mathrm{SCLerr} + s_\mathrm{inv}(I_\mathrm{TINV} - I_\mathrm{SCL}^{\lim});\, 0\right) \\
  y_Q &\leftarrow p(I_Q) \\
  e_\mathrm{O} &\leftarrow (1 - s_Q)\,\text{min}(y_Q - I_\mathrm{Qmin}, I_\mathrm{SCLerr}) + s_Q s_L I_\mathrm{SCLerr}\,\text{above}(Q_\mathrm{TF};\, V_\mathrm{db}) \\
  e_\mathrm{U} &\leftarrow (1 - s_Q)\,\text{min}(-y_Q - I_\mathrm{Qmin}, I_\mathrm{SCLerr}) + s_Q s_L I_\mathrm{SCLerr}\,\text{above}(-Q_\mathrm{TF};\, V_\mathrm{db}) \\
  x_\mathrm{O} &\leftarrow \begin{cases} V_\mathrm{SCL}^{\min} - 0.01 - K_\mathrm{POEX} e_\mathrm{O} & K_\mathrm{IOEX} > 0 \text{ and } (s_Q = 0 \text{ or } e_\mathrm{O} < -10^{-5}) \\ 0 & \text{otherwise} \end{cases} \\
  u_\mathrm{O} &\leftarrow K_\mathrm{POEX} e_\mathrm{O} + x_\mathrm{O} \\
  V_\mathrm{O} &\leftarrow \text{clamp}_\mathrm{n}(u_\mathrm{O};\, 0, V_\mathrm{SCL}^{\max}) \\
  x_\mathrm{U} &\leftarrow \begin{cases} V_\mathrm{SCL}^{\min} - 0.01 - K_\mathrm{PUEX} e_\mathrm{U} & K_\mathrm{IUEX} > 0 \text{ and } (s_Q = 0 \text{ or } e_\mathrm{U} < -10^{-5}) \\ 0 & \text{otherwise} \end{cases} \\
  u_\mathrm{U} &\leftarrow K_\mathrm{PUEX} e_\mathrm{U} + x_\mathrm{U} \\
  V_\mathrm{U} &\leftarrow \text{clamp}_\mathrm{n}(u_\mathrm{U};\, 0, V_\mathrm{SCL}^{\max})
\end{aligned}
```

## Monitors

Monitor | Units  | Description                       | Note
--------|--------|-----------------------------------|-----------------------
`vscl`  | [p.u.] | Limiter output                    | $V_\mathrm{scl}$
`voex`  | [p.u.] | Overexcited PI controller output  | $V_\mathrm{O}$
`vuex`  | [p.u.] | Underexcited PI controller output | $V_\mathrm{U}$
`it`    | [p.u.] | Filtered stator current           | $I_T$ (component base)

## Appendix A: Sharp Limits

The limits use the CommonMath rules on arguments scaled by $k_\mathrm{n} = 15$,
which narrows the transition by the same factor:

```math
\begin{aligned}
  \text{clamp}_\mathrm{n}(x;\, a, b) &= \dfrac{1}{k_\mathrm{n}}\,\text{clamp}(k_\mathrm{n}x;\, k_\mathrm{n}a, k_\mathrm{n}b) \\
  \text{antiwindup}_\mathrm{n}(x, f;\, a, b) &= \dfrac{1}{k_\mathrm{n}}\,\text{antiwindup}(k_\mathrm{n}x, k_\mathrm{n}f;\, k_\mathrm{n}a, k_\mathrm{n}b)
\end{aligned}
```
