# BASOEL2

BASOEL2 is a summation-point maximum excitation limiter. It limits the field
signal to a short-time, a medium-time and a continuous level in turn, and it
limits the ratio of terminal voltage to frequency.

## Notes

- $V_\mathrm{oel}$ is 0 when inactive and negative when limiting. It suits a
  summing junction.
- Each level $k$ has a timer $x_k$ that advances by 1 in $T_k$ seconds while
  the field signal is above the level, and returns at the same rate below it.
  The level is active while its timer is above 1, and the timer stops at 2.
- The timers replace the flags of the PowerWorld logic, which are latches. The
  time to limiting is the same. A level that was limiting for $T_k$ seconds
  clears after $T_k$ seconds below it, as in PowerWorld, and one that was
  limiting for a shorter time clears sooner. A timer that has not expired
  returns to 0 instead of keeping its value.
- PowerWorld also sets the output to 0 as soon as the field signal is below
  every active level. The model leaves this to the regulator, which returns to
  0 on a negative error.
- The factor 0.999 of the PowerWorld logic counts a field signal that is
  limited to a level as above it.
- $V_\mathrm{ref}$ only bounds the output. Attach `vref` to the voltage
  reference of the exciter, or leave it at 1. The terminal voltage is measured
  through a 1 ms lag.
- The rules $\text{clamp}_\mathrm{n}$ and $\text{antiwindup}_\mathrm{n}$ are
  defined in [Appendix A](#appendix-a-sharp-limits).

## Block Diagram

![BASOEL2 limiter block diagram](../../../../../docs/Figures/PhasorDynamics/BASOEL2/diagram.png)

Figure 1: BASOEL2 limiter model. Figure courtesy of the
[PowerWorld BASOEL2 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Over%20Excitation%20Limiter%20BASOEL2.htm).

## Model Parameters

Symbol                 | Units     | JSON      | Description                       | Typical Value | Note
-----------------------|-----------|-----------|-----------------------------------|---------------|-------------------------------------------------------------
$I_\mathrm{OEL}$       | [integer] | `OELFlag` | Over-excitation limiter flag      | 1             | 0: disabled, otherwise enabled
$I_\mathrm{VHz}$       | [integer] | `VHzFlag` | Volts-per-hertz limiter flag      | 1             | 0: disabled, otherwise enabled
$I_\mathrm{in}$        | [integer] | `OELIn`   | Limited signal                    | 1             | 0: field voltage, 1: field current, 2: exciter field current
$T_\mathrm{ROEL}$      | [s]       | `TRoel`   | Field signal filter time constant | 0.02          |
$K_P$                  | [p.u.]    | `Kp`      | Proportional gain                 | 0.1           |
$K_I$                  | [1/s]     | `Ki`      | Integral gain                     | 1.0           |
$I_{\mathrm{OEL}1}$    | [p.u.]    | `OEL1`    | Short-time level                  | 4.0           |
$T_{\mathrm{OEL}1}$    | [s]       | `OET1`    | Short-time duration               | 0.0           |
$I_{\mathrm{OEL}2}$    | [p.u.]    | `OEL2`    | Medium-time level                 | 3.4           |
$T_{\mathrm{OEL}2}$    | [s]       | `OET2`    | Medium-time duration              | 10.0          |
$I_{\mathrm{OEL}3}$    | [p.u.]    | `OEL3`    | Continuous level                  | 2.8           |
$T_{\mathrm{OEL}3}$    | [s]       | `OET3`    | Continuous-level duration         | 20.0          |
$T_\mathrm{RVHz}$      | [s]       | `TRVHz`   | Frequency filter time constant    | 0.02          |
$K_\mathrm{VHz}$       | [p.u.]    | `KVHz`    | Volts-per-hertz limit             | 1.1           |
$V_\mathrm{Hz}^{\min}$ | [p.u.]    | `VHzmin`  | Minimum voltage limit             | 0.9           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{ROEL}, T_{\mathrm{OEL}1}, T_\mathrm{RVHz}\} \\
  K_I, T_{\mathrm{OEL}2}, T_{\mathrm{OEL}3} &\ge 0 \\
  I_\mathrm{in} &\in \{0, 1, 2\} \\
  K_P &> 0 \\
  I_{\mathrm{OEL}1} &\ge I_{\mathrm{OEL}2} \ge I_{\mathrm{OEL}3} > 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  s_{\mathrm{in},k} &= \begin{cases} 1 & I_\mathrm{in} = k \\
  0 & \text{otherwise} \end{cases}, \quad k \in \{0, 1, 2\} \\
  s_\mathrm{OEL} &= \begin{cases} 1 & I_\mathrm{OEL} \ne 0 \\
  0 & \text{otherwise} \end{cases} \\
  s_\mathrm{VHz} &= \begin{cases} 1 & I_\mathrm{VHz} \ne 0 \\
  0 & \text{otherwise} \end{cases} \\
  T_1 &= T_{\mathrm{OEL}1} \\
  T_2 &= T_{\mathrm{OEL}1} + T_{\mathrm{OEL}2} \\
  T_3 &= T_{\mathrm{OEL}1} + T_{\mathrm{OEL}2} + T_{\mathrm{OEL}3} \\
  k_\mathrm{n} &= 15 \\
  T_M &= 10^{-3}
\end{aligned}
```

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|---------------------------------
`bus`  | Bus    | Known | Terminal bus voltage
`efd`  | Input  | Known | Machine field voltage
`ifd`  | Input  | Known | Machine field current
`vfe`  | Input  | Known | Exciter field-current signal
`freq` | Input  | Known | Bus frequency, absolute per unit
`vref` | Input  | Known | Exciter voltage reference
`voel` | Output | Known | Limiter output; required

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description                    | Note
----------------|--------|--------------------------------|-----------------------------------------
$I_F$           | [p.u.] | Filtered field signal          | State 1 in Fig. 1
$x_I$           | [p.u.] | Integral state                 | State 2 in Fig. 1
$f_M$           | [p.u.] | Filtered frequency             | State 3 in Fig. 1
$x_1$           | [p.u.] | Timer of the short-time level  | `OEL1Timer` in Fig. 1, per unit of $T_1$
$x_2$           | [p.u.] | Timer of the medium-time level | `OEL2Timer` in Fig. 1, per unit of $T_2$
$x_3$           | [p.u.] | Timer of the continuous level  | `OEL3Timer` in Fig. 1, per unit of $T_3$
$V_\mathrm{TF}$ | [p.u.] | Measured terminal voltage      |

#### Algebraic

Symbol           | Units  | Description                  | Note
-----------------|--------|------------------------------|--------------------------
$e_F$            | [p.u.] | Amplified field-signal error | Positive when limiting
$V_{\max}$       | [p.u.] | Upper limit of the regulator | Exciter voltage reference
$V_\mathrm{oel}$ | [p.u.] | Limiter output               | Published through `voel`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                           | Note
-----------------|--------|---------------------------------------|----------------------------------------------
$V_r$            | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$            | [p.u.] | Terminal voltage, imaginary component | Bus input
$E_\mathrm{fd}$  | [p.u.] | Machine field voltage                 | Signal port `efd`; Required when `OELIn` is 0
$I_\mathrm{fd}$  | [p.u.] | Machine field current                 | Signal port `ifd`; Required when `OELIn` is 1
$V_\mathrm{FE}$  | [p.u.] | Exciter field-current signal          | Signal port `vfe`; Required when `OELIn` is 2
$f$              | [p.u.] | Bus frequency, absolute per unit      | Signal port `freq`
$V_\mathrm{ref}$ | [p.u.] | Exciter voltage reference             | Signal port `vref`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum), [`ramp`](../../../../CommonMath.md#ramp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  u_F &= s_{\mathrm{in},0} E_\mathrm{fd} + s_{\mathrm{in},1} I_\mathrm{fd} + s_{\mathrm{in},2} V_\mathrm{FE} \\
  l_1 &= \sigma\left(k_\mathrm{n}(I_F - 0.999 I_{\mathrm{OEL}1})\right) \\
  l_2 &= \sigma\left(k_\mathrm{n}(I_F - 0.999 I_{\mathrm{OEL}2})\right) \\
  l_3 &= \sigma\left(k_\mathrm{n}(I_F - 0.999 I_{\mathrm{OEL}3})\right) \\
  a_1 &= \sigma\left(k_\mathrm{n}(x_1 - 0.99)\right) \\
  a_2 &= \sigma\left(k_\mathrm{n}(x_2 - 0.99)\right) \\
  a_3 &= \sigma\left(k_\mathrm{n}(x_3 - 0.99)\right) \\
  I_{\mathrm{ref}2} &= I_{\mathrm{OEL}1} + a_2(I_{\mathrm{OEL}2} - I_{\mathrm{OEL}1}) \\
  I_\mathrm{ref} &= I_{\mathrm{ref}2} + a_3(I_{\mathrm{OEL}3} - I_{\mathrm{ref}2}) \\
  g &= s_\mathrm{OEL}\left[1 - (1 - a_1)(1 - a_2)(1 - a_3)\right] \\
  V_\mathrm{PI} &= \text{min}\left(\text{ramp}(e_F + x_I), V_{\max}\right) \\
  V_\mathrm{Hz} &= s_\mathrm{VHz}\,\text{min}\left(\text{max}(K_\mathrm{VHz} f_M, V_\mathrm{Hz}^{\min}) - V_\mathrm{TF}, 0\right)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{I}_F + \dfrac{1}{T_\mathrm{ROEL}}(u_F - I_F) \\
  0 &= -\dot{x}_I + K_I\,\text{antiwindup}_\mathrm{n}(x_I, e_F;\, 0, V_{\max}) \\
  0 &= -\dot{f}_M + \dfrac{1}{T_\mathrm{RVHz}}(f - f_M) \\
  0 &= -\dot{x}_1 + \text{antiwindup}_\mathrm{n}\left(x_1, \dfrac{1}{T_1}(2 l_1 - 1);\, 0, 2\right) \\
  0 &= -\dot{x}_2 + \text{antiwindup}_\mathrm{n}\left(x_2, \dfrac{1}{T_2}(2 l_2 - 1);\, 0, 2\right) \\
  0 &= -\dot{x}_3 + \text{antiwindup}_\mathrm{n}\left(x_3, \dfrac{1}{T_3}(2 l_3 - 1);\, 0, 2\right) \\
  0 &= -\dot{V}_\mathrm{TF} + \dfrac{1}{T_M}(E_C - V_\mathrm{TF})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_F + K_P(I_F - I_\mathrm{ref}) \\
  0 &= -V_{\max} + V_\mathrm{ref} \\
  0 &= -V_\mathrm{oel} + V_\mathrm{Hz} - g V_\mathrm{PI}
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol           | Units  | JSON   | Description                      | Default
-----------------|--------|--------|----------------------------------|--------
$V_\mathrm{oel}$ | [p.u.] | `voel` | Limiter output                   |
$E_\mathrm{fd}$  | [p.u.] | `efd`  | Machine field voltage            | 0.0
$I_\mathrm{fd}$  | [p.u.] | `ifd`  | Machine field current            | 0.0
$V_\mathrm{FE}$  | [p.u.] | `vfe`  | Exciter field-current signal     | 0.0
$f$              | [p.u.] | `freq` | Bus frequency, absolute per unit | 1.0
$V_\mathrm{ref}$ | [p.u.] | `vref` | Exciter voltage reference        | 1.0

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
  u_F &\leftarrow s_{\mathrm{in},0} E_\mathrm{fd} + s_{\mathrm{in},1} I_\mathrm{fd} + s_{\mathrm{in},2} V_\mathrm{FE} \\
  I_F &\leftarrow u_F \\
  f_M &\leftarrow f \\
  V_\mathrm{TF} &\leftarrow E_C \\
  V_{\max} &\leftarrow V_\mathrm{ref} \\
  x_k &\leftarrow \begin{cases} 2.01 & l_k > 0.5 \\ -0.01 & \text{otherwise} \end{cases}, \quad k \in \{1, 2, 3\} \\
  a_3 &\leftarrow \sigma\left(k_\mathrm{n}(x_3 - 0.99)\right) \\
  a_2 &\leftarrow \sigma\left(k_\mathrm{n}(x_2 - 0.99)\right) \\
  I_{\mathrm{ref}2} &\leftarrow I_{\mathrm{OEL}1} + a_2(I_{\mathrm{OEL}2} - I_{\mathrm{OEL}1}) \\
  I_\mathrm{ref} &\leftarrow I_{\mathrm{ref}2} + a_3(I_{\mathrm{OEL}3} - I_{\mathrm{ref}2}) \\
  e_F &\leftarrow K_P(I_F - I_\mathrm{ref}) \\
  x_I &\leftarrow \begin{cases} -0.01 & K_I > 0 \text{ and } e_F < 0 \\ V_{\max} + 0.01 & K_I > 0 \text{ and } e_F > 0 \\ 0 & \text{otherwise} \end{cases}
\end{aligned}
```

## Monitors

Monitor     | Units  | Description                    | Note
------------|--------|--------------------------------|--------------------------
`voel`      | [p.u.] | Limiter output                 | $V_\mathrm{oel}$
`oelsens`   | [p.u.] | Filtered field signal          | $I_F$
`oel1timer` | [p.u.] | Timer of the short-time level  | $x_1$ (per unit of $T_1$)
`oel2timer` | [p.u.] | Timer of the medium-time level | $x_2$ (per unit of $T_2$)
`oel3timer` | [p.u.] | Timer of the continuous level  | $x_3$ (per unit of $T_3$)

## Appendix A: Sharp Limits

The limits use the CommonMath rules on arguments scaled by $k_\mathrm{n} = 15$,
which narrows the transition by the same factor:

```math
\begin{aligned}
  \text{clamp}_\mathrm{n}(x;\, a, b) &= \dfrac{1}{k_\mathrm{n}}\,\text{clamp}(k_\mathrm{n}x;\, k_\mathrm{n}a, k_\mathrm{n}b) \\
  \text{antiwindup}_\mathrm{n}(x, f;\, a, b) &= \dfrac{1}{k_\mathrm{n}}\,\text{antiwindup}(k_\mathrm{n}x, k_\mathrm{n}f;\, k_\mathrm{n}a, k_\mathrm{n}b)
\end{aligned}
```
