# OEL4C

OEL4C is the IEEE 421.5 summation-point over-excitation limiter that keeps the
reactive power of the machine below a reference with a PI controller.

## Notes

- $V_\mathrm{oel}$ is 0 when inactive and negative when limiting. It suits a
  summing junction, not a low-value gate.
- The delay `TDelay` is a timer and must be 0, so the limiter acts as soon as
  the reference is exceeded.
- The reactive power is measured through a 1 ms lag.
- PowerWorld takes the maximum reactive power of the power flow when `Qref` is
  0. The model has no access to it and requires a positive `Qref`.
- The rules $\text{clamp}_\mathrm{n}$ and $\text{antiwindup}_\mathrm{n}$ are
  defined in [Appendix A](#appendix-a-sharp-limits).

## Block Diagram

![OEL4C limiter block diagram](../../../../../docs/Figures/PhasorDynamics/OEL4C/diagram.png)

Figure 1: OEL4C limiter model. Figure courtesy of the
[PowerWorld OEL4C model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Over%20Excitation%20Limiter%20OEL4C.htm).

## Model Parameters

Symbol             | Units    | JSON     | Description            | Typical Value | Note
-------------------|----------|----------|------------------------|---------------|---------------
$S^\mathrm{rate}$  | [MVA]    | `mva`    | Machine power base     | 100.0         | Machine rating
$Q^\mathrm{ref}$   | [p.u.]   | `Qref`   | Reactive-power limit   | 0.75          | Component base
$T_\mathrm{delay}$ | [s]      | `TDelay` | Delay of the limiter   | 0.0           | Must be 0
$K_P$              | [p.u.]   | `Kp`     | Proportional gain      | 0.1           |
$K_I$              | [p.u./s] | `Ki`     | Integral gain          | 0.1           |
$V^{\min}$         | [p.u.]   | `Vmin`   | Minimum limiter output | -0.2          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  S^\mathrm{rate} &> 0 \\
  T_\mathrm{delay}, K_P, K_I &\ge 0 \\
  Q^\mathrm{ref} &> 0 \\
  T_\mathrm{delay} &= 0 \\
  K_P + K_I &> 0 \\
  V^{\min} &< 0
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{rate}} \\
  T_Q &= 10^{-3}
\end{aligned}
```

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|--------------------------------------------------------
`bus`  | Bus    | Known | Terminal bus voltage
`ir`   | Input  | Known | Machine terminal current, real component; required
`ii`   | Input  | Known | Machine terminal current, imaginary component; required
`voel` | Output | Known | Over-excitation limiter output; required

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description             | Note
----------------|--------|-------------------------|------------------------------------------
$x_I$           | [p.u.] | Integral state          | State 1 in Fig. 1
$Q_\mathrm{TF}$ | [p.u.] | Measured reactive power | Positive when overexcited; component base

#### Algebraic

Symbol           | Units  | Description    | Note
-----------------|--------|----------------|-------------------------
$V_\mathrm{oel}$ | [p.u.] | Limiter output | Published through `voel`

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

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp).

```math
\begin{aligned}
  Q_\mathrm{err} &= Q^\mathrm{ref} - Q_\mathrm{TF} \\
  u_\mathrm{PI} &= x_I + K_P Q_\mathrm{err}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_I + K_I\,\text{antiwindup}_\mathrm{n}(u_\mathrm{PI}, Q_\mathrm{err};\, V^{\min}, 0) \\
  0 &= -\dot{Q}_\mathrm{TF} + \dfrac{1}{T_Q}\left[k_\mathrm{base}(V_i I_r - V_r I_i) - Q_\mathrm{TF}\right]
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_\mathrm{oel} + \text{clamp}_\mathrm{n}(u_\mathrm{PI};\, V^{\min}, 0)
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol           | Units  | JSON   | Description                                   | Default
-----------------|--------|--------|-----------------------------------------------|--------
$V_\mathrm{oel}$ | [p.u.] | `voel` | Over-excitation limiter output                |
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
  Q_\mathrm{TF} &\leftarrow k_\mathrm{base}(V_i I_r - V_r I_i) \\
  Q_\mathrm{err} &\leftarrow Q^\mathrm{ref} - Q_\mathrm{TF} \\
  x_I &\leftarrow \begin{cases} 0.01 - K_P Q_\mathrm{err} & K_I > 0 \\ 0 & K_I = 0 \end{cases}
\end{aligned}
```

## Monitors

Monitor | Units  | Description             | Note
--------|--------|-------------------------|---------------------------------
`voel`  | [p.u.] | Limiter output          | $V_\mathrm{oel}$
`qt`    | [p.u.] | Measured reactive power | $Q_\mathrm{TF}$ (component base)

## Appendix A: Sharp Limits

The limits use the CommonMath rules on arguments scaled by $k_\mathrm{n} = 15$,
which narrows the transition by the same factor:

```math
\begin{aligned}
  \text{clamp}_\mathrm{n}(x;\, a, b) &= \dfrac{1}{k_\mathrm{n}}\,\text{clamp}(k_\mathrm{n}x;\, k_\mathrm{n}a, k_\mathrm{n}b) \\
  \text{antiwindup}_\mathrm{n}(x, f;\, a, b) &= \dfrac{1}{k_\mathrm{n}}\,\text{antiwindup}(k_\mathrm{n}x, k_\mathrm{n}f;\, k_\mathrm{n}a, k_\mathrm{n}b)
\end{aligned}
```
