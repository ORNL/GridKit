# OEL1

OEL1 is an over-excitation limiter that lowers the voltage reference of the
exciter after a time-dependent overload of the field, and that limits the field
voltage at once when the field current passes its maximum.

## Notes

- $V_\mathrm{oel}$ is the bias of the voltage reference. It suits a summing
  junction, starts at 0, and stays at its value after an overload.
- $V_\mathrm{hard}$ is the hard limit of the field voltage. It suits a
  low-value gate at the output of the exciter and is $V^\mathrm{open}$ when
  inactive. Attach it to the `voel` input of an exciter that has such a gate.
- The timer advances at $1/\lvert T_\mathrm{pickup}\rvert$ per second, in
  proportion to the overload when $T_\mathrm{pickup} > 0$. It returns to 0
  within a few $T_\mathrm{reset}$ once the signal is below $I_\mathrm{reset}$.
- With `RunBack` at 0, the expired timer sets the hard limit to
  $I_\mathrm{cont}$. The signal then rests at $I_\mathrm{cont}$, so the timer
  returns only 1 % below it, and the limit remains until then.
- The generator trip and its delays `Tmax` and `Tset` are not included.
- The rules $\text{clamp}_\mathrm{n}$ and $\text{antiwindup}_\mathrm{n}$ are
  defined in [Appendix A](#appendix-a-sharp-limits).

## Block Diagram

![OEL1 limiter block diagram](../../../../../docs/Figures/PhasorDynamics/OEL1/diagram.png)

Figure 1: OEL1 limiter model. Figure courtesy of the
[PowerWorld OEL1 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Over%20Excitation%20Limiter%20OEL1.htm).

## Model Parameters

Symbol                 | Units     | JSON      | Description                              | Typical Value | Note
-----------------------|-----------|-----------|------------------------------------------|---------------|-----------------------------------------------------------------------------------------------
$I_\mathrm{fl}$        | [integer] | `Vfdflag` | Signal of the time-dependent limit       | 0             | 0: field current, 1: field voltage
$I_\mathrm{set}$       | [p.u.]    | `Ifdset`  | Pickup level of the time-dependent limit | 2.9           |
$I_\mathrm{fd}^{\max}$ | [p.u.]    | `Ifdmax`  | Field current that starts the hard limit | 3.6           | Zero or less applies $I_\mathrm{cont}$ as a permanent hard limit
$T_\mathrm{pickup}$    | [s]       | `Tpickup` | Timer setting                            | 5.0           | Positive: inverse time, delay at 1 p.u. above pickup; negative: definite time
$T_\mathrm{RB}$        | [s/p.u.]  | `RunBack` | Runback setting                          | 50.0          | Positive: inverse of the ramp rate; negative: bias in p.u.; 0: hard limit at $I_\mathrm{cont}$
$I_\mathrm{cont}$      | [p.u.]    | `Ifcont`  | Maximum continuous field current         | 2.75          |
$I_\mathrm{alarm}$     | [integer] | `Alarm`   | Alarm code                               | 0             | 0: limiter acts, positive: alarm only

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  I_\mathrm{fl} &\in \{0, 1\} \\
  T_\mathrm{pickup} &\ne 0 \\
  0 &< I_\mathrm{cont} \le I_\mathrm{set}
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
  s_E &= \begin{cases} 1 & I_\mathrm{fl} = 1 \\
  0 & \text{otherwise} \end{cases} \\
  s_A &= \begin{cases} 1 & I_\mathrm{alarm} = 0 \\
  0 & \text{otherwise} \end{cases} \\
  G_I &= \begin{cases} \dfrac{1}{T_\mathrm{pickup}} & T_\mathrm{pickup} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  G_D &= \begin{cases} -\dfrac{1}{T_\mathrm{pickup}} & T_\mathrm{pickup} < 0 \\
  0 & \text{otherwise} \end{cases} \\
  T_\mathrm{reset} &= 0.01 \\
  G_R &= \begin{cases} \dfrac{1}{T_\mathrm{RB}} & T_\mathrm{RB} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  G_F &= \begin{cases} \dfrac{1}{T_\mathrm{reset}} & T_\mathrm{RB} < 0 \\
  0 & \text{otherwise} \end{cases} \\
  s_0 &= \begin{cases} 1 & T_\mathrm{RB} = 0 \\
  0 & \text{otherwise} \end{cases} \\
  I_\mathrm{reset} &= (1 - 0.01 s_0)I_\mathrm{cont} \\
  I_\mathrm{hard} &= \begin{cases} I_\mathrm{fd}^{\max} & I_\mathrm{fd}^{\max} > 0 \\
  I_\mathrm{cont} & \text{otherwise} \end{cases} \\
  V^\mathrm{open} &= 100 \\
  T_\mathrm{hard} &= 10^{-3}
\end{aligned}
```

## Model Ports

Name    | Port   | Init  | Description
--------|--------|-------|----------------------------------------
`ifd`   | Input  | Known | Machine field current; required
`efd`   | Input  | Known | Machine field voltage
`voel`  | Output | Known | Bias of the voltage reference; required
`vhard` | Output | Known | Hard limit of the field voltage

## Model Variables

### Internal Variables

#### Differential

Symbol            | Units  | Description                     | Note
------------------|--------|---------------------------------|-----------------------------
$x_T$             | [p.u.] | Timer                           | Fraction of the allowed time
$V_\mathrm{oel}$  | [p.u.] | Bias of the voltage reference   | Published through `voel`
$V_\mathrm{hard}$ | [p.u.] | Hard limit of the field voltage | Published through `vhard`

#### Algebraic

None.

### External Variables

#### Differential

None.

#### Algebraic

Symbol          | Units  | Description           | Note
----------------|--------|-----------------------|------------------------------------------------
$I_\mathrm{fd}$ | [p.u.] | Machine field current | Signal port `ifd`
$E_\mathrm{fd}$ | [p.u.] | Machine field voltage | Signal port `efd`; Required when `Vfdflag` is 1

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`ramp`](../../../../CommonMath.md#ramp).

```math
\begin{aligned}
  u_F &= (1 - s_E)I_\mathrm{fd} + s_E E_\mathrm{fd} \\
  r_T &= G_I\,\text{ramp}(u_F - I_\mathrm{set}) + G_D\,\text{above}(u_F;\, I_\mathrm{set}) \\
  s_F &= \sigma\left(k_\mathrm{n}(u_F - I_\mathrm{reset})\right) \\
  s_T &= s_A\,\sigma\left(k_\mathrm{n}(x_T - 1)\right) \\
  s_H &= s_A\,\text{above}(I_\mathrm{fd};\, I_\mathrm{fd}^{\max}) \\
  s_C &= s_0 s_T
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_T + \text{antiwindup}_\mathrm{n}\left(x_T, r_T - \dfrac{1}{T_\mathrm{reset}}(1 - s_F)x_T;\, -1, 1.05\right) \\
  0 &= -\dot{V}_\mathrm{oel} + s_T\left[G_F(T_\mathrm{RB} - V_\mathrm{oel}) - G_R s_F\right] \\
  0 &= -\dot{V}_\mathrm{hard} + \dfrac{1}{T_\mathrm{hard}}\left[V^\mathrm{open} + s_C(I_\mathrm{cont} - V^\mathrm{open}) + (1 - s_C)s_H(I_\mathrm{hard} - V^\mathrm{open}) - V_\mathrm{hard}\right]
\end{aligned}
```

#### Algebraic

None.

### External Equations

None.

## Initialization

### Initial Values

Symbol            | Units  | JSON    | Description                     | Default
------------------|--------|---------|---------------------------------|--------
$V_\mathrm{oel}$  | [p.u.] | `voel`  | Bias of the voltage reference   |
$V_\mathrm{hard}$ | [p.u.] | `vhard` | Hard limit of the field voltage |
$I_\mathrm{fd}$   | [p.u.] | `ifd`   | Machine field current           | 0.0
$E_\mathrm{fd}$   | [p.u.] | `efd`   | Machine field voltage           | 0.0

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  x_T &\leftarrow 0
\end{aligned}
```

## Monitors

Monitor | Units  | Description                     | Note
--------|--------|---------------------------------|------------------
`voel`  | [p.u.] | Bias of the voltage reference   | $V_\mathrm{oel}$
`vhard` | [p.u.] | Hard limit of the field voltage | $V_\mathrm{hard}$
`timer` | [p.u.] | Timer                           | $x_T$

## Appendix A: Sharp Limits

The limits use the CommonMath rules on arguments scaled by $k_\mathrm{n} = 15$,
which narrows the transition by the same factor:

```math
\begin{aligned}
  \text{clamp}_\mathrm{n}(x;\, a, b) &= \dfrac{1}{k_\mathrm{n}}\,\text{clamp}(k_\mathrm{n}x;\, k_\mathrm{n}a, k_\mathrm{n}b) \\
  \text{antiwindup}_\mathrm{n}(x, f;\, a, b) &= \dfrac{1}{k_\mathrm{n}}\,\text{antiwindup}(k_\mathrm{n}x, k_\mathrm{n}f;\, k_\mathrm{n}a, k_\mathrm{n}b)
\end{aligned}
```
