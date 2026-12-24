# VAR2

VAR2 is the IEEE 421.5 type 2 var controller, a slow outer loop that moves the
voltage reference of an exciter until the machine reactive power meets its
reference.

## Notes

- The parameter `QREF` is replaced by the signal `qref`, which is the machine
  reactive power at rest.
- The output drives the `vref` input of the exciter.
- The controller logic is a smooth factor on the reactive power error. At zero
  the output keeps the integral part.
- A limiter counts as active once its signal passes its threshold by
  $\epsilon_\mathrm{lim}$: `vuel` rising above zero or its larger initial
  value, `voel` falling below its initial value. An unattached limiter is
  inactive.
- The stator current limiter status is not an input.
- A zero `VITmin` removes the terminal current condition.

## Block Diagram

![VAR2 var controller block diagram](../../../../../docs/Figures/PhasorDynamics/VAR2/diagram.png)

Figure 1: VAR2 var controller model. Figure courtesy of the
[PowerWorld VAR2 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Plant%20Controller%20VAR2.htm).

## Model Parameters

Symbol                        | Units    | JSON      | Description              | Typical Value | Note
------------------------------|----------|-----------|--------------------------|---------------|---------------
$S^\mathrm{rate}$             | [MVA]    | `mva`     | Machine power base       | 100.0         | Machine rating
$I_T^{\min}$                  | [p.u.]   | `VITmin`  | Minimum terminal current | 0.1           |
$V_T^{\min}$                  | [p.u.]   | `VVTmin`  | Minimum terminal voltage | 0.95          |
$V_T^{\max}$                  | [p.u.]   | `VVTmax`  | Maximum terminal voltage | 1.05          |
$K_\mathrm{Pvar}$             | [p.u.]   | `KPvar`   | Proportional gain        | 0.05          |
$K_\mathrm{Ivar}$             | [p.u./s] | `KIvar`   | Integral gain            | 0.1           |
$V_\mathrm{VAR}^\mathrm{lim}$ | [p.u.]   | `VVARLMT` | Output limit             | 0.1           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  S^\mathrm{rate} &> 0 \\
  I_T^{\min}, V_T^{\min}, K_\mathrm{Pvar}, K_\mathrm{Ivar} &\ge 0 \\
  V_T^{\min} &< V_T^{\max} \\
  K_\mathrm{Pvar} + K_\mathrm{Ivar} &> 0 \\
  V_\mathrm{VAR}^\mathrm{lim} &> 0
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{rate}} \\
  s_I &= \begin{cases} 1 & I_T^{\min} > 0 \\
  0 & I_T^{\min} = 0 \end{cases} \\
  G_I &= \begin{cases} \dfrac{1}{I_T^{\min}} & I_T^{\min} > 0 \\
  0 & I_T^{\min} = 0 \end{cases} \\
  \epsilon_\mathrm{lim} &= 0.025 \\
  s_\mathrm{uel} &= \begin{cases} 1 & \text{signal \texttt{vuel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  s_\mathrm{oel} &= \begin{cases} 1 & \text{signal \texttt{voel} attached} \\ 0 & \text{otherwise} \end{cases}
\end{aligned}
```

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|--------------------------------------------------------
`bus`  | Bus    | Known | Terminal bus voltage
`ir`   | Input  | Known | Machine terminal current, real component; required
`ii`   | Input  | Known | Machine terminal current, imaginary component; required
`vuel` | Input  | Known | Under-excitation limiter output
`voel` | Input  | Known | Over-excitation limiter output
`qref` | Input  | Known | Reactive power reference
`vref` | Output | Known | Exciter voltage reference output; required

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description    | Note
-------|--------|----------------|------------------
$x_I$  | [p.u.] | Integral state | State 1 in Fig. 1

#### Algebraic

Symbol           | Units  | Description               | Note
-----------------|--------|---------------------------|------------------------------------------
$Q_T$            | [p.u.] | Machine reactive power    | Positive when overexcited; component base
$V_\mathrm{ref}$ | [p.u.] | Exciter voltage reference | Published through `vref`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                                   | Note
-----------------|--------|-----------------------------------------------|--------------------------------
$V_r$            | [p.u.] | Terminal voltage, real component              | Bus input
$V_i$            | [p.u.] | Terminal voltage, imaginary component         | Bus input
$I_r$            | [p.u.] | Machine terminal current, real component      | Signal port `ir`; system base
$I_i$            | [p.u.] | Machine terminal current, imaginary component | Signal port `ii`; system base
$V_\mathrm{uel}$ | [p.u.] | Under-excitation limiter output               | Signal port `vuel`
$V_\mathrm{oel}$ | [p.u.] | Over-excitation limiter output                | Signal port `voel`
$Q^\mathrm{ref}$ | [p.u.] | Reactive power reference                      | Signal port `qref`; system base

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`below`](../../../../CommonMath.md#below), [`clamp`](../../../../CommonMath.md#clamp), [`inside`](../../../../CommonMath.md#inside).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  c_I &= 1 + s_I\left[\text{above}\left(G_I k_\mathrm{base}^2(I_r^2 + I_i^2);\, I_T^{\min}\right) - 1\right] \\
  c_V &= \text{inside}(E_C;\, V_T^{\min}, V_T^{\max}) \\
  c_\mathrm{U} &= 1 - s_\mathrm{uel}\,\text{above}(V_\mathrm{uel};\, V_\mathrm{uel}^\mathrm{act}) \\
  c_\mathrm{O} &= 1 - s_\mathrm{oel}\,\text{below}(V_\mathrm{oel};\, V_\mathrm{oel}^\mathrm{act}) \\
  s_\mathrm{var} &= c_I c_V c_\mathrm{U} c_\mathrm{O} \\
  V_\mathrm{err} &= s_\mathrm{var}(k_\mathrm{base}Q^\mathrm{ref} - Q_T) \\
  u_N &= \dfrac{1}{V_\mathrm{VAR}^\mathrm{lim}}(x_I + K_\mathrm{Pvar}V_\mathrm{err})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_I + K_\mathrm{Ivar}\,\text{antiwindup}(u_N, V_\mathrm{err};\, -1, 1)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -Q_T + k_\mathrm{base}(V_i I_r - V_r I_i) \\
  0 &= -V_\mathrm{ref} + V_\mathrm{ref}^\mathrm{init} + V_\mathrm{VAR}^\mathrm{lim}\,\text{clamp}(u_N;\, -1, 1)
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol           | Units  | JSON   | Description                                   | Default
-----------------|--------|--------|-----------------------------------------------|--------
$V_\mathrm{ref}$ | [p.u.] | `vref` | Exciter voltage reference output              |
$I_r$            | [p.u.] | `ir`   | Machine terminal current, real component      | 0.0
$I_i$            | [p.u.] | `ii`   | Machine terminal current, imaginary component | 0.0
$V_\mathrm{uel}$ | [p.u.] | `vuel` | Under-excitation limiter output               | 0.0
$V_\mathrm{oel}$ | [p.u.] | `voel` | Over-excitation limiter output                | 0.0
$Q^\mathrm{ref}$ | [p.u.] | `qref` | Reactive power reference                      | 0.0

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
  Q_T &\leftarrow k_\mathrm{base}(V_i I_r - V_r I_i) \\
  V_\mathrm{ref}^\mathrm{init} &\leftarrow V_\mathrm{ref} \\
  V_\mathrm{uel}^\mathrm{act} &\leftarrow \max(V_\mathrm{uel}, 0) + \epsilon_\mathrm{lim} \\
  V_\mathrm{oel}^\mathrm{act} &\leftarrow V_\mathrm{oel} - \epsilon_\mathrm{lim} \\
  x_I &\leftarrow 0
\end{aligned}
```

## Monitors

Monitor | Units  | Description                      | Note
--------|--------|----------------------------------|-----------------------
`vref`  | [p.u.] | Exciter voltage reference output | $V_\mathrm{ref}$
`qt`    | [p.u.] | Machine reactive power           | $Q_T$ (component base)
