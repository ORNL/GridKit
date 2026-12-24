# PF2

PF2 is the IEEE 421.5 type 2 power factor controller, a slow outer loop that
moves the voltage reference of an exciter until the machine power factor meets
its reference.

## Notes

- The parameter `PFREFnorm` is replaced by the signal `pfref`, which is the
  normalized power factor of the machine at rest.
- The normalized power factor is $1 - \lvert P_T\rvert / S_T$ with the sign of
  the reactive power: 0 at unity power factor, positive when overexcited, and
  increasing with $Q_T$.
- The controller logic is a smooth factor on the power factor error. At zero
  the output keeps the integral part.
- The output drives the `vref` input of the exciter.
- The status of a limiter is the smooth factor of its signal: `vuel` rising
  above zero or its larger initial value, `voel` falling below its initial
  value, or `vscl` leaving its initial value, each by $\epsilon_\mathrm{lim}$.
  An unattached limiter is inactive.
- A zero `VITmin` removes the terminal current condition.

## Block Diagram

![PF2 power factor controller block diagram](../../../../../docs/Figures/PhasorDynamics/PF2/diagram.png)

Figure 1: PF2 power factor controller model. Figure courtesy of the
[PowerWorld PF2 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Plant%20Controller%20PF2.htm).

## Model Parameters

Symbol                       | Units    | JSON     | Description              | Typical Value | Note
-----------------------------|----------|----------|--------------------------|---------------|---------------
$S^\mathrm{rate}$            | [MVA]    | `mva`    | Machine power base       | 100.0         | Machine rating
$I_T^{\min}$                 | [p.u.]   | `VITmin` | Minimum terminal current | 0.1           |
$V_T^{\min}$                 | [p.u.]   | `VVTmin` | Minimum terminal voltage | 0.95          |
$V_T^{\max}$                 | [p.u.]   | `VVTmax` | Maximum terminal voltage | 1.05          |
$K_\mathrm{Ppf}$             | [p.u.]   | `KPpf`   | Proportional gain        | 0.1           |
$K_\mathrm{Ipf}$             | [p.u./s] | `KIpf`   | Integral gain            | 0.2           |
$V_\mathrm{PF}^\mathrm{lim}$ | [p.u.]   | `VPFLMT` | Output limit             | 0.1           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  S^\mathrm{rate} &> 0 \\
  I_T^{\min}, V_T^{\min}, K_\mathrm{Ppf}, K_\mathrm{Ipf} &\ge 0 \\
  V_T^{\min} &< V_T^{\max} \\
  K_\mathrm{Ppf} + K_\mathrm{Ipf} &> 0 \\
  V_\mathrm{PF}^\mathrm{lim} &> 0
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
  S^{\min} &= 0.01 \\
  s_\mathrm{uel} &= \begin{cases} 1 & \text{signal \texttt{vuel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  s_\mathrm{oel} &= \begin{cases} 1 & \text{signal \texttt{voel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  s_\mathrm{scl} &= \begin{cases} 1 & \text{signal \texttt{vscl} attached} \\ 0 & \text{otherwise} \end{cases}
\end{aligned}
```

## Model Ports

Name    | Port   | Init  | Description
--------|--------|-------|--------------------------------------------------------
`bus`   | Bus    | Known | Terminal bus voltage
`ir`    | Input  | Known | Machine terminal current, real component; required
`ii`    | Input  | Known | Machine terminal current, imaginary component; required
`vuel`  | Input  | Known | Under-excitation limiter output
`voel`  | Input  | Known | Over-excitation limiter output
`vscl`  | Input  | Known | Stator current limiter output
`pfref` | Input  | Known | Normalized power factor reference
`vref`  | Output | Known | Exciter voltage reference output; required

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description    | Note
-------|--------|----------------|------------------
$x_I$  | [p.u.] | Integral state | State 1 in Fig. 1

#### Algebraic

Symbol           | Units  | Description               | Note
-----------------|--------|---------------------------|------------------------------------------
$P_T$            | [p.u.] | Machine active power      | Component base
$Q_T$            | [p.u.] | Machine reactive power    | Positive when overexcited; component base
$V_\mathrm{ref}$ | [p.u.] | Exciter voltage reference | Published through `vref`

### External Variables

#### Differential

None.

#### Algebraic

Symbol                     | Units  | Description                                   | Note
---------------------------|--------|-----------------------------------------------|------------------------------
$V_r$                      | [p.u.] | Terminal voltage, real component              | Bus input
$V_i$                      | [p.u.] | Terminal voltage, imaginary component         | Bus input
$I_r$                      | [p.u.] | Machine terminal current, real component      | Signal port `ir`; system base
$I_i$                      | [p.u.] | Machine terminal current, imaginary component | Signal port `ii`; system base
$V_\mathrm{uel}$           | [p.u.] | Under-excitation limiter output               | Signal port `vuel`
$V_\mathrm{oel}$           | [p.u.] | Over-excitation limiter output                | Signal port `voel`
$V_\mathrm{scl}$           | [p.u.] | Stator current limiter output                 | Signal port `vscl`
$\mathrm{PF}^\mathrm{ref}$ | [p.u.] | Normalized power factor reference             | Signal port `pfref`

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`below`](../../../../CommonMath.md#below), [`clamp`](../../../../CommonMath.md#clamp), [`inside`](../../../../CommonMath.md#inside), [`outside`](../../../../CommonMath.md#outside), [`ramp`](../../../../CommonMath.md#ramp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  S_T &= \sqrt{P_T^2 + Q_T^2 + \left(S^{\min}\right)^2} \\
  P_\mathrm{abs} &= \text{ramp}(P_T) + \text{ramp}(-P_T) \\
  Q_\mathrm{abs} &= \text{ramp}(Q_T) + \text{ramp}(-Q_T) \\
  \mathrm{PF}_\mathrm{n} &= \dfrac{Q_T Q_\mathrm{abs}}{S_T(S_T + P_\mathrm{abs})} \\
  c_I &= 1 + s_I\left[\text{above}\left(G_I k_\mathrm{base}^2(I_r^2 + I_i^2);\, I_T^{\min}\right) - 1\right] \\
  c_V &= \text{inside}(E_C;\, V_T^{\min}, V_T^{\max}) \\
  c_\mathrm{U} &= 1 - s_\mathrm{uel}\,\text{above}(V_\mathrm{uel};\, V_\mathrm{uel}^\mathrm{act}) \\
  c_\mathrm{O} &= 1 - s_\mathrm{oel}\,\text{below}(V_\mathrm{oel};\, V_\mathrm{oel}^\mathrm{act}) \\
  c_\mathrm{S} &= 1 - s_\mathrm{scl}\,\text{outside}(V_\mathrm{scl};\, V_\mathrm{scl}^\mathrm{init} - \epsilon_\mathrm{lim}, V_\mathrm{scl}^\mathrm{init} + \epsilon_\mathrm{lim}) \\
  s_\mathrm{en} &= c_I c_V c_\mathrm{U} c_\mathrm{O} c_\mathrm{S} \\
  V_\mathrm{err} &= s_\mathrm{en}(\mathrm{PF}^\mathrm{ref} - \mathrm{PF}_\mathrm{n}) \\
  u_N &= \dfrac{1}{V_\mathrm{PF}^\mathrm{lim}}(x_I + K_\mathrm{Ppf}V_\mathrm{err})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_I + K_\mathrm{Ipf}\,\text{antiwindup}(u_N, V_\mathrm{err};\, -1, 1)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -P_T + k_\mathrm{base}(V_r I_r + V_i I_i) \\
  0 &= -Q_T + k_\mathrm{base}(V_i I_r - V_r I_i) \\
  0 &= -V_\mathrm{ref} + V_\mathrm{ref}^\mathrm{init} + V_\mathrm{PF}^\mathrm{lim}\,\text{clamp}(u_N;\, -1, 1)
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol                     | Units  | JSON    | Description                                   | Default
---------------------------|--------|---------|-----------------------------------------------|--------
$V_\mathrm{ref}$           | [p.u.] | `vref`  | Exciter voltage reference output              |
$I_r$                      | [p.u.] | `ir`    | Machine terminal current, real component      | 0.0
$I_i$                      | [p.u.] | `ii`    | Machine terminal current, imaginary component | 0.0
$V_\mathrm{uel}$           | [p.u.] | `vuel`  | Under-excitation limiter output               | 0.0
$V_\mathrm{oel}$           | [p.u.] | `voel`  | Over-excitation limiter output                | 0.0
$V_\mathrm{scl}$           | [p.u.] | `vscl`  | Stator current limiter output                 | 0.0
$\mathrm{PF}^\mathrm{ref}$ | [p.u.] | `pfref` | Normalized power factor reference             | 0.0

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
  P_T &\leftarrow k_\mathrm{base}(V_r I_r + V_i I_i) \\
  Q_T &\leftarrow k_\mathrm{base}(V_i I_r - V_r I_i) \\
  V_\mathrm{ref}^\mathrm{init} &\leftarrow V_\mathrm{ref} \\
  V_\mathrm{uel}^\mathrm{act} &\leftarrow \max(V_\mathrm{uel}, 0) + \epsilon_\mathrm{lim} \\
  V_\mathrm{oel}^\mathrm{act} &\leftarrow V_\mathrm{oel} - \epsilon_\mathrm{lim} \\
  V_\mathrm{scl}^\mathrm{init} &\leftarrow V_\mathrm{scl} \\
  x_I &\leftarrow 0
\end{aligned}
```

## Monitors

Monitor | Units  | Description                      | Note
--------|--------|----------------------------------|-----------------------
`vref`  | [p.u.] | Exciter voltage reference output | $V_\mathrm{ref}$
`xi`    | [p.u.] | Integral state                   | $x_I$
`qt`    | [p.u.] | Machine reactive power           | $Q_T$ (component base)
