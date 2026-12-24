# PF1

PF1 is the IEEE 421.5 type 1 power factor controller with its voltage adjuster,
a slow outer loop that ramps the voltage reference of an exciter until the
machine power factor meets its reference within a band.

## Notes

- The parameter `PFREFnorm` is replaced by the signal `pfref`, which is the
  normalized power factor of the machine at rest.
- The normalized power factor is $1 - \lvert P_T\rvert / S_T$ with the sign of
  the reactive power: 0 at unity power factor, positive when overexcited, and
  increasing with $Q_T$.
- The pulse generator and the delay of the controller logic are functions of
  time. The model requires `VADJF` = true, which bypasses the pulse generator,
  and `TPFC` = 0. `Ton` and `Toff` are not used.
- The controller logic is a smooth factor on the ramp rate. At zero the output
  stays at its value.
- The output drives the `vref` input of the exciter.
- The status of a limiter is the smooth factor of its signal: `vuel` rising
  above zero or its larger initial value, `voel` falling below its initial
  value, or `vscl` leaving its initial value, each by $\epsilon_\mathrm{lim}$.
  An unattached limiter is inactive.
- A zero `VITmin` removes the terminal current condition.

## Block Diagram

![PF1 power factor controller block diagram](../../../../../docs/Figures/PhasorDynamics/PF1/diagram.png)

Figure 1: PF1 power factor controller model. Figure courtesy of the
[PowerWorld PF1 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Plant%20Controller%20PF1.htm).

## Model Parameters

Symbol                         | Units     | JSON      | Description                         | Typical Value | Note
-------------------------------|-----------|-----------|-------------------------------------|---------------|-------------------
$S^\mathrm{rate}$              | [MVA]     | `mva`     | Machine power base                  | 100.0         | Machine rating
$s_\mathrm{ADJ}$               | [boolean] | `VADJF`   | Bypass of the pulse generator       | `true`        | Must be true
$T_\mathrm{slew}$              | [s]       | `Tslew`   | Travel time of the voltage adjuster | 300.0         | Between its limits
$V_\mathrm{ref}^{\max}$        | [p.u.]    | `VREFmax` | Maximum voltage reference           | 1.1           |
$V_\mathrm{ref}^{\min}$        | [p.u.]    | `VREFmin` | Minimum voltage reference           | 0.9           |
$T_\mathrm{on}$                | [s]       | `Ton`     | On time of the pulse generator      | 0.0           | Not used
$T_\mathrm{off}$               | [s]       | `Toff`    | Off time of the pulse generator     | 0.0           | Not used
$I_T^{\min}$                   | [p.u.]    | `VITmin`  | Minimum terminal current            | 0.1           |
$V_T^{\min}$                   | [p.u.]    | `VVTmin`  | Minimum terminal voltage            | 0.95          |
$V_T^{\max}$                   | [p.u.]    | `VVTmax`  | Maximum terminal voltage            | 1.05          |
$V_{\mathrm{PFC}}^\mathrm{BW}$ | [p.u.]    | `VPFC_BW` | Half-width of the power factor band | 0.02          |
$T_{\mathrm{PFC}}$             | [s]       | `TPFC`    | Delay of the controller logic       | 0.0           | Must be 0

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{slew}\} \\
  S^\mathrm{rate} &> 0 \\
  T_\mathrm{on}, T_\mathrm{off}, I_T^{\min}, V_T^{\min}, V_{\mathrm{PFC}}^\mathrm{BW}, T_{\mathrm{PFC}} &\ge 0 \\
  s_\mathrm{ADJ} &\in \{0, 1\} \\
  V_T^{\min} &< V_T^{\max} \\
  V_\mathrm{ref}^{\min} &< V_\mathrm{ref}^{\max} \\
  s_\mathrm{ADJ} &= 1 \\
  T_{\mathrm{PFC}} &= 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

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
  k_\mathrm{n} &= 15 \\
  K_\mathrm{slew} &= \dfrac{1}{T_\mathrm{slew}}\left(V_\mathrm{ref}^{\max} - V_\mathrm{ref}^{\min}\right) \\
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

Symbol           | Units  | Description               | Note
-----------------|--------|---------------------------|--------------------------------------------
$V_\mathrm{ref}$ | [p.u.] | Exciter voltage reference | State 1 in Fig. 1; published through `vref`

#### Algebraic

Symbol | Units  | Description            | Note
-------|--------|------------------------|------------------------------------------
$P_T$  | [p.u.] | Machine active power   | Component base
$Q_T$  | [p.u.] | Machine reactive power | Positive when overexcited; component base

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

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`below`](../../../../CommonMath.md#below), [`inside`](../../../../CommonMath.md#inside), [`outside`](../../../../CommonMath.md#outside), [`ramp`](../../../../CommonMath.md#ramp).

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
  e &= \mathrm{PF}^\mathrm{ref} - \mathrm{PF}_\mathrm{n} \\
  d &= s_\mathrm{en}\left[\text{above}(e;\, V_{\mathrm{PFC}}^\mathrm{BW}) - \text{below}(e;\, -V_{\mathrm{PFC}}^\mathrm{BW})\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_\mathrm{ref} + K_\mathrm{slew}\,\text{antiwindup}(k_\mathrm{n} V_\mathrm{ref}, d;\, k_\mathrm{n} V_\mathrm{ref}^{\min}, k_\mathrm{n} V_\mathrm{ref}^{\max})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -P_T + k_\mathrm{base}(V_r I_r + V_i I_i) \\
  0 &= -Q_T + k_\mathrm{base}(V_i I_r - V_r I_i)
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
  V_\mathrm{uel}^\mathrm{act} &\leftarrow \max(V_\mathrm{uel}, 0) + \epsilon_\mathrm{lim} \\
  V_\mathrm{oel}^\mathrm{act} &\leftarrow V_\mathrm{oel} - \epsilon_\mathrm{lim} \\
  V_\mathrm{scl}^\mathrm{init} &\leftarrow V_\mathrm{scl}
\end{aligned}
```

## Monitors

Monitor | Units  | Description                      | Note
--------|--------|----------------------------------|-----------------------
`vref`  | [p.u.] | Exciter voltage reference output | $V_\mathrm{ref}$
`qt`    | [p.u.] | Machine reactive power           | $Q_T$ (component base)
