# REGCA

REGCA is a first-generation WECC renewable generator/converter model for
inverter-coupled resources.

## Notes

None.

## Block Diagram

![REGCA generator/converter block diagram](../../../../../docs/Figures/PhasorDynamics_REGCA_Diagram.png)

Figure 1: REGCA generator/converter model. Figure courtesy of the
[PowerWorld REGC_A model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Machine%20Model%20REGC_A.htm).

## Model Parameters

Symbol                 | Units    | JSON     | Description                                   | Typical Value | Note
-----------------------|----------|----------|-----------------------------------------------|---------------|--------------------------------------------------------
$S^\mathrm{base}$      | [MVA]    | `mva`    | REGCA component power base                    | 100.0         |
$T_\mathrm{g}$         | [s]      | `Tg`     | Converter current-control lag time constant   | 0.02          |
$T_M$                  | [s]      | `TM`     | Terminal voltage sensor time constant         | 0.02          | Source label: `Tfltr`
$R_q^{\max}$           | [p.u./s] | `Rqmax`  | Reactive-current recovery positive rate limit | 999.0         | Source label: `Iqrmax`; disabled when $R_q^{\max}\le 0$
$R_q^{\min}$           | [p.u./s] | `Rqmin`  | Reactive-current recovery negative rate limit | -999.0        | Source label: `Iqrmin`; disabled when $R_q^{\min}\ge 0$
$R_p^{\max}$           | [p.u./s] | `Rpmax`  | Active-current magnitude recovery rate limit  | 999.0         | Source label: `rrpwr`; must be nonnegative
$s_L$                  | [binary] | `sL`     | LVPL switch                                   | 1             | Source label: `LPVLSW`
$I_{L1}$               | [p.u.]   | `IL1`    | LVPL upper-current ceiling                    | 1.1           | Source label: `LVPL1`
$V_{L0}$               | [p.u.]   | `VL0`    | LVPL zero-crossing voltage                    | 0.4           | Source label: `zerox`
$V_{L1}$               | [p.u.]   | `VL1`    | LVPL upper breakpoint voltage                 | 0.9           | Source label: `brkpt`
$V_{A0}$               | [p.u.]   | `VA0`    | LVACM lower breakpoint voltage                | 0.4           | Source label: `LVPnt0`
$V_{A1}$               | [p.u.]   | `VA1`    | LVACM upper breakpoint voltage                | 0.9           | Source label: `LVPnt1`
$V_\mathrm{hv}^{\max}$ | [p.u.]   | `Vhvmax` | Terminal-voltage ceiling                      | 1.2           | Source label: `VLim`
$Q^{\min}$             | [p.u.]   | `Qmin`   | Case-file compatibility field                 |               | Optional; accepted but unused
$K_\mathrm{hv}$        | [p.u.]   | `Khv`    | Case-file compatibility field                 |               | Optional; accepted but unused
$X_\mathrm{e}$         | [p.u.]   | `Xe`     | Case-file compatibility field                 |               | Optional; accepted but unused

Omitted parameters default to 0 unless noted.

### Parameter Validation

A valid REGCA parameter set must satisfy the following conditions:

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T)
    \quad T\in\{T_\mathrm{g},T_M\} \\
  S^\mathrm{base}
    &> 0 \\
  R_p^{\max}
    &\ge 0 \\
  I_{L1}
    &\ge 0 \\
  K_L
    &> 0 \\
  s_L
    &\in \{0,1\} \\
  0
    &\le V_{L0} < V_{L1} \\
  0
    &\le V_{A0} < V_{A1} < V_\mathrm{hv}^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a warning,
every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  s_L^\mathrm{off}
    &= 1 - s_L \\
  k_\mathrm{base}
    &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  K_L
    &= 100
\end{aligned}
```

The fixed slope $K_L$ [p.u./p.u.] approximates the unbounded LVPL
characteristic above $V_{L1}$.

## Model Ports

Name       | Port   | Description
-----------|--------|------------
`bus`      | Bus    | Terminal bus voltage
`ipcmd`    | Input  | Optional active current command
`iqcmd`    | Input  | Optional reactive current command
`trip`     | Input  | Optional breaker trip command, constant when unconnected
`ir`       | Output | Real terminal current
`ii`       | Output | Imaginary terminal current
`pbranch`  | Output | Branch active power
`qbranch`  | Output | Branch reactive power

## Model Variables

### Internal Variables

#### Differential

Symbol                | Units  | Description               | Note
----------------------|--------|---------------------------|------
$V_M$                 | [p.u.] | Filtered terminal voltage | State 3 in Fig. 1
$I_q$                 | [p.u.] | Reactive-current state    | State 1 in Fig. 1 before the `-1` block; component base
$I_p$                 | [p.u.] | Active-current state      | State 2 in Fig. 1; component base

#### Algebraic

Symbol               | Units  | Description                                                           | Note
---------------------|--------|-----------------------------------------------------------------------|----------------------------------
$V_T$                | [p.u.] | Terminal voltage magnitude                                            |
$I_r$                | [p.u.] | Branch-current real component                                         | System base
$I_i$                | [p.u.] | Branch-current imaginary component                                    | System base
$I_q^\mathrm{extra}$ | [p.u.] | Extra inductive current from high-voltage reactive current management | Component base
$I_L$                | [p.u.] | LVPL upper-limit current curve                                        | Component base; function of $V_M$
$P^\mathrm{br}$      | [p.u.] | Branch active power                                                   | System base
$Q^\mathrm{br}$      | [p.u.] | Branch reactive power                                                 | System base

### External Variables

#### Differential
None.

#### Algebraic

Symbol             | Units  | Description                                                      | Note
-------------------|--------|------------------------------------------------------------------|------------------------------------------
$V_r$              | [p.u.] | Terminal voltage, real component                                 | Bus input
$V_i$              | [p.u.] | Terminal voltage, imaginary component                            | Bus input
$I_p^\mathrm{cmd}$ | [p.u.] | Active-current command in the terminal-voltage reference frame   | Optional signal port `ipcmd`; system base
$I_q^\mathrm{cmd}$ | [p.u.] | Reactive-current command in the terminal-voltage reference frame | Optional signal port `iqcmd`; system base
$s$                | [-]    | Breaker trip command                                             | `trip`

## Model Equations

The trip command $s$ ranges from 0 (closed) to 1 (open). The closed weight is $u = 1 - s$.

Smooth functions: [`clamp`](../../../../CommonMath.md#clamp), [`linseg`](../../../../CommonMath.md#linear-segment), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum), [`ramp`](../../../../CommonMath.md#ramp).

Define the current rates before limiting and the active-current rate after
[`rrpwr`](#appendix-a-rrpwr).

```math
\begin{aligned}
  f_q &= \dfrac{k_\mathrm{base} I_q^\mathrm{cmd} - I_q}{T_\mathrm{g}} \\
  f_p &= \dfrac{k_\mathrm{base} I_p^\mathrm{cmd} - I_p}{T_\mathrm{g}} \\
  f_p^{\lim} &= \text{rrpwr}(I_p, f_p; R_p^{\max})
\end{aligned}
```

With LVPL enabled, the filtered voltage $V_M$ sets the upper limit $I_L$ on
active current $I_p$. When $I_p$ reaches that limit, [`awmax`](#appendix-b-awmax)
caps $\dot I_p$ at $\dot I_L$.

The initial sign of $Q^\mathrm{br}$ sets the reactive-current rate limit. Values within tolerance of zero leave the rate unrestricted.

### Internal Equations


#### Differential

```math
\begin{aligned}
  0 &= -\dot V_M + \dfrac{1}{T_M} (V_T - V_M) \\
  0 &= -\dot I_q +
    \begin{cases}
      \text{min}(f_q, R_q^{\max})
        & Q^\mathrm{br} > 0 \land R_q^{\max} > 0 \\
      \text{max}(f_q, R_q^{\min})
        & Q^\mathrm{br} < 0 \land R_q^{\min} < 0 \\
      f_q & \text{otherwise}
    \end{cases} \\
  0 &= -\dot I_p +
    \begin{cases}
      f_p^{\lim} & s_L = 0 \\
      \text{awmax}(I_p, f_p^{\lim}; I_L, \dot I_L) & s_L = 1
    \end{cases}
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_T^2 + V_r^2 + V_i^2 \\
  0 &= -k_\mathrm{base} V_T I_r
       + u\left[V_i(I_q - I_q^\mathrm{extra})
       + V_r I_p\,\text{linseg}(V_T; V_{A0}, V_{A1}, 1)\right] \\
  0 &= -k_\mathrm{base} V_T I_i
       + u\left[-V_r(I_q - I_q^\mathrm{extra})
       + V_i I_p\,\text{linseg}(V_T; V_{A0}, V_{A1}, 1)\right] \\
  0 &= -\text{min}(I_q^\mathrm{extra}, V_\mathrm{hv}^{\max}-V_T) \\
  0 &= -I_L
       + \text{linseg}(V_M; V_{L0}, V_{L1}, I_{L1})
       + K_L\,\text{ramp}(V_M - V_{L1}) \\
  0 &= -P^\mathrm{br}
       + V_r I_r + V_i I_i \\
  0 &= -Q^\mathrm{br}
       + V_i I_r - V_r I_i
\end{aligned}
```

### External Equations

```math
\begin{aligned}
  \Delta I_r^\mathrm{bus} &+= I_r \\
  \Delta I_i^\mathrm{bus} &+= I_i
\end{aligned}
```

## Initialization

### Initial Values

Symbol             | Units     | JSON         | Description                    | Default
-------------------|-----------|--------------|--------------------------------|--------
$I_r$              | [p.u.]    | `ir`         | Real current into the bus      | 0.0
$I_i$              | [p.u.]    | `ii`         | Imaginary current into the bus | 0.0
—                  | [boolean] | `in_service` | Service status                 | `true`
$I_p^\mathrm{cmd}$ | [p.u.]    | `ipcmd`      | Active current command         |
$I_q^\mathrm{cmd}$ | [p.u.]    | `iqcmd`      | Reactive current command       |
$P^\mathrm{br}$    | [p.u.]    | `pbranch`    | Branch active power            |
$Q^\mathrm{br}$    | [p.u.]    | `qbranch`    | Branch reactive power          |
$s$                | [-]       | `trip`       | Breaker trip command (0 or 1)  | 0.0

### Input Initialization

An initially open breaker requires zero terminal current.

```math
\begin{aligned}
  V_r,V_i &\leftarrow \text{terminal-bus voltage} \\
  I_r,I_i &\leftarrow \text{state terminal current on system base}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero. [Appendix C](#appendix-c-iramp) defines `iramp`.

```math
\begin{aligned}
  V_T &\leftarrow \sqrt{V_r^2+V_i^2} \\
  P^\mathrm{br} &\leftarrow V_rI_r+V_iI_i \\
  Q^\mathrm{br} &\leftarrow V_iI_r-V_rI_i \\
  V_M &\leftarrow V_T \\
  I_L &\leftarrow \text{linseg}(V_T;V_{L0},V_{L1},I_{L1})
    +K_L\,\text{ramp}(V_T-V_{L1}) \\
  I_p &\leftarrow \dfrac{k_\mathrm{base}P^\mathrm{br}}{V_T\,\text{linseg}(V_T;V_{A0},V_{A1},1)} \\
  I_q^\mathrm{extra} &\leftarrow V_\mathrm{hv}^{\max}-V_T-\text{iramp}(V_\mathrm{hv}^{\max}-V_T) \\
  I_q &\leftarrow \dfrac{k_\mathrm{base}Q^\mathrm{br}}{V_T}+I_q^\mathrm{extra}
\end{aligned}
```

### Output Initialization

```math
\begin{aligned}
  I_p^\mathrm{cmd} &\leftarrow \dfrac{I_p}{k_\mathrm{base}} \\
  I_q^\mathrm{cmd} &\leftarrow \dfrac{I_q}{k_\mathrm{base}}
\end{aligned}
```

### Initialization Validation

Initialization requires $V_{A1}\le V_T<V_\mathrm{hv}^{\max}$ and, with LVPL enabled, $I_p\le I_L$.

## Monitors

Monitor | Units  | Description                 | Note
--------|--------|-----------------------------|------
`ir`   | [p.u.] | Real current injection      | System base; exported through `ir` when assigned
`ii`   | [p.u.] | Imaginary current injection | System base; exported through `ii` when assigned
`p`    | [p.u.] | Active-power output         | System base; exported through `pbranch` when assigned
`q`    | [p.u.] | Reactive-power output       | System base; exported through `qbranch` when assigned

## Appendix A: `rrpwr`

The exact active-current rate-limit rule is

```math
\text{rrpwr}(x, f; r) =
  \begin{cases}
    \text{max}(f, -r) & x < 0 \\
    \text{clamp}(f; -r, r) & x = 0 \\
    \text{min}(f, r) & x > 0
  \end{cases}
```

The model evaluates this rule with the following continuously differentiable
($C^1$) approximation:

```math
\begin{aligned}
  t(x) &= \tanh\!\left(\dfrac{\mu x}{2}\right)=2\sigma(x)-1 \\[0pt]
  w_+(x) &= \dfrac{t(x)^2+t(x)\lvert t(x)\rvert}{2} \\[0pt]
  w_-(x) &= \dfrac{t(x)^2-t(x)\lvert t(x)\rvert}{2} \\[0pt]
  \text{rrpwr}(x,f;r)
    &\approx f
      +\left[1-w_+(x)\right]\text{ramp}(-f-r)
      -\left[1-w_-(x)\right]\text{ramp}(f-r)
\end{aligned}
```

Where $\sigma$ is GridKit's smooth [`sigmoid`](../../../../CommonMath.md#logistic-function).
The one-sided weights and their first derivatives vanish at $x=0$. The
approximation therefore equals `slew` exactly at zero and preserves the
outward rate limit for finite $\mu$ while gradually releasing restoring motion.

## Appendix B: `awmax`

The exact anti-windup rule under a moving upper bound $u$ with rate $\dot u$
is

```math
\text{awmax}(x, f; u, \dot u) =
  \begin{cases}
    f & x < u \\
    \text{min}(f, \dot u) & x \ge u
  \end{cases}
```

Below the bound the unconstrained derivative passes. Pinned at the bound, the
state tracks $\text{min}(f, \dot u)$, so a falling bound drags the state down
with it. The rule is fixed-bound anti-windup on the gap $g = x - u$ held below
zero: pinned, $\dot g = \text{min}(f - \dot u, 0) \le 0$, so the gap cannot
grow and closes whenever $f < \dot u$.

The model evaluates this rule with the following smooth approximation:

```math
\text{awmax}(x, f; u, \dot u)
  \approx \dot u
    + \left[\sigma(u-x)+(1-\sigma(u-x))\sigma(\dot u-f)\right]
      (f - \dot u)
```

With a stationary bound ($\dot u = 0$) this reduces to the `antiwindup` of
CommonMath restricted to its upper limit, which admits an algebraic bound $u$.

## Appendix C: `iramp`

For a positive smooth-ramp output $v>0$ and smoothing parameter $\mu$,

```math
\text{iramp}(v) = v+\dfrac{1}{\mu}\log(1-\exp(-\mu v))
```

This is the positive-range inverse of GridKit's smooth
[`ramp`](../../../../CommonMath.md#ramp).
