# OEL1B

OEL1B is the IEEE 421.5 over-excitation limiter that caps the field voltage
when the field current exceeds its instantaneous limit, or when it exceeds its
pickup level for longer than the IEEE C50.13 curve allows.

## Notes

- $V_\mathrm{oel}$ is a ceiling of the field voltage and suits a low-value
  gate, not a summing junction. It is far above the field voltage when
  inactive.
- Above $I_\mathrm{FD}^{\max}$ the ceiling is $I_\mathrm{FD}^{\max}
  I_\mathrm{fd}^\mathrm{rate}$, however large the current, until the timer
  expires.
- The timer $x_T$ advances with time above $I_\mathrm{TF}$. The flow chart
  lowers the ceiling once $x_T$ exceeds the time-out $A/(I_\mathrm{pu}^2 - 1)$,
  which is the condition that $I_\mathrm{pu}$ exceeds the current $I_L$ that
  the curve still allows. The model then limits the field current to $I_L$, so
  the current follows the curve down to the larger of $I_\mathrm{TF}$ and
  $I_\mathrm{FD}^{\lim}$.
- $K_\mathrm{ramp}$ sets the gain of the limit through $K_L$ and does not
  affect the settled field current.
- The timer stops at the time-out of $I_\mathrm{TF}$, beyond which it has no
  effect on the limit.
- The hysteresis `HYST` must be 0. The field current is measured through a 1 ms
  lag.
- The rules $\text{clamp}_\mathrm{n}$ and $\text{antiwindup}_\mathrm{n}$ are
  defined in [Appendix A](#appendix-a-sharp-limits).

## Block Diagram

![OEL1B limiter block diagram](../../../../../docs/Figures/PhasorDynamics/OEL1B/diagram.png)

Figure 1: OEL1B limiter model. Figure courtesy of the
[PowerWorld OEL1B model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Over%20Excitation%20Limiter%20OEL1B.htm).

## Model Parameters

Symbol                        | Units    | JSON       | Description               | Typical Value | Note
------------------------------|----------|------------|---------------------------|---------------|----------------------------
$I_\mathrm{TF}$               | [p.u.]   | `ITFpu`    | Pickup level of the timer | 1.05          | Per unit of the rated value
$I_\mathrm{FD}^{\max}$        | [p.u.]   | `IFDmax`   | Instantaneous limit       | 1.5           | Per unit of the rated value
$I_\mathrm{FD}^{\lim}$        | [p.u.]   | `IFDlim`   | Timed limit               | 1.05          | Per unit of the rated value
$I_\mathrm{hyst}$             | [p.u.]   | `HYST`     | Hysteresis of the pickup  | 0.0           | Must be 0
$K_\mathrm{CD}$               | [p.u.]   | `KCD`      | Cool-down gain            | 1.0           |
$K_\mathrm{ramp}$             | [p.u./s] | `Kramp`    | Ramp rate of the limit    | 10.0          |
$I_\mathrm{fd}^\mathrm{rate}$ | [p.u.]   | `IFDrated` | Rated field current       | 2.7           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  I_\mathrm{hyst} &\ge 0 \\
  I_\mathrm{TF} &> 1.001 \\
  I_\mathrm{FD}^{\max} &> I_\mathrm{TF} \\
  0 &< I_\mathrm{FD}^{\lim} < I_\mathrm{FD}^{\max} \\
  I_\mathrm{hyst} &= 0 \\
  K_\mathrm{CD}, K_\mathrm{ramp}, I_\mathrm{fd}^\mathrm{rate} &> 0
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
  A &= 33.75 \\
  T_{\min} &= 0.1 \\
  T_{\max} &= \dfrac{A}{I_\mathrm{TF}^2 - 1} \\
  K_L &= 10 K_\mathrm{ramp} \\
  T_M &= 10^{-3} \\
  V^\mathrm{open} &= 100
\end{aligned}
```

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|---------------------------------------
`ifd`  | Input  | Known | Machine field current; required
`voel` | Output | Known | Ceiling of the field voltage; required

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description            | Note
----------------|--------|------------------------|----------------------------
$I_\mathrm{pu}$ | [p.u.] | Measured field current | Per unit of the rated value
$x_T$           | [s]    | Timer                  |

#### Algebraic

Symbol           | Units  | Description                  | Note
-----------------|--------|------------------------------|-------------------------------
$r_T$            | [s/s]  | Timer rate                   | 1 above pickup, negative below
$V_\mathrm{oel}$ | [p.u.] | Ceiling of the field voltage | Published through `voel`

### External Variables

#### Differential

None.

#### Algebraic

Symbol          | Units  | Description           | Note
----------------|--------|-----------------------|------------------
$I_\mathrm{fd}$ | [p.u.] | Machine field current | Signal port `ifd`

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum), [`ramp`](../../../../CommonMath.md#ramp).

```math
\begin{aligned}
  I_L &= \sqrt{1 + \dfrac{A}{\text{max}(x_T, T_{\min})}} \\
  V_\mathrm{inst} &= \text{max}\left(I_\mathrm{FD}^{\max} + K_L(I_\mathrm{FD}^{\max} - I_\mathrm{pu}), I_\mathrm{FD}^{\max}\right) \\
  V_\mathrm{timed} &= \text{max}\left(I_L + K_L(I_L - I_\mathrm{pu}), I_\mathrm{FD}^{\lim}\right)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{I}_\mathrm{pu} + \dfrac{1}{T_M}\left(\dfrac{I_\mathrm{fd}}{I_\mathrm{fd}^\mathrm{rate}} - I_\mathrm{pu}\right) \\
  0 &= -\dot{x}_T + \text{antiwindup}_\mathrm{n}(x_T, r_T;\, 0, T_{\max})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -r_T + \text{above}(I_\mathrm{pu};\, I_\mathrm{TF}) - K_\mathrm{CD}\,\text{ramp}(I_\mathrm{TF} - I_\mathrm{pu}) \\
  0 &= -V_\mathrm{oel} + \text{min}\left(I_\mathrm{fd}^\mathrm{rate}\,\text{min}(V_\mathrm{inst}, V_\mathrm{timed}), V^\mathrm{open}\right)
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  I_\mathrm{fd} &\leftarrow \text{machine field current}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  I_\mathrm{pu} &\leftarrow \dfrac{I_\mathrm{fd}}{I_\mathrm{fd}^\mathrm{rate}} \\
  r_T &\leftarrow \text{above}(I_\mathrm{pu};\, I_\mathrm{TF}) - K_\mathrm{CD}\,\text{ramp}(I_\mathrm{TF} - I_\mathrm{pu}) \\
  x_T &\leftarrow -0.01 \\
  V_\mathrm{oel} &\leftarrow \text{min}\left(I_\mathrm{fd}^\mathrm{rate}\,\text{min}(V_\mathrm{inst}, V_\mathrm{timed}), V^\mathrm{open}\right)
\end{aligned}
```

The offset 0.01 closes the sharp limiter, so the timer starts at rest just
below 0.

Initialization rejects $I_\mathrm{pu}$ at or above $I_\mathrm{TF}$.

### Output Initialization

None.

## Monitors

Monitor | Units  | Description                  | Note
--------|--------|------------------------------|-----------------
`voel`  | [p.u.] | Ceiling of the field voltage | $V_\mathrm{oel}$
`ipu`   | [p.u.] | Measured field current       | $I_\mathrm{pu}$
`timer` | [s]    | Timer                        | $x_T$

## Appendix A: Sharp Limits

The limits use the CommonMath rules on arguments scaled by $k_\mathrm{n} = 15$,
which narrows the transition by the same factor:

```math
\begin{aligned}
  \text{clamp}_\mathrm{n}(x;\, a, b) &= \dfrac{1}{k_\mathrm{n}}\,\text{clamp}(k_\mathrm{n}x;\, k_\mathrm{n}a, k_\mathrm{n}b) \\
  \text{antiwindup}_\mathrm{n}(x, f;\, a, b) &= \dfrac{1}{k_\mathrm{n}}\,\text{antiwindup}(k_\mathrm{n}x, k_\mathrm{n}f;\, k_\mathrm{n}a, k_\mathrm{n}b)
\end{aligned}
```
