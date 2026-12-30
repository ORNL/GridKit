# LHFRT

LHFRT is a low and high frequency ride-through relay of a generator. It trips
the generator when the frequency stays beyond one of ten levels for the time of
the level.

## Notes

- Source: [PowerWorld LHFRT model
  reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Relay%20Model%20LHFRT.htm).
- A positive level picks up above $F_\mathrm{ref} + \Delta F_k$, a negative one
  below it. A level of 0 disables the stage.
- The levels are deviations on the base `Fref`. With `Fref` = 1 they are in per
  unit.
- If the pickup clears before the trip, the timer resets. A trip is permanent.
- The generator is tripped through the branch that connects it: `trip` opens the
  terminals of the [Branch](../../Branch/README.md) that it is connected to.

## Model Parameters

Symbol             | Units     | JSON      | Description            | Typical Value | Note
-------------------|-----------|-----------|------------------------|---------------|------------------------------------------------
$F_\mathrm{ref}$   | [Hz]      | `Fref`    | Frequency reference    | 60.0          | Zero or less selects 60 Hz
$\Delta F_1$       | [Hz]      | `dftrp1`  | Trip level of stage 1  | 5.0           |
$\Delta F_2$       | [Hz]      | `dftrp2`  | Trip level of stage 2  | 0.5           |
$\Delta F_3$       | [Hz]      | `dftrp3`  | Trip level of stage 3  | -0.7          |
$\Delta F_4$       | [Hz]      | `dftrp4`  | Trip level of stage 4  | -3.0          |
$\Delta F_5$       | [Hz]      | `dftrp5`  | Trip level of stage 5  | -10.0         |
$\Delta F_6$       | [Hz]      | `dftrp6`  | Trip level of stage 6  | 0.0           |
$\Delta F_7$       | [Hz]      | `dftrp7`  | Trip level of stage 7  | 0.0           |
$\Delta F_8$       | [Hz]      | `dftrp8`  | Trip level of stage 8  | 0.0           |
$\Delta F_9$       | [Hz]      | `dftrp9`  | Trip level of stage 9  | 0.0           |
$\Delta F_{10}$    | [Hz]      | `dftrp10` | Trip level of stage 10 | 0.0           |
$T_1$              | [s]       | `dttrp1`  | Trip time of stage 1   | 0.1           |
$T_2$              | [s]       | `dttrp2`  | Trip time of stage 2   | 180.0         |
$T_3$              | [s]       | `dttrp3`  | Trip time of stage 3   | 180.0         |
$T_4$              | [s]       | `dttrp4`  | Trip time of stage 4   | 1.0           |
$T_5$              | [s]       | `dttrp5`  | Trip time of stage 5   | 0.1           |
$T_6$              | [s]       | `dttrp6`  | Trip time of stage 6   | 1.0           |
$T_7$              | [s]       | `dttrp7`  | Trip time of stage 7   | 1.0           |
$T_8$              | [s]       | `dttrp8`  | Trip time of stage 8   | 1.0           |
$T_9$              | [s]       | `dttrp9`  | Trip time of stage 9   | 1.0           |
$T_{10}$           | [s]       | `dttrp10` | Trip time of stage 10  | 1.0           |
$n_\mathrm{alarm}$ | [integer] | `Alarm`   | Alarm code             | 0             | Zero or less: relay trips, positive: alarm only

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_k\} \\
  F_\mathrm{ref} &\leftarrow 60 \quad \text{if } F_\mathrm{ref} \le 0 \\
  \Delta F_k &> -F_\mathrm{ref}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  m_k &= \begin{cases} 1 & \Delta F_k \ne 0 \\
  0 & \text{otherwise} \end{cases} \\
  F_{\mathrm{p}k} &= m_k\left(1 + \dfrac{1}{F_\mathrm{ref}}\Delta F_k\right) \\
  s_A &= \begin{cases} 1 & n_\mathrm{alarm} \le 0 \\
  0 & \text{otherwise} \end{cases} \\
  T_r &= 5 \times 10^{-3} \\
  T_s &= 5 \times 10^{-3}
\end{aligned}
```

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|-------------------------------------------
`freq` | Input  | Known | Bus frequency, absolute per unit; required
`trip` | Output | Known | Trip command; required

## Model Variables

### Internal Variables

#### Differential

Symbol | Units | Description        | Note
-------|-------|--------------------|-------------------------
$x_k$  | [-]   | Normalized timer k | k = 1, ..., 10
$s$    | [-]   | Trip command       | Published through `trip`

#### Algebraic

None.

### External Variables

#### Differential

None.

#### Algebraic

Symbol | Units  | Description                      | Note
-------|--------|----------------------------------|-------------------
$f$    | [p.u.] | Bus frequency, absolute per unit | Signal port `freq`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`latch`](../../../../CommonMath.md#latch), [`sigmoid`](../../../../CommonMath.md#logistic-function).

```math
\begin{aligned}
  d_k &= \dfrac{1}{F_{\mathrm{p}k}^2 - 1}(f^2 - F_{\mathrm{p}k}^2) \\
  p_k &= m_k\,\sigma(d_k) \\
  f_k &= \dfrac{p_k}{T_k} - \dfrac{1}{T_r}(1 - p_k)x_k \\
  a &= 1 - \prod_{k=1}^{10}\left[1 - \sigma(x_k - 1)\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_k + \text{antiwindup}(x_k, f_k;\, 0, 1) \quad k = 1, \dots, 10 \\
  0 &= -\dot{s} + \dfrac{1}{T_s}\text{latch}(s, s_A a, 0)
\end{aligned}
```

#### Algebraic

None.

### External Equations

None.

## Initialization

### Initial Values

Symbol | Units  | JSON   | Description                      | Default
-------|--------|--------|----------------------------------|--------
$s$    | [-]    | `trip` | Trip command                     | 0.0
$f$    | [p.u.] | `freq` | Bus frequency, absolute per unit | 1.0

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  x_k &\leftarrow 0
\end{aligned}
```

## Monitors

Monitor       | Units  | Description                        | Note
--------------|--------|------------------------------------|------
`trip`        | [-]    | Trip command                       | $s$
`alarm`       | [-]    | Trip command before the alarm code | $a$
`freq`        | [p.u.] | Bus frequency                      | $f$
`x1` to `x10` | [-]    | Normalized timer k                 | $x_k$
