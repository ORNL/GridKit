# LHVRT

LHVRT is a low and high voltage ride-through relay of a generator. It trips
the generator when the voltage stays beyond one of ten levels for the time of
the level.

## Notes

- Source: [PowerWorld LHVRT model
  reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Relay%20Model%20LHVRT.htm).
- A positive level picks up above $V_\mathrm{ref} + \Delta V_k$, a negative one
  below it. A level of 0 disables the stage.
- If the pickup clears before the trip, the timer resets. A trip is permanent.
- The generator is tripped through the branch that connects it: `trip` opens the
  terminals of the [Branch](../../Branch/README.md) that it is connected to.

## Model Parameters

Symbol             | Units     | JSON      | Description            | Typical Value | Note
-------------------|-----------|-----------|------------------------|---------------|------------------------------------------------
$V_\mathrm{ref}$   | [p.u.]    | `Vref`    | Voltage reference      | 1.0           |
$\Delta V_1$       | [p.u.]    | `dvtrp1`  | Trip level of stage 1  | -0.3          |
$\Delta V_2$       | [p.u.]    | `dvtrp2`  | Trip level of stage 2  | -0.55         |
$\Delta V_3$       | [p.u.]    | `dvtrp3`  | Trip level of stage 3  | -0.85         |
$\Delta V_4$       | [p.u.]    | `dvtrp4`  | Trip level of stage 4  | 0.1           |
$\Delta V_5$       | [p.u.]    | `dvtrp5`  | Trip level of stage 5  | 0.23          |
$\Delta V_6$       | [p.u.]    | `dvtrp6`  | Trip level of stage 6  | 0.0           |
$\Delta V_7$       | [p.u.]    | `dvtrp7`  | Trip level of stage 7  | 0.0           |
$\Delta V_8$       | [p.u.]    | `dvtrp8`  | Trip level of stage 8  | 0.0           |
$\Delta V_9$       | [p.u.]    | `dvtrp9`  | Trip level of stage 9  | 0.0           |
$\Delta V_{10}$    | [p.u.]    | `dvtrp10` | Trip level of stage 10 | 0.0           |
$T_1$              | [s]       | `dttrp1`  | Trip time of stage 1   | 2.0           |
$T_2$              | [s]       | `dttrp2`  | Trip time of stage 2   | 0.3           |
$T_3$              | [s]       | `dttrp3`  | Trip time of stage 3   | 0.15          |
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
  V_\mathrm{ref} &> 0 \\
  \Delta V_k &> -V_\mathrm{ref}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  m_k &= \begin{cases} 1 & \Delta V_k \ne 0 \\
  0 & \text{otherwise} \end{cases} \\
  V_{\mathrm{p}k} &= m_k(V_\mathrm{ref} + \Delta V_k) \\
  s_A &= \begin{cases} 1 & n_\mathrm{alarm} \le 0 \\
  0 & \text{otherwise} \end{cases} \\
  T_r &= 5 \times 10^{-3} \\
  T_s &= 5 \times 10^{-3}
\end{aligned}
```

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|-----------------------
`bus`  | Bus    | Known | Terminal bus voltage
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

Symbol | Units  | Description                           | Note
-------|--------|---------------------------------------|----------
$V_r$  | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$  | [p.u.] | Terminal voltage, imaginary component | Bus input

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`latch`](../../../../CommonMath.md#latch), [`sigmoid`](../../../../CommonMath.md#logistic-function).

```math
\begin{aligned}
  d_k &= \dfrac{1}{V_{\mathrm{p}k}^2 - V_\mathrm{ref}^2}(V_r^2 + V_i^2 - V_{\mathrm{p}k}^2) \\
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

Symbol | Units | JSON   | Description  | Default
-------|-------|--------|--------------|--------
$s$    | [-]   | `trip` | Trip command | 0.0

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
  x_k &\leftarrow 0
\end{aligned}
```

## Monitors

Monitor       | Units  | Description                        | Note
--------------|--------|------------------------------------|-----------------------
`trip`        | [-]    | Trip command                       | $s$
`alarm`       | [-]    | Trip command before the alarm code | $a$
`vt`          | [p.u.] | Terminal voltage                   | $\sqrt{V_r^2 + V_i^2}$
`x1` to `x10` | [-]    | Normalized timer k                 | $x_k$
