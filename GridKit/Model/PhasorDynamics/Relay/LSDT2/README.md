# LSDT2

LSDT2 is a definite-time undervoltage load shedding relay with three
stages. Each stage disconnects a fraction of a load after its pickup time and
its breaker time.

## Notes

- If the voltage recovers before the trip, the timer decays with the time
  constant `tres`. A tripped stage stays tripped.
- A shedding voltage of zero disables the stage.
- With `VoltageMode` = 0 a stage picks up below the initial voltage minus the
  magnitude of its setting.
- `bus` is the bus whose voltage is measured, so `Rem Bus` is not a parameter.
- Fig. 1 labels the input as the bus frequency. The relay measures the voltage.

## Block Diagram

![LSDT2 relay block diagram](../../../../../docs/Figures/PhasorDynamics/LSDT2/diagram.png)

Figure 1: LSDT2 relay model. Figure courtesy of the
[PowerWorld LSDT2 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Load%20Relays%20LSDT2.htm).

## Model Parameters

Symbol            | Units     | JSON          | Description                         | Typical Value | Note
------------------|-----------|---------------|-------------------------------------|---------------|---------------------------------------------------
$n_V$             | [integer] | `VoltageMode` | Voltage mode                        | 1             | 0: deviation from the initial voltage; 1: absolute
$T_\mathrm{filt}$ | [s]       | `Tfilter`     | Input transducer time constant      | 0.05          |
$T_r$             | [s]       | `tres`        | Timer reset time constant           | 0.05          |
$V_1$             | [p.u.]    | `v1`          | Load shedding voltage of stage 1    | 0.9           |
$V_2$             | [p.u.]    | `v2`          | Load shedding voltage of stage 2    | 0.88          |
$V_3$             | [p.u.]    | `v3`          | Load shedding voltage of stage 3    | 0.86          |
$T_1$             | [s]       | `t1`          | Pickup time of stage 1              | 3.0           |
$T_2$             | [s]       | `t2`          | Pickup time of stage 2              | 5.0           |
$T_3$             | [s]       | `t3`          | Pickup time of stage 3              | 8.0           |
$T_{\mathrm{B}1}$ | [s]       | `tb1`         | Breaker time of stage 1             | 0.1           |
$T_{\mathrm{B}2}$ | [s]       | `tb2`         | Breaker time of stage 2             | 0.1           |
$T_{\mathrm{B}3}$ | [s]       | `tb3`         | Breaker time of stage 3             | 0.1           |
$\phi_1$          | [-]       | `frac1`       | Fraction of load to shed in stage 1 | 0.05          |
$\phi_2$          | [-]       | `frac2`       | Fraction of load to shed in stage 2 | 0.05          |
$\phi_3$          | [-]       | `frac3`       | Fraction of load to shed in stage 3 | 0.05          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{filt}, T_r, T_k, T_{\mathrm{B}k}\} \\
  n_V &\in \{0, 1\} \\
  0 &\le V_k < 1 \quad \text{if } n_V = 1 \\
  \phi_k &\ge 0 \\
  \sum_{k=1}^{3} \phi_k &\le 1
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  s_V &= \begin{cases} 1 & n_V = 1 \\
  0 & \text{otherwise} \end{cases} \\
  m_k &= \begin{cases} 1 & V_k \ne 0 \\
  0 & \text{otherwise} \end{cases} \\
  T_s &= 5 \times 10^{-3}
\end{aligned}
```

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|--------------------------------------------
`bus`  | Bus    | Known | Terminal bus voltage
`shed` | Output | Known | Fraction of the load disconnected; required

## Model Variables

### Internal Variables

#### Differential

Symbol            | Units  | Description                           | Note
------------------|--------|---------------------------------------|------------
$V_\mathrm{filt}$ | [p.u.] | Filtered voltage                      |
$x_k$             | [-]    | Normalized timer k                    | k = 1, 2, 3
$s_k$             | [-]    | Trip command k                        | k = 1, 2, 3
$x_{\mathrm{B}k}$ | [-]    | Normalized breaker timer k            | k = 1, 2, 3
$s_{\mathrm{B}k}$ | [-]    | Trip command k after the breaker time | k = 1, 2, 3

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
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_{\mathrm{p}k} &= m_k\left[s_V V_k + (1 - s_V)(V_0 - \lvert V_k\rvert)\right] \\
  V_\mathrm{n} &= s_V + (1 - s_V)V_0 \\
  d_k &= \dfrac{1}{V_{\mathrm{p}k}^2 - V_\mathrm{n}^2}(V_\mathrm{filt}^2 - V_{\mathrm{p}k}^2) \\
  p_k &= m_k\,\sigma(d_k) \\
  f_k &= \dfrac{p_k}{T_k} - \dfrac{1}{T_r}(1 - p_k)x_k \\
  f_{\mathrm{B}k} &= \dfrac{s_k}{T_{\mathrm{B}k}} - \dfrac{1}{T_r}(1 - s_k)x_{\mathrm{B}k}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_\mathrm{filt} + \dfrac{1}{T_\mathrm{filt}}(E_C - V_\mathrm{filt}) \\
  0 &= -\dot{x}_k + \text{antiwindup}(x_k, f_k;\, 0, 1) \quad k = 1, 2, 3 \\
  0 &= -\dot{s}_k + \dfrac{1}{T_s}\text{latch}(s_k, \sigma(x_k - 1), 0) \quad k = 1, 2, 3 \\
  0 &= -\dot{x}_{\mathrm{B}k} + \text{antiwindup}(x_{\mathrm{B}k}, f_{\mathrm{B}k};\, 0, 1) \quad k = 1, 2, 3 \\
  0 &= -\dot{s}_{\mathrm{B}k} + \dfrac{1}{T_s}\text{latch}(s_{\mathrm{B}k}, \sigma(x_{\mathrm{B}k} - 1), 0) \quad k = 1, 2, 3
\end{aligned}
```

#### Algebraic

None.

### External Equations

```math
\phi_\mathrm{shed} = \sum_{k=1}^{3} \phi_k s_{\mathrm{B}k}
```

## Initialization

### Initial Values

Symbol               | Units | JSON   | Description                       | Default
---------------------|-------|--------|-----------------------------------|--------
$\phi_\mathrm{shed}$ | [-]   | `shed` | Fraction of the load disconnected |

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
  V_0 &\leftarrow E_C \\
  V_\mathrm{filt} &\leftarrow E_C \\
  x_k &\leftarrow 0 \\
  s_k &\leftarrow 0 \\
  x_{\mathrm{B}k} &\leftarrow 0 \\
  s_{\mathrm{B}k} &\leftarrow 0
\end{aligned}
```

### Initialization Validation

```math
\begin{aligned}
  \phi_\mathrm{shed} &= 0 \\
  \lvert V_k\rvert &< V_0 \quad \text{if } n_V = 0
\end{aligned}
```

## Monitors

Monitor            | Units  | Description                           | Note
-------------------|--------|---------------------------------------|---------------------
`shed`             | [-]    | Fraction of the load disconnected     | $\phi_\mathrm{shed}$
`vfilt`            | [p.u.] | Filtered voltage                      | $V_\mathrm{filt}$
`x1` to `x3`       | [-]    | Normalized timer k                    | $x_k$
`trip1` to `trip3` | [-]    | Trip command k after the breaker time | $s_{\mathrm{B}k}$
