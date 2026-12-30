# LSDT9

LSDT9 is a definite-time underfrequency load shedding relay with nine
stages. Each stage disconnects a fraction of a load after its pickup time and
its breaker time.

## Notes

- If the frequency recovers before the trip, the timer decays with the time
  constant `tres`. A tripped stage stays tripped.
- A shedding frequency of zero disables the stage.

## Block Diagram

![LSDT9 relay block diagram](../../../../../docs/Figures/PhasorDynamics/LSDT9/diagram.png)

Figure 1: LSDT9 relay model. Figure courtesy of the
[PowerWorld LSDT9 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Load%20Relays%20LSDT9.htm).

## Model Parameters

Symbol            | Units | JSON      | Description                         | Typical Value | Note
------------------|-------|-----------|-------------------------------------|---------------|-----
$T_\mathrm{filt}$ | [s]   | `Tfilter` | Input transducer time constant      | 0.05          |
$T_r$             | [s]   | `tres`    | Timer reset time constant           | 0.05          |
$F_1$             | [Hz]  | `f1`      | Load shedding frequency of stage 1  | 59.5          |
$F_2$             | [Hz]  | `f2`      | Load shedding frequency of stage 2  | 59.3          |
$F_3$             | [Hz]  | `f3`      | Load shedding frequency of stage 3  | 59.1          |
$F_4$             | [Hz]  | `f4`      | Load shedding frequency of stage 4  | 58.9          |
$F_5$             | [Hz]  | `f5`      | Load shedding frequency of stage 5  | 58.7          |
$F_6$             | [Hz]  | `f6`      | Load shedding frequency of stage 6  | 58.5          |
$F_7$             | [Hz]  | `f7`      | Load shedding frequency of stage 7  | 58.3          |
$F_8$             | [Hz]  | `f8`      | Load shedding frequency of stage 8  | 58.1          |
$F_9$             | [Hz]  | `f9`      | Load shedding frequency of stage 9  | 57.9          |
$T_1$             | [s]   | `t1`      | Pickup time of stage 1              | 0.1           |
$T_2$             | [s]   | `t2`      | Pickup time of stage 2              | 0.1           |
$T_3$             | [s]   | `t3`      | Pickup time of stage 3              | 0.1           |
$T_4$             | [s]   | `t4`      | Pickup time of stage 4              | 0.1           |
$T_5$             | [s]   | `t5`      | Pickup time of stage 5              | 0.1           |
$T_6$             | [s]   | `t6`      | Pickup time of stage 6              | 0.1           |
$T_7$             | [s]   | `t7`      | Pickup time of stage 7              | 0.1           |
$T_8$             | [s]   | `t8`      | Pickup time of stage 8              | 0.1           |
$T_9$             | [s]   | `t9`      | Pickup time of stage 9              | 0.1           |
$T_{\mathrm{B}1}$ | [s]   | `tcb1`    | Breaker time of stage 1             | 0.1           |
$T_{\mathrm{B}2}$ | [s]   | `tcb2`    | Breaker time of stage 2             | 0.1           |
$T_{\mathrm{B}3}$ | [s]   | `tcb3`    | Breaker time of stage 3             | 0.1           |
$T_{\mathrm{B}4}$ | [s]   | `tcb4`    | Breaker time of stage 4             | 0.1           |
$T_{\mathrm{B}5}$ | [s]   | `tcb5`    | Breaker time of stage 5             | 0.1           |
$T_{\mathrm{B}6}$ | [s]   | `tcb6`    | Breaker time of stage 6             | 0.1           |
$T_{\mathrm{B}7}$ | [s]   | `tcb7`    | Breaker time of stage 7             | 0.1           |
$T_{\mathrm{B}8}$ | [s]   | `tcb8`    | Breaker time of stage 8             | 0.1           |
$T_{\mathrm{B}9}$ | [s]   | `tcb9`    | Breaker time of stage 9             | 0.1           |
$\phi_1$          | [-]   | `frac1`   | Fraction of load to shed in stage 1 | 0.05          |
$\phi_2$          | [-]   | `frac2`   | Fraction of load to shed in stage 2 | 0.05          |
$\phi_3$          | [-]   | `frac3`   | Fraction of load to shed in stage 3 | 0.05          |
$\phi_4$          | [-]   | `frac4`   | Fraction of load to shed in stage 4 | 0.05          |
$\phi_5$          | [-]   | `frac5`   | Fraction of load to shed in stage 5 | 0.05          |
$\phi_6$          | [-]   | `frac6`   | Fraction of load to shed in stage 6 | 0.05          |
$\phi_7$          | [-]   | `frac7`   | Fraction of load to shed in stage 7 | 0.05          |
$\phi_8$          | [-]   | `frac8`   | Fraction of load to shed in stage 8 | 0.05          |
$\phi_9$          | [-]   | `frac9`   | Fraction of load to shed in stage 9 | 0.05          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{filt}, T_r, T_k, T_{\mathrm{B}k}\} \\
  0 &\le F_k < f^\mathrm{sys} \\
  \phi_k &\ge 0 \\
  \sum_{k=1}^{9} \phi_k &\le 1
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  m_k &= \begin{cases} 1 & F_k > 0 \\
  0 & \text{otherwise} \end{cases} \\
  F_{\mathrm{p}k} &= \dfrac{1}{f^\mathrm{sys}}F_k \\
  T_s &= 5 \times 10^{-3}
\end{aligned}
```

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|--------------------------------------------
`freq` | Input  | Known | Bus frequency, absolute per unit; required
`shed` | Output | Known | Fraction of the load disconnected; required

## Model Variables

### Internal Variables

#### Differential

Symbol            | Units  | Description                           | Note
------------------|--------|---------------------------------------|--------------
$f_\mathrm{filt}$ | [p.u.] | Filtered frequency                    |
$x_k$             | [-]    | Normalized timer k                    | k = 1, ..., 9
$s_k$             | [-]    | Trip command k                        | k = 1, ..., 9
$x_{\mathrm{B}k}$ | [-]    | Normalized breaker timer k            | k = 1, ..., 9
$s_{\mathrm{B}k}$ | [-]    | Trip command k after the breaker time | k = 1, ..., 9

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
  d_k &= \dfrac{1}{F_{\mathrm{p}k}^2 - 1}(f_\mathrm{filt}^2 - F_{\mathrm{p}k}^2) \\
  p_k &= m_k\,\sigma(d_k) \\
  f_k &= \dfrac{p_k}{T_k} - \dfrac{1}{T_r}(1 - p_k)x_k \\
  f_{\mathrm{B}k} &= \dfrac{s_k}{T_{\mathrm{B}k}} - \dfrac{1}{T_r}(1 - s_k)x_{\mathrm{B}k}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{f}_\mathrm{filt} + \dfrac{1}{T_\mathrm{filt}}(f - f_\mathrm{filt}) \\
  0 &= -\dot{x}_k + \text{antiwindup}(x_k, f_k;\, 0, 1) \quad k = 1, \dots, 9 \\
  0 &= -\dot{s}_k + \dfrac{1}{T_s}\text{latch}(s_k, \sigma(x_k - 1), 0) \quad k = 1, \dots, 9 \\
  0 &= -\dot{x}_{\mathrm{B}k} + \text{antiwindup}(x_{\mathrm{B}k}, f_{\mathrm{B}k};\, 0, 1) \quad k = 1, \dots, 9 \\
  0 &= -\dot{s}_{\mathrm{B}k} + \dfrac{1}{T_s}\text{latch}(s_{\mathrm{B}k}, \sigma(x_{\mathrm{B}k} - 1), 0) \quad k = 1, \dots, 9
\end{aligned}
```

#### Algebraic

None.

### External Equations

```math
\phi_\mathrm{shed} = \sum_{k=1}^{9} \phi_k s_{\mathrm{B}k}
```

## Initialization

### Initial Values

Symbol               | Units  | JSON   | Description                       | Default
---------------------|--------|--------|-----------------------------------|--------
$\phi_\mathrm{shed}$ | [-]    | `shed` | Fraction of the load disconnected |
$f$                  | [p.u.] | `freq` | Bus frequency, absolute per unit  | 1.0

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  f_\mathrm{filt} &\leftarrow f \\
  x_k &\leftarrow 0 \\
  s_k &\leftarrow 0 \\
  x_{\mathrm{B}k} &\leftarrow 0 \\
  s_{\mathrm{B}k} &\leftarrow 0
\end{aligned}
```

### Initialization Validation

```math
\phi_\mathrm{shed} = 0
```

## Monitors

Monitor            | Units  | Description                           | Note
-------------------|--------|---------------------------------------|---------------------
`shed`             | [-]    | Fraction of the load disconnected     | $\phi_\mathrm{shed}$
`ffilt`            | [p.u.] | Filtered frequency                    | $f_\mathrm{filt}$
`x1` to `x9`       | [-]    | Normalized timer k                    | $x_k$
`trip1` to `trip9` | [-]    | Trip command k after the breaker time | $s_{\mathrm{B}k}$
