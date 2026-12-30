# FrequencySensor

`FrequencySensor` estimates absolute bus frequency from the voltage phasor using a
first-order angle tracker. At or below $V_\mathrm{min}$, the tracker holds
its angle and reports 1 p.u. until the voltage recovers.

## Model Parameters

Symbol           | Units  | JSON   | Description                  | Typical Value | Note
-----------------|--------|--------|------------------------------|---------------|-----
$T$              | [s]    | `T`    | Angle tracking time constant | 0.05          |
$V_\mathrm{min}$ | [p.u.] | `Vmin` | Minimum measurable voltage   | 1.0e-8        |

### Parameter Validation

```math
\begin{aligned}
  T &> 0 \\
  V_\mathrm{min} &> 0 \\
  f_\mathrm{base} &> 0
\end{aligned}
```

### Model Derived Parameters

For system frequency base $f_\mathrm{base}$ in Hz,

```math
\begin{aligned}
  \omega_\mathrm{base} &= 2\pi f_\mathrm{base}
\end{aligned}
```

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|-----------------------
`bus`  | Bus    | Known | Measured bus
`freq` | Output | Known | Absolute bus frequency

## Model Variables

### Internal Variables

#### Differential

Symbol         | Units | Description           | Note
---------------|-------|-----------------------|-----
$\hat{\theta}$ | [rad] | Tracked voltage angle |

#### Algebraic

None.

### External Variables

#### Differential

None.

#### Algebraic

Symbol | Units  | Description                      | Note
-------|--------|----------------------------------|-----
$V_r$  | [p.u.] | Bus voltage, real component      |
$V_i$  | [p.u.] | Bus voltage, imaginary component |

## Model Equations

```math
\begin{aligned}
  V_d &= V_r \cos\hat{\theta} + V_i \sin\hat{\theta} \\
  V_q &= V_i \cos\hat{\theta} - V_r \sin\hat{\theta} \\
  e_\theta &= \begin{cases}
    \operatorname{atan2}(V_q,V_d) & V_r^2 + V_i^2 > V_\mathrm{min}^2 \\
    0 & \text{otherwise}
  \end{cases}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{\hat{\theta}} + \dfrac{e_\theta}{T}
\end{aligned}
```

#### Algebraic

None.

### External Equations

```math
f = 1 + \dfrac{e_\theta}{T\omega_\mathrm{base}}
```

## Initialization

### Initial Values

Symbol | Units  | JSON   | Description            | Default
-------|--------|--------|------------------------|--------
$f$    | [p.u.] | `freq` | Absolute bus frequency | 1.0

### Input Initialization

```math
\begin{aligned}
  V_r, V_i &\leftarrow \text{bus voltage}
\end{aligned}
```

### Internal Initialization

The internal derivative initializes to zero.

```math
\begin{aligned}
  \hat{\theta} &\leftarrow \operatorname{atan2}(V_i,V_r)
\end{aligned}
```

### Initialization Validation

```math
\begin{aligned}
  V_r^2 + V_i^2 &> V_\mathrm{min}^2 \\
  f &= 1
\end{aligned}
```

## Monitors

Monitor | Units  | Description            | Note
--------|--------|------------------------|-----
`freq`  | [p.u.] | Absolute bus frequency | $f$
