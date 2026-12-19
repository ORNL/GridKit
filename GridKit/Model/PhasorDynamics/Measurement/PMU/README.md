# PMU

PMU measures absolute bus frequency from the voltage phasor.

## Model Parameters

Symbol | Units | JSON | Description            | Typical Value | Note
-------|-------|------|------------------------|---------------|--------
$T$    | [s]   | `T`  | Tracking time constant | 0.05          | Default

### Parameter Validation

```math
\begin{aligned}
  T &> 0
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
-------|--------|-------|--------------------
`bus`  | Bus    | Known | Measured bus
`freq` | Output | Known | Absolute frequency

## Model Variables

### Internal Variables

#### Differential

Symbol | Units | Description           | Note
-------|-------|-----------------------|------
$x$    | [rad] | Tracked voltage angle |

#### Algebraic

Symbol | Units  | Description        | Note
-------|--------|--------------------|------------
$f$    | [p.u.] | Absolute frequency | Signal port `freq`

### External Variables

#### Differential

None.

#### Algebraic

Symbol | Units  | Description                      | Note
-------|--------|----------------------------------|------
$V_r$  | [p.u.] | Bus voltage, real component      |
$V_i$  | [p.u.] | Bus voltage, imaginary component |

## Model Equations

```math
\begin{aligned}
  e &= \begin{cases}
    0 & V_r=V_i=0 \\
    \operatorname{atan2}(V_i\cos x-V_r\sin x,\ V_r\cos x+V_i\sin x) & \text{otherwise}
  \end{cases}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot x + e/T
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -f + 1 + \frac{e}{T\omega_\mathrm{base}}
\end{aligned}
```

### External Equations

None.

## Initialization

```math
\begin{aligned}
  V_r^2+V_i^2 &> 0 \\
  x &\leftarrow \operatorname{atan2}(V_i,V_r) \\
  f &= 1
\end{aligned}
```

## Monitors

Monitor | Units  | Description        | Note
--------|--------|--------------------|------
`freq`  | [p.u.] | Absolute frequency | $f$
