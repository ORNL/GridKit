# Pll Model

`Pll` is a synchronous-reference-frame phase-locked loop on a three-phase bus.
It drives the q-axis voltage $v_q$ to zero, so that $\theta$ and $\omega$
track the angle and frequency of the bus voltage $\mathbf{v}$.

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$K_P$ | $[\mathrm{rad}/(\mathrm{V\,s})]$ | `Kp` | Proportional gain | Required, positive
$K_I$ | $[\mathrm{rad}/(\mathrm{V\,s^2})]$ | `Ki` | Integral gain | Required, positive

### Parameter Validation

```math
\begin{aligned}
K_P &\in \mathbb{R}_{>0} \\
K_I &\in \mathbb{R}_{>0}
\end{aligned}
```

### Model Derived Parameters

With the system frequency base $f^\mathrm{sys}$ [Hz],

```math
\omega^\mathrm{sys} = 2\pi f^\mathrm{sys}
```

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$\mathbf{v}$ | `bus` | Bus | [V] | Reads three phase voltages in terminal order | No current injection
$\theta$ | `theta` | Output | [rad] | Angle | Optional connection
$\omega$ | `omega` | Output | [rad/s] | Frequency | Optional connection

## Model Variables

### Internal Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$\theta$ | [rad] | Angle |
$x$ | [rad/s] | Integrator state |

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$\omega$ | [rad/s] | Frequency |

### External Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$v_n$ | [V] | Bus phase voltage | A residual uses $\mathrm{d}v_n/\mathrm{d}t$

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$v_n$ | [V] | Bus phase voltage | No residual uses $\mathrm{d}v_n/\mathrm{d}t$

## Model Equations

The q-axis voltage is

```math
v_q = -\dfrac{2}{3}(v_a\sin\theta + v_b\sin(\theta - \tfrac{2\pi}{3}) + v_c\sin(\theta + \tfrac{2\pi}{3}))
```

### Internal Equations

#### Differential

```math
\begin{aligned}
0 &= -\dfrac{\mathrm{d}\theta}{\mathrm{d}t} + \omega \\
0 &= -\dfrac{\mathrm{d}x}{\mathrm{d}t} + K_I v_q
\end{aligned}
```

#### Algebraic

```math
0 = -\omega + \omega^\mathrm{sys} + K_P v_q + x
```

### Coupling Terms

None.

## Initialization

### Initial Values

Symbol | Units | JSON | Description | Default
------ | ----- | ---- | ----------- | -------
$\theta$ | [rad] | `theta` | Angle of the d axis | Required
$\omega$ | [rad/s] | `omega` | Angular frequency | Required

### Initialization Validation

Supply `theta` and `omega` as real scalars. The q-axis voltage must be zero
at the initial time. On a dead bus any angle satisfies this condition.
For steady tracking of a balanced positive-sequence voltage, use the angle
of phase a and the angular frequency of the voltage.

```math
\begin{aligned}
\dfrac{\mathrm{d}\theta}{\mathrm{d}t} &\leftarrow \omega \\
x &\leftarrow \omega - \omega^\mathrm{sys}
\end{aligned}
```

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`theta` | [rad] | Angle | Output
`x` | [rad/s] | Integrator state |
`omega` | [rad/s] | Frequency | Output
