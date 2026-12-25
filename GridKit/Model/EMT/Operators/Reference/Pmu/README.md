# Pmu Model

`Pmu` is a phasor measurement unit on a three-phase bus. It measures the RMS
voltage and the active and reactive power, each through a first-order lag of
half a cycle of the system frequency base $f^\mathrm{base}$, and the angle and
frequency of the voltage with a phase-locked loop.

## Block Diagram

None.

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$K_P$ | $[\mathrm{rad}/(\mathrm{V\,s})]$ | `Kp` | Proportional gain of the phase-locked loop | Required, positive
$K_I$ | $[\mathrm{rad}/(\mathrm{V\,s^2})]$ | `Ki` | Integral gain of the phase-locked loop | Required, positive

### Parameter Validation

```math
\begin{aligned}
K_P &\in \mathbb{R}_{>0} \\
K_I &\in \mathbb{R}_{>0}
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
T &= \dfrac{1}{2 f^\mathrm{base}} \\
\omega^\mathrm{base} &= 2\pi f^\mathrm{base}
\end{aligned}
```

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$\mathbf{v}$ | `bus` | Bus | [V] | Reads the bus voltage, phases a, b and c | $\mathbf{v} \in \mathbb{R}^3$, adds no current
$\mathbf{i}$ | `i` | Input | [A] | Current, phases a, b and c | Optional connection, $\mathbf{i} \in \mathbb{R}^3$
$v_\mathrm{rms}$ | `vrms` | Output | [V] | Line-to-line RMS voltage | Optional connection
$\theta$ | `theta` | Output | [rad] | Angle | Optional connection
$\omega$ | `omega` | Output | [rad/s] | Frequency | Optional connection
$p$ | `p` | Output | [W] | Active power | Optional connection
$q$ | `q` | Output | [var] | Reactive power | Optional connection

The powers are positive in the direction of $\mathbf{i}$.

## Submodels

None.

### Submodel Validation

None.

### Submodel Wiring

None.

## Model Variables

### Internal Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$v_\mathrm{ms}$ | $[\mathrm{V}^2]$ | Mean-square voltage |
$p$ | [W] | Active power |
$q$ | [var] | Reactive power |
$\theta$ | [rad] | Angle |
$x$ | [rad/s] | Integrator state |

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$v_\mathrm{rms}$ | [V] | Line-to-line RMS voltage |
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
$i_n$ | [A] | Phase current | Signal input

## Model Equations

The mean over the phases is removed from the voltages:

```math
\tilde{v}_n = v_n - \dfrac{1}{3}(v_a + v_b + v_c)
```

The q-axis voltage $v_q$ of $\mathbf{v}$ at the angle $\theta$ is that of
[Pll](../Pll/README.md#model-equations).

### Internal Equations

#### Differential

```math
\begin{aligned}
0 &= -\dfrac{\mathrm{d}v_\mathrm{ms}}{\mathrm{d}t} + \dfrac{1}{T}(\tilde{v}_a^2 + \tilde{v}_b^2 + \tilde{v}_c^2 - v_\mathrm{ms}) \\
0 &= -\dfrac{\mathrm{d}p}{\mathrm{d}t} + \dfrac{1}{T}(\tilde{v}_a i_a + \tilde{v}_b i_b + \tilde{v}_c i_c - p) \\
0 &= -\dfrac{\mathrm{d}q}{\mathrm{d}t} + \dfrac{1}{T}(\dfrac{1}{\sqrt{3}}((v_b - v_c)i_a + (v_c - v_a)i_b + (v_a - v_b)i_c) - q) \\
0 &= -\dfrac{\mathrm{d}\theta}{\mathrm{d}t} + \omega \\
0 &= -\dfrac{\mathrm{d}x}{\mathrm{d}t} + K_I v_q
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
0 &= -v_\mathrm{rms} + \sqrt{v_\mathrm{ms}} \\
0 &= -\omega + \omega^\mathrm{base} + K_P v_q + x
\end{aligned}
```

On a balanced bus, $v_\mathrm{rms}$ is the line-to-line RMS voltage. On a dead
bus the square root and its derivative are taken as zero.

### External Equations

None.

## Initialization

Supply the phase currents `i` in amperes, the RMS voltage `vrms` in volts, the
angle `theta` in radians, the frequency `omega` in radians per second, and the
powers `p` in watts and `q` in vars. The bus voltage must be zero, or balanced
at the frequency $\omega$ with phase a at the angle $\theta$. The powers must
be constant, so currents on an energized bus have the frequency of its voltage
and no negative sequence.

```math
\begin{aligned}
v_\mathrm{ms} &\leftarrow v_\mathrm{rms}^2 \\
\dfrac{\mathrm{d}\theta}{\mathrm{d}t} &\leftarrow \omega \\
x &\leftarrow \omega - \omega^\mathrm{base}
\end{aligned}
```

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`vms` | $[\mathrm{V}^2]$ | Mean-square voltage |
`p` | [W] | Active power | Output
`q` | [var] | Reactive power | Output
`theta` | [rad] | Angle | Output
`x` | [rad/s] | Integrator state |
`vrms` | [V] | Line-to-line RMS voltage | Output
`omega` | [rad/s] | Frequency | Output
