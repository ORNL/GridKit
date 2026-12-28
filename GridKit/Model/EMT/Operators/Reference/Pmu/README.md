# Pmu Model

`Pmu` tracks the angle and frequency of a three-phase bus with a phase-locked
loop. It filters mean-square voltage and active and reactive power with a
time constant of half a cycle at the system frequency base $f^\mathrm{sys}$.
Voltage uses the bus base $V^\mathrm{base}$ [V] and power uses the system
base $S^\mathrm{sys}$ [VA].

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
T &= \dfrac{1}{2 f^\mathrm{sys}} \\
\omega^\mathrm{sys} &= 2\pi f^\mathrm{sys}
\end{aligned}
```

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$\mathbf{v}$ | `bus` | Bus | [V] | Reads three phase voltages in terminal order | No current injection
$\mathbf{i}$ | `i` | Input | [A] | Current, phases a, b and c | Optional connection, $\mathbf{i} \in \mathbb{R}^3$
$v_\mathrm{rms}$ | `vrms` | Output | [p.u.] | Line-to-line RMS voltage | Optional connection
$\theta$ | `theta` | Output | [rad] | Angle | Optional connection
$\omega$ | `omega` | Output | [rad/s] | Angular frequency | Optional connection
$f$ | `freq` | Output | [p.u.] | Frequency | Optional connection
$p$ | `p` | Output | [p.u.] | Active power | Optional connection
$q$ | `q` | Output | [p.u.] | Reactive power | Optional connection

The powers are positive in the direction of $\mathbf{i}$.

## Model Variables

### Internal Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$v_\mathrm{ms}$ | [p.u.] | Mean-square voltage |
$p$ | [p.u.] | Active power |
$q$ | [p.u.] | Reactive power |
$\theta$ | [rad] | Angle |
$x$ | [rad/s] | Integrator state |

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$v_\mathrm{rms}$ | [p.u.] | Line-to-line RMS voltage |
$\omega$ | [rad/s] | Angular frequency |
$f$ | [p.u.] | Frequency |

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

Subtract the mean phase voltage before computing voltage and power.

```math
\tilde{v}_n = v_n - \dfrac{1}{3}(v_a + v_b + v_c),
\quad n \in \{a, b, c\}
```

The q-axis voltage $v_q$ of $\mathbf{v}$ at the angle $\theta$ is that of
[Pll](../Pll/README.md#model-equations).

### Internal Equations

#### Differential

```math
\begin{aligned}
0 &= -\dfrac{\mathrm{d}v_\mathrm{ms}}{\mathrm{d}t} + \dfrac{1}{T}\left(\dfrac{1}{(V^\mathrm{base})^2}(\tilde{v}_a^2 + \tilde{v}_b^2 + \tilde{v}_c^2) - v_\mathrm{ms}\right) \\
0 &= -\dfrac{\mathrm{d}p}{\mathrm{d}t} + \dfrac{1}{T}\left(\dfrac{1}{S^\mathrm{sys}}(\tilde{v}_a i_a + \tilde{v}_b i_b + \tilde{v}_c i_c) - p\right) \\
0 &= -\dfrac{\mathrm{d}q}{\mathrm{d}t} + \dfrac{1}{T}\left(\dfrac{1}{\sqrt{3}\,S^\mathrm{sys}}((v_b - v_c)i_a + (v_c - v_a)i_b + (v_a - v_b)i_c) - q\right) \\
0 &= -\dfrac{\mathrm{d}\theta}{\mathrm{d}t} + \omega \\
0 &= -\dfrac{\mathrm{d}x}{\mathrm{d}t} + K_I v_q
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
0 &= -v_\mathrm{rms} + \sqrt{v_\mathrm{ms}} \\
0 &= -\omega + \omega^\mathrm{sys} + K_P v_q + x \\
0 &= -f + \dfrac{1}{\omega^\mathrm{sys}}\omega
\end{aligned}
```

On a balanced bus, $v_\mathrm{rms}$ is the line-to-line RMS voltage.
For $v_\mathrm{ms} \le 0$ the square root and its derivative are taken as zero.

### Coupling Terms

None.

## Initialization

### Initial Values

Symbol | Units | JSON | Description | Default
------ | ----- | ---- | ----------- | -------
$\mathbf{i}$ | [A] | `i` | Three currents in terminal order | Required
$v_\mathrm{rms}$ | [p.u.] | `vrms` | Line-to-line RMS voltage on the bus base | Required
$\theta$ | [rad] | `theta` | Angle of the d axis | Required
$\omega$ | [rad/s] | `omega` | Angular frequency | Required
$f$ | [p.u.] | `freq` | Frequency on the system base | Required
$p$ | [p.u.] | `p` | Active power on the system base | Required
$q$ | [p.u.] | `q` | Reactive power on the system base | Required

### Initialization Validation

Supply the six outputs as real scalars with $f = \omega / \omega^\mathrm{sys}$.
A connected `i` must match the source in all three phases, including any
imaginary parts. An open `i` requires three real constants.

At the initial time $v_q = 0$. The RMS voltage must be nonnegative and the
three filter derivatives must be zero. These checks apply at the initial
instant. For steady tracking on an energized bus, supply balanced voltages
and currents at $\omega$ with the phase-a voltage at angle $\theta$.

```math
\begin{aligned}
v_\mathrm{ms} &\leftarrow v_\mathrm{rms}^2 \\
\dfrac{\mathrm{d}\theta}{\mathrm{d}t} &\leftarrow \omega \\
x &\leftarrow \omega - \omega^\mathrm{sys}
\end{aligned}
```

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`vms` | [p.u.] | Mean-square voltage |
`p` | [p.u.] | Active power | Output
`q` | [p.u.] | Reactive power | Output
`theta` | [rad] | Angle | Output
`x` | [rad/s] | Integrator state |
`vrms` | [p.u.] | Line-to-line RMS voltage | Output
`omega` | [rad/s] | Angular frequency | Output
`freq` | [p.u.] | Frequency | Output
