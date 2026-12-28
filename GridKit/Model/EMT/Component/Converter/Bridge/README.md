# Bridge Model

`Bridge` represents a three-phase two-level converter between a DC link and an
LCL filter. The switching functions $\mathbf{s}$ of its legs follow the
modulation signals at angle $\theta$. The currents of $N_p$ identical
converters are injected into the EMT bus, and each converter has its own DC
link.

## Block Diagram

None.

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$N_p$ | [-] | `Np` | Number of identical converters in parallel at the bus, each with its own DC link | Positive integer, defaults to $1$
$R_s$ | $[\Omega]$ | `Rs` | Converter-side resistance | Nonnegative, defaults to $0$
$L_s$ | [H] | `Ls` | Converter-side inductance | Required, positive
$C$ | [F] | `C` | Filter capacitance | Required, positive
$G$ | [S] | `G` | Conductance in parallel with the filter capacitor | Nonnegative, defaults to $0$
$R_d$ | $[\Omega]$ | `Rd` | Damping resistance in series with the filter capacitor | Nonnegative, defaults to $0$
$R_g$ | $[\Omega]$ | `Rg` | Grid-side resistance | Nonnegative, defaults to $0$
$L_g$ | [H] | `Lg` | Grid-side inductance | Required, positive
$f_\mathrm{c}$ | [Hz] | `fc` | Carrier frequency | Required, positive
$\alpha$ | [-] | `alignment` | Position of the pulse in the carrier period | From $0$ to $1$, defaults to $0.5$
$\mathrm{injection}$ | [-] | `injection` | Whether the legs add a zero-sequence signal | Defaults to `true`
$k_0$ | [-] | `k0` | Share of the zero state given to the upper switches | From $0$ to $1$, defaults to $0.5$
$\mu$ | $[\mathrm{s}^{-1}]$ | `mu` | Smoothing scale of the switching edges | Positive, defaults to $240$

### Parameter Validation

```math
\begin{aligned}
N_p &\in \mathbb{Z}_{>0} \\
L_s, L_g, C &> 0 \\
R_s, R_g, R_d, G &\ge 0
\end{aligned}
```

### Model Derived Parameters

None.

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$\mathbf{v}$, $\mathbf{i}$ | `bus` | Bus | [V], [A] | Injects the grid-side currents of all converters, phases a, b and c | $\mathbf{v}, \mathbf{i} \in \mathbb{R}^3$
$v_+$, $i_+$ | `vpos` | Bus | [V], [A] | Positive rail of the DC link | Scalar
$v_-$, $i_-$ | `vneg` | Bus | [V], [A] | Negative rail of the DC link | Scalar
$\theta$ | `theta` | Input | [rad] | Angle of the d axis | Optional connection
$\mathbf{m}_\mathrm{dq}$ | `mdq` | Input | [-] | Modulation signals, d then q | Optional connection, $\mathbf{m}_\mathrm{dq} \in \mathbb{R}^2$
$\mathbf{i}_g$ | `ig` | Output | [A] | Grid-side currents into the bus, of one converter | Optional connection, $\mathbf{i}_g \in \mathbb{R}^3$
$\mathbf{i}_\mathrm{dq}$ | `idq` | Output | [A] | Converter-side currents, d then q | Optional connection, $\mathbf{i}_\mathrm{dq} \in \mathbb{R}^2$
$\mathbf{v}_\mathrm{o,dq}$ | `vodq` | Output | [V] | Capacitor voltages, d then q | Optional connection, $\mathbf{v}_\mathrm{o,dq} \in \mathbb{R}^2$

The angle may come from [Pmu](../../../Operators/Reference/Pmu/README.md) and
the modulation signals from
[CurrentControl](../../Controller/CurrentControl/README.md).

## Submodels

Symbol | Description | Type | Order | JSON | Inputs | Outputs
------ | ----------- | ---- | ----- | ---- | ------ | -------
$\mathbf{p}$ | Switching functions of the upper switches | [PWM](../../../Operators/Modulation/PWM/README.md) | $0$ | `fc`, `alignment`, `injection`, `k0`, `mu` | $\mathbb{R}^3$ | $\mathbb{R}^3$

### Submodel Validation

None beyond that of [PWM](../../../Operators/Modulation/PWM/README.md#parameter-validation).

### Submodel Wiring

The input of $\mathbf{p}$ is the modulation signal $\mathbf{m}$ of each leg,
and its output sets $\mathbf{s}$.

## Model Variables

### Internal Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$i_n$ | [A] | Converter-side current |
$v_{\mathrm{o},n}$ | [V] | Capacitor voltage |
$i_{g,n}$ | [A] | Grid-side current into the bus, of one converter |

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$s_n$ | [-] | Switching function of the upper switch of each leg |
$i_d$, $i_q$ | [A] | Converter-side currents on the d and q axes |
$v_{\mathrm{o},d}$, $v_{\mathrm{o},q}$ | [V] | Capacitor voltages on the d and q axes |

### External Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$v_n$ | [V] | Bus phase voltage | A residual uses $\mathrm{d}v_n/\mathrm{d}t$
$v_+$ | [V] | Voltage of the positive rail | A residual uses $\mathrm{d}v_+/\mathrm{d}t$
$v_-$ | [V] | Voltage of the negative rail | A residual uses $\mathrm{d}v_-/\mathrm{d}t$

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$v_n$ | [V] | Bus phase voltage | No residual uses $\mathrm{d}v_n/\mathrm{d}t$
$v_+$ | [V] | Voltage of the positive rail | No residual uses $\mathrm{d}v_+/\mathrm{d}t$
$v_-$ | [V] | Voltage of the negative rail | No residual uses $\mathrm{d}v_-/\mathrm{d}t$
$\theta$ | [rad] | Angle of the d axis | Signal input
$m_d$, $m_q$ | [-] | Modulation signals on the d and q axes | Signal input

## Model Equations

With the phase offsets $\gamma_a = 0$, $\gamma_b = -2\pi/3$ and
$\gamma_c = +2\pi/3$, the modulation signal of each leg and the voltage behind
the damping resistance are

```math
\begin{aligned}
m_n &= m_d\cos(\theta + \gamma_n) - m_q\sin(\theta + \gamma_n) \\
v_{f,n} &= v_{\mathrm{o},n} + R_d(i_n - i_{g,n}),
\quad n \in \{a, b, c\}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
0 &= -\dfrac{\mathrm{d}i_n}{\mathrm{d}t}
     + \dfrac{1}{L_s}\left(v_- + s_n(v_+ - v_-) - v_{f,n} - R_s i_n\right) \\
0 &= -\dfrac{\mathrm{d}v_{\mathrm{o},n}}{\mathrm{d}t}
     + \dfrac{1}{C}\left(i_n - i_{g,n} - G v_{\mathrm{o},n}\right) \\
0 &= -\dfrac{\mathrm{d}i_{g,n}}{\mathrm{d}t}
     + \dfrac{1}{L_g}\left(v_{f,n} - v_n - R_g i_{g,n}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
0 &= -\mathbf{s} + \mathbf{p}[\mathbf{m}] \\
0 &= -i_d + \dfrac{2}{3}\sum_n i_n\cos(\theta + \gamma_n) \\
0 &= -i_q - \dfrac{2}{3}\sum_n i_n\sin(\theta + \gamma_n) \\
0 &= -v_{\mathrm{o},d} + \dfrac{2}{3}\sum_n v_{\mathrm{o},n}\cos(\theta + \gamma_n) \\
0 &= -v_{\mathrm{o},q} - \dfrac{2}{3}\sum_n v_{\mathrm{o},n}\sin(\theta + \gamma_n)
\end{aligned}
```

### External Equations

The converter is a device of the [bus current balance](../../../Bus/README.md#model-equations)
at the EMT bus and at each rail:

```math
\begin{aligned}
\mathbf{i} &\leftarrow N_p\,\mathbf{i}_g \\
i_+ &\leftarrow -\sum_n s_n i_n \\
i_- &\leftarrow -\sum_n (1 - s_n) i_n
\end{aligned}
```

## Initialization

### Initial Values

Symbol | Units | JSON | Description | Default
------ | ----- | ---- | ----------- | -------
$\theta$ | [rad] | `theta` | Angle of the d axis | Required
$\mathbf{m}_\mathrm{dq}$ | [-] | `mdq` | Modulation signals, d then q | Required
$\mathbf{i}$ | [A] | `i` | Converter-side currents | Required
$\mathbf{v}_\mathrm{o}$ | [V] | `vo` | Capacitor voltages | Required
$\mathbf{i}_g$ | [A] | `ig` | Grid-side currents of one converter into the bus | Required
$\mathbf{i}_\mathrm{dq}$ | [A] | `idq` | Converter-side currents, d then q | Required
$\mathbf{v}_\mathrm{o,dq}$ | [V] | `vodq` | Capacitor voltages, d then q | Required

### Initialization Validation

The angle and the d–q signals are real constants. The initial switching
functions determine the derivatives of the converter-side currents and
the currents at the DC rails.

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`i` | [A] | Converter-side currents | $\mathbf{i} \in \mathbb{R}^3$
`vo` | [V] | Capacitor voltages | $\mathbf{v}_\mathrm{o} \in \mathbb{R}^3$
`ig` | [A] | Grid-side currents into the bus, of one converter | Output, $\mathbf{i}_g \in \mathbb{R}^3$
`s` | [-] | Switching function of the upper switch of each leg | $\mathbf{s} \in \mathbb{R}^3$
`idq` | [A] | Converter-side currents, d then q | Output, $\mathbf{i}_\mathrm{dq} \in \mathbb{R}^2$
`vodq` | [V] | Capacitor voltages, d then q | Output, $\mathbf{v}_\mathrm{o,dq} \in \mathbb{R}^2$
