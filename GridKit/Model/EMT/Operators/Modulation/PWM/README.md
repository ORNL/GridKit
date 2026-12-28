# PWM Model

`PWM` turns the modulation signals of the $N$ legs of a converter into smooth
switching functions. The legs share a carrier. A large $\mu$ resolves each
pulse, and a small one leaves the duty ratios without switching ripple.
[Bridge](../../../Component/Converter/Bridge/README.md) has three legs, and
[DcDc](../../../Component/Converter/DcDc/README.md) and the cell supplies of
[Mmc](../../../Component/Converter/Mmc/README.md) have one.

It has no variables. The converter that owns it reads its parameters and
evaluates it inside its own equations.

## Block Diagram

None.

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$f_\mathrm{c}$ | [Hz] | `fc` | Carrier frequency | Required, positive
$\alpha$ | [-] | `alignment` | Position of the pulse in the carrier period | From $0$ to $1$, defaults to $0.5$
$\mathrm{injection}$ | [-] | `injection` | Whether the legs add a zero-sequence signal | Defaults to `true`, only with three legs
$k_0$ | [-] | `k0` | Share of the zero state given to the upper switches | From $0$ to $1$, defaults to $0.5$, only with three legs
$\mu$ | $[\mathrm{s}^{-1}]$ | `mu` | Smoothing scale of the switching edges | Positive, defaults to $240$

### Parameter Validation

```math
\begin{aligned}
f_\mathrm{c}, \mu &> 0 \\
0 &\le \alpha \le 1 \\
0 &\le k_0 \le 1
\end{aligned}
```

### Model Derived Parameters

The carrier period and its ratio to the width of a switching edge are

```math
\begin{aligned}
T &= \dfrac{1}{f_\mathrm{c}} \\
c &= \mu T
\end{aligned}
```

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$\mathbf{m}$ | `m` | Input | [-] | Modulation signals | $\mathbf{m} \in \mathbb{R}^N$
$\mathbf{s}$ | `s` | Output | [-] | Switching functions of the upper switches | $\mathbf{s} \in \mathbb{R}^N$

The modulation signals must give duty ratios from $0$ to $1$. The switching
functions are then from $0$ to $1$, too.

## Submodels

None.

### Submodel Validation

None.

### Submodel Wiring

None.

## Model Variables

### Internal Variables

#### Differential

None.

#### Algebraic

None.

### External Variables

#### Differential

None.

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$\mathbf{m}$ | [-] | Modulation signals | $\mathbf{m} \in \mathbb{R}^N$

## Model Equations

With $m^{\max}$ and $m^{\min}$ the largest and the smallest modulation signal
by the shared [maximum](../../../../../CommonMath.md#maximum) and
[minimum](../../../../../CommonMath.md#minimum), the zero-sequence signal is

```math
m_0 =
\begin{cases}
-\left((1 - 2k_0) + k_0 m^{\max} + (1 - k_0)m^{\min}\right), & \text{injection} \\
0, & \text{otherwise}
\end{cases}
```

The duty ratios and the edges of the pulse in carrier period $k$ are

```math
\begin{aligned}
d_n &= \dfrac{1}{2}(1 + m_n + m_0) \\
a_{n,k} &= T(k + \alpha(1 - d_n)) \\
b_{n,k} &= a_{n,k} + T d_n
\end{aligned}
```

Every pulse uses the duty ratios of the present time. Alignment $\alpha = 0$
fixes the rising edge at the start of the period, $\alpha = 1$ fixes the
falling edge at its end, and $\alpha = 0.5$ centers the pulse.

### Internal Equations

#### Differential

None.

#### Algebraic

None.

### External Equations

With the logistic function $\sigma(t) = 1/(1 + \exp(-\mu t))$,

```math
s_n \leftarrow \sum_{k\in\mathbb{Z}}
  \left(\sigma(t - a_{n,k}) - \sigma(t - b_{n,k})\right)
```

Its mean over the carrier period is $d_n$ at a constant duty ratio. The model
evaluates the sum in one of three ways:

- For $c \ge \sqrt{2}\pi$ it sums the pulses of the 10 nearest carrier periods
  on each side.
- For a smaller $c$ it sums the first 10 carrier harmonics about $d_n$.
- With $z = 2\pi^2/c$, $8z e^{-z}$ bounds both $|s_n - d_n|$ and
  $|\partial s_n/\partial d_n - 1|$. Once this bound is at most a quarter of
  the machine epsilon, $s_n = d_n$.

## Initialization

None.

## Monitors

None.
