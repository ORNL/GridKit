# PWM Model

`PWM` turns the modulation signals of the $N$ legs of a converter into smooth
switching functions. The legs share a carrier. A large $\mu$ resolves each
pulse, and a small one leaves the duty ratios without switching ripple.
[Bridge](../../../Component/Converter/Bridge/README.md) has three legs, and
[DcDc](../../../Component/Converter/DcDc/README.md) and the cell supplies of
[Mmc](../../../Component/Converter/Mmc/README.md) have one.

## Block Diagram

None.

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$f_{\mathrm{c}}$ | [Hz] | `fc` | Carrier frequency | Required, positive
$\mu$ | [s$^{-1}$] | `mu` | Switching-edge smoothing scale | Default $240$
$\alpha$ | [-] | `alignment` | Position of the pulse in the carrier period | Default $0.5$
$\mathrm{injection}$ | [-] | `injection` | Zero-sequence signal | Default `true`, only with three legs
$k_0$ | [-] | `k0` | Share of the zero state given to the upper switches | Default $0.5$

### Parameter Validation

```math
\begin{aligned}
f_{\mathrm{c}} &> 0, \quad \mu > 0 \\
0 &\le \alpha \le 1 \\
0 &\le k_0 \le 1
\end{aligned}
```

### Model Derived Parameters

```math
T = \dfrac{1}{f_{\mathrm{c}}}
```

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$\mathbf{m}$ | `m` | Input | [-] | Modulation signals | $\mathbf{m} \in \mathbb{R}^N$
$\mathbf{s}$ | `s` | Output | [-] | Switching functions | $\mathbf{s} \in \mathbb{R}^N$

The modulation signals must give duty ratios $0 \le d_n \le 1$. Each
switching function satisfies $0 \le s_n \le 1$. The converter that owns the
operator evaluates it inside its own equations.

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

None.

## Model Equations

The model uses the smooth [`max`](../../../../../CommonMath.md#maximum)
and [`min`](../../../../../CommonMath.md#minimum) functions and the logistic
$\sigma(t)=1/(1+\exp(-\mu t))$.

With $m^{\max}$ and $m^{\min}$ the largest and smallest modulation signals,
the zero-sequence signal is

```math
m_0 =
\begin{cases}
-\left[(1 - 2k_0) + k_0 m^{\max} + (1 - k_0)m^{\min}\right], & \text{injection} \\
0, & \text{otherwise}
\end{cases}
```

The duty ratios are

```math
\mathbf{d} = \dfrac{1}{2}(1 + \mathbf{m} + m_0)
```

For each integer $k$, the pulse-edge vectors are

```math
\begin{aligned}
\mathbf{a}_k &= [k+\alpha(1-\mathbf{d})]T \\
\mathbf{b}_k &= \mathbf{a}_k+T\mathbf{d}
\end{aligned}
```

Every pulse uses the duty ratios of the present time.
Alignment $\alpha=0$ fixes the rising edge at the period start,
$\alpha=1$ fixes the falling edge at the period end, and
$\alpha=\frac{1}{2}$ centers the pulse.

### Internal Equations

#### Differential

None.

#### Algebraic

None.

### External Equations

```math
\mathbf{s} \leftarrow \sum_{k\in\mathbb{Z}}
  \left[\sigma(t-\mathbf{a}_k)-\sigma(t-\mathbf{b}_k)\right]
```

The fixed-duty carrier-period mean is $\mathbf{d}$. With $c=\mu T$, the model
sums the nearest pulses for $c \ge \sqrt{2}\pi$ and otherwise evaluates the
carrier harmonics about that mean. In the harmonic range, $8z e^{-z}$ bounds
both $|s_n-d_n|$ and $|\partial s_n/\partial d_n-1|$, where $z=2\pi^2/c$.
When this bound is at most one quarter of machine epsilon, the model uses
$\mathbf{s}=\mathbf{d}$ directly in the residual and Jacobian.

## Initialization

None.

## Monitors

None.
