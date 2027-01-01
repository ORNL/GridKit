# CommonMath

Autodiff-friendly approximations and control functions used by GridKit component models.

- [Primitives](#primitives)
- [Derived Functions](#derived-functions)
- [Control Blocks](#control-blocks)

## Primitives

| Symbol | Name | API | Description |
|--------|------|-----|-------------|
| $\sigma$ | Logistic Function | `sigmoid` | Smooth approximation to the Heaviside step function |
| $\rho$ | Ramp | `ramp` | Smooth approximation to the ramp function |
| $q$ | Quadratic Ramp | `qramp` | Smooth approximation to the quadratic ramp function |


The default scale $\mu$ of these functions is chosen such that $\sigma'(0)=f_{\text{sync}}$, where $f_{\text{sync}}$ is the fundamental frequency of the `PhasorDynamics` model. As $\mu\to\infty$, $\rho$ and $q$ converge to $\text{ReLU}$ and $\text{ReQU}$ everywhere, while $\sigma$ converges to $H$ for $x\ne0$.

### Logistic Function

The Heaviside function $H$ is a unit step, defined as:

```math
\begin{aligned}
  H(x)
    &=
      \begin{cases}
        0 & x\le 0 \\[0pt]
        1 & x\gt 0
      \end{cases}
\end{aligned}
```

We use the logistic function as a smooth approximation to the Heaviside function. This approximation is evaluated using the equivalent hyperbolic-tangent form below to avoid overflow when evaluating the exponential form directly.

```math
\begin{aligned}
  \sigma(x) = \dfrac{1}{2}\left(1+\tanh\left(\dfrac{\mu x}{2}\right)\right) &\approx H(x)  
\end{aligned}
```

![](../docs/Figures/CommonMath/sigmoid.svg)

### Ramp

The rectified linear unit $\text{ReLU}$ is a one-sided ramp:

```math
\begin{aligned}
  \text{ReLU}(x)
    &=
      \begin{cases}
        0 & x\le 0 \\[0pt]
        x & x\gt 0
      \end{cases}
\end{aligned}
```

We implement the Ramp function as the $\text{softplus}(x)$, non-negative approximation of $\text{ReLU}(x)$. We do not use $x\,\sigma(x)$ because it introduces a negative tail for $x \lt 0$, while $\text{softplus}(x)$ stays nonnegative.

```math
\begin{aligned}
  \rho(x)
  = \dfrac{1}{\mu}\ln(1+\exp(\mu x)) \approx \text{ReLU}(x)
\end{aligned}
```

![](../docs/Figures/CommonMath/ramp.svg)

Although $\rho(x)$ is real-analytic, the implemented form is an overflow-safe representation of the function:

```math
\begin{aligned}
  \rho(x) =
  \dfrac{x+\lvert x\rvert}{2}
  + \dfrac{1}{\mu}\ln\left(1+\exp(-\mu\lvert x\rvert)\right)
\end{aligned}
```

Evaluating the absolute value by sign gives the piecewise form:

```math
\rho(x)=
\begin{cases}
  \dfrac{1}{\mu}\ln(1+\exp(\mu x)) & x\le 0, \\[0pt]
  x+\dfrac{1}{\mu}\ln(1+\exp(-\mu x)) & x\gt 0.
\end{cases}
```

For the positive branch, rewrite the original definition as

```math
\begin{aligned}
\dfrac{1}{\mu}\ln\left(1+\exp(\mu x)\right)
&=\dfrac{1}{\mu}\ln\left(
  \exp(\mu x)\left(1+\exp(-\mu x)\right)\right) \\
&=x+\dfrac{1}{\mu}\ln\left(1+\exp(-\mu x)\right).
\end{aligned}
```

Hence, the implemented form is equivalent to the softplus definition and avoids overflow by evaluating the exponential only at nonpositive arguments.

### Quadratic Ramp

The rectified quadratic unit $\text{ReQU}$ is a one-sided quadratic ramp:

```math
\begin{aligned}
  \text{ReQU}(x)
    &=
      \begin{cases}
        0 & x\le 0 \\[0pt]
        x^2 & x\gt 0
      \end{cases}
\end{aligned}
```

We implement an approximation to $\text{ReQU}$ using the logistic function.

```math
\begin{aligned}
  q(x) = x^2\,\sigma(x) \approx \text{ReQU}(x) 
\end{aligned}
```

![](../docs/Figures/CommonMath/qramp.svg)

## Derived Functions

| Name | API | Description |
|------|-----|-------------|
| Saturation | `saturationCoefficients`, `saturation`, `saturationContribution` | Two-point saturation curve |
| Exciter gain | `effectiveExciterGain` | Effective field feedback gain at initialization |
| Maximum | `max` | Smooth binary maximum |
| Minimum | `min` | Smooth binary minimum |
| Clamp | `clamp` | Bounded saturation |
| Type I Deadband | `deadband1` | No-offset signed two-sided deadband |
| Type II Deadband | `deadband2` | Offset signed two-sided deadband |
| Slew | `slew` | Symmetric slew-rate limiter |
| Linear Segment | `linseg` | Saturated linear segment contribution |
| Above | `above` | Above-lower-limit indicator |
| Below | `below` | Below-upper-limit indicator |
| Inside | `inside` | Interior pulse indicator |
| Outside | `outside` | Outside-band indicator |
| Antiwindup | `antiwindup` | Anti-windup limited derivative |
| Latch | `latch` | Set-reset memory rate |

### Saturation

The integer device parameter `SatFunc` selects which quantity follows a
[quadratic ramp](#quadratic-ramp) $q$. Machines use the factor $S(x)$.
Exciters use the contribution $x S(x)$ directly, without dividing by voltage.

| `SatFunc` | Curve | Fit ordinate $y_i$ | `saturation` for $x>0$ | `saturationContribution` |
|-----------|-------|--------------------|-------------------------|--------------------------|
| 1 | Scaled quadratic | $x_i S_i$ | $S_B q(x-S_A)/x$ | $S_B q(x-S_A)$ |
| 2 | Quadratic | $S_i$ | $S_B q(x-S_A)$ | $x S_B q(x-S_A)$ |

`saturationCoefficients` fits the increasing branch of the underlying parabola
through $(x_1,y_1)$ and $(x_2,y_2)$ before smoothing the knee. Label the
reference point with nonzero ordinate as point 2 in the fit below. The
quadratic fit uses the second supplied point as its reference and the scaled
fit uses the first, switching if the reference ordinate is zero.

```math
\begin{aligned}
  r &= \sqrt{y_1/y_2} \\
  S_A &= \dfrac{r x_2-x_1}{r-1} \\
  S_B &= \dfrac{y_2}{(x_2-S_A)^2}
\end{aligned}
```

Two zero factors disable saturation. Otherwise the inputs must be positive
and distinct, with nonnegative factors increasing with input. A zero factor
at the lower input places the knee there. The scaled factor is zero for
$x\le 0$.

### Exciter Gain

`effectiveExciterGain` returns a nonzero configured $K_E$ unchanged.
For $K_E=0$ it computes $(V_R^{\max}/10-x S(x))/x$ at the initial field
voltage before speed multiplication. A zero divisor or nonfinite result
makes automatic initialization fail.

### Maximum

```math
\begin{aligned}
  \text{max}(x,y)
    &=
      \begin{cases}
        x & x\gt y \\[0pt]
        y & x\le y
      \end{cases} \\[0pt]
    &=y+\text{ReLU}(x-y)\approx y+\rho(x-y)
\end{aligned}
```

![](../docs/Figures/CommonMath/max.svg)

### Minimum

```math
\begin{aligned}
  \text{min}(x,y)
    &=
      \begin{cases}
        x & x\lt y \\[0pt]
        y & x\ge y
      \end{cases} \\[0pt]
    &=x-\text{ReLU}(x-y)\approx x-\rho(x-y)
\end{aligned}
```

![](../docs/Figures/CommonMath/min.svg)

### Clamp

The limits satisfy $\ell\le u$.

```math
\begin{aligned}
  \text{clamp}(x;\ell,u)
    &=
      \begin{cases}
        \ell & x\lt \ell \\[0pt]
        x    & \ell\le x\le u \\[0pt]
        u    & x\gt u
      \end{cases} \\[0pt]
    &\approx \ell+\rho(x-\ell)-\rho(x-u)
\end{aligned}
```

![](../docs/Figures/CommonMath/clamp.svg)

### Type I Deadband

The limits satisfy $\ell\le u$.

```math
\begin{aligned}
  \text{deadband1}(x;\ell,u)
    &=
      \begin{cases}
        x & x\lt \ell \\[0pt]
        0 & \ell\le x\le u \\[0pt]
        x & x\gt u
      \end{cases} \\[0pt]
    &\approx x\left[\sigma(\ell-x)+\sigma(x-u)\right]
\end{aligned}
```

![](../docs/Figures/CommonMath/deadband1.svg)

### Type II Deadband

The limits satisfy $\ell\le u$.

```math
\begin{aligned}
  \text{deadband2}(x;\ell,u)
    &=
      \begin{cases}
        x-\ell & x\lt \ell \\[0pt]
        0      & \ell\le x\le u \\[0pt]
        x-u    & x\gt u
      \end{cases} \\[0pt]
    &\approx \rho(x-u)-\rho(\ell-x)
\end{aligned}
```

![](../docs/Figures/CommonMath/deadband2.svg)

### Slew

The rate limit satisfies $r\ge0$.

```math
\begin{aligned}
  \text{slew}(f;r)
    &=
      \begin{cases}
        -r & f\lt -r \\[0pt]
        f  & -r\le f\le r \\[0pt]
        r  & f\gt r
      \end{cases} \\[0pt]
    &\approx -r+\rho(f+r)-\rho(f-r)
\end{aligned}
```

![](../docs/Figures/CommonMath/slew.svg)

### Linear Segment

The breakpoints satisfy $a<b$.

```math
\begin{aligned}
  \text{linseg}(x;a,b,h)
    &=
      \begin{cases}
        0                       & x\lt a \\[0pt]
        \dfrac{h}{b-a}(x-a)     & a\le x\le b \\[0pt]
        h                       & x\gt b
      \end{cases} \\[0pt]
    &\approx \dfrac{h}{b-a}\left[\rho(x-a)-\rho(x-b)\right]
\end{aligned}
```

![](../docs/Figures/CommonMath/linseg.svg)

### Above

```math
\begin{aligned}
  \text{above}(x;\ell)
    &=
      \begin{cases}
        0 & x\le \ell \\[0pt]
        1 & x\gt \ell
      \end{cases} \\[0pt]
    &\approx \sigma(x-\ell)
\end{aligned}
```

![](../docs/Figures/CommonMath/above.svg)

### Below

```math
\begin{aligned}
  \text{below}(x;u)
    &=
      \begin{cases}
        1 & x\lt u \\[0pt]
        0 & x\ge u
      \end{cases} \\[0pt]
    &\approx \sigma(u-x)
\end{aligned}
```

![](../docs/Figures/CommonMath/below.svg)

### Inside

The limits satisfy $\ell\le u$.

```math
\begin{aligned}
  \text{inside}(x;\ell,u)
    &=
      \begin{cases}
        1 & \ell\le x\le u \\[0pt]
        0 & \text{otherwise}
      \end{cases} \\[0pt]
    &\approx \sigma(x-\ell)+\sigma(u-x)-1
\end{aligned}
```

![](../docs/Figures/CommonMath/inside.svg)

### Outside

The limits satisfy $\ell\le u$.

```math
\begin{aligned}
  \text{outside}(x;\ell,u)
    &=
      \begin{cases}
        1 & x\lt \ell\ \lor\ x\gt u \\[0pt]
        0 & \text{otherwise}
      \end{cases} \\[0pt]
    &\approx \sigma(\ell-x)+\sigma(x-u)
\end{aligned}
```

![](../docs/Figures/CommonMath/outside.svg)

### Antiwindup

The limits satisfy $\ell\le u$.

```math
\begin{aligned}
  \text{antiwindup}(x,f;\ell,u)
    &=
      \begin{cases}
        f & \ell\lt x\lt u \\[0pt]
        f & x\le\ell\ \land\ f\gt 0 \\[0pt]
        f & x\ge u\ \land\ f\lt 0 \\[0pt]
        0 & \text{otherwise}
      \end{cases} \\[0pt]
  \phi_L
    &= \text{above}(x;\ell) \\[0pt]
  \phi_U
    &= \text{below}(x;u) \\[0pt]
  \phi(x,f)
    &= \phi_L\phi_U+(1-\phi_U)\sigma(-f)+(1-\phi_L)\sigma(f) \\[0pt]
  \text{antiwindup}(x,f;\ell,u)
    &\approx \phi(x,f)\,f
\end{aligned}
```

### Latch

The domain of the function is $x,a,b\in[0,1]$ and the range is $[-1,1]$.

```math
\begin{aligned}
  \text{latch}(x,a,b)
    &= (1-b)\left[a+(1-a)H(x-1/2)\right]-x \\[0pt]
    &\approx (1-b)\left[a+(1-a)\sigma(x-1/2)\right]-x
\end{aligned}
```

![Piecewise latch for all four set and reset combinations](../docs/Figures/CommonMath/latch.svg)

![Smooth latch for all four set and reset combinations](../docs/Figures/CommonMath/latch-smooth.svg)

- For $a=1$ and $b=0$, the output is $1-x$. 
- For $b=1$, the output is $-x$
regardless of $a$.
- For $a=b=0$, the piecewise function is zero at $x=\{0,1\}$. The zeros of the smooth approximation approaches $x=\{0,0.5,1\}$ as $\mu\to\infty$.

## Control Blocks

| Name | API | Description |
|------|-----|-------------|
| Lead-lag | `leadlag` | First-order lead-lag output |

### Lead-lag

For input $u$ and lag state $x$, the lag time constant satisfies $T_\mathrm{lag}\ne0$.

```math
\begin{aligned}
  \text{leadlag}(u,x;T_\mathrm{lead},T_\mathrm{lag})
    &= x+\dfrac{T_\mathrm{lead}}{T_\mathrm{lag}}(u-x)
\end{aligned}
```
