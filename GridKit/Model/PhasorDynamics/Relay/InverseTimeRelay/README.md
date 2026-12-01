# InverseTimeRelay

An inverse-time overcurrent relay. Relay travel drives a trip latch that holds until reinitialized. The travel rate approximates the operate and timed-reset curves of [IEEE C37.112](https://standards.ieee.org/ieee/C37.112/7036/).

## Model Parameters

| Symbol | Units | JSON | Description |
|---|---|---|---|
| $I_\mathrm{pickup}$ | [p.u.] | `Ipickup` | Pickup current |
| $D$ | [-] | `TD` | Time dial |
| $A$ | [s] | `A` | Curve coefficient |
| $B$ | [s] | `B` | Curve offset |
| $\alpha$ | [-] | `alpha` | Curve exponent |
| $t_r$ | [s] | `tr` | Reset constant |
| $T_s$ | [s] | `Ts` | Trip latch response time |

### Parameter Validation

```math
\begin{aligned}
  I_\mathrm{pickup} &> 0 \\
  D &> 0 \\
  A &> 0 \\
  B &\ge 0 \\
  \alpha &> 0 \\
  t_r &> 0 \\
  T_s &> 0
\end{aligned}
```

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|-----------------------------------------------
`ir`   | Input  | Known | Required measured current, real component
`ii`   | Input  | Known | Required measured current, imaginary component
`trip` | Output | Known | Required trip command

## Model Variables

### Internal Variables

#### Differential

Symbol | Units | Description             | Note
-------|-------|-------------------------|---------------------
$x$    | [-]   | Normalized relay travel | Nominal limits $[0,1]$
$s$    | [-]   | Trip command            | `trip`

#### Algebraic

None.

### External Variables

#### Differential

None.

#### Algebraic

Symbol | Units  | Description                           | Note
-------|--------|---------------------------------------|-----
$I_r$  | [p.u.] | Measured current, real component      | `ir`
$I_i$  | [p.u.] | Measured current, imaginary component | `ii`

## Model Equations

Smooth functions: [`sigmoid`](../../../../CommonMath.md#logistic-function) ($\sigma$),
[`ramp`](../../../../CommonMath.md#ramp) ($\rho$),
[`antiwindup`](../../../../CommonMath.md#antiwindup),
[`latch`](../../../../CommonMath.md#latch).

For readability, define:

```math
\begin{aligned}
  d &= \dfrac{I_r^2 + I_i^2}{I_\mathrm{pickup}^2} - 1 \\
  p &= \sigma(d) \\
  K &= (1 + p\,d)^{\alpha/2} - 1 \\
  f_x &= \dfrac{K}{D(A + B\,\rho(K))} + \dfrac{(1 - p)d}{D t_r}
\end{aligned}
```

The signed travel rate $f_x$ is zero at pickup ($d = 0$).

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x} + (1 - s)\,\text{antiwindup}(x, f_x; 0, 1) \\
  0 &= -\dot{s} + \dfrac{1}{T_s}\text{latch}(s, \sigma(x - 1), 0)
\end{aligned}
```

#### Algebraic

None.

### External Equations

None.

## Initialization

```math
\begin{aligned}
  x &\leftarrow 0 \\
  s &\leftarrow 0
\end{aligned}
```

Initialize $\dot{x}$ and $\dot{s}$ from the differential equations.

## Monitors

Monitor | Units  | Description                | Note
--------|--------|----------------------------|-----------------------
`im`    | [p.u.] | Measured current magnitude | $\sqrt{I_r^2 + I_i^2}$
`x`     | [-]    | Normalized relay travel    | $x$
`trip`  | [-]    | Trip command               | $s$
