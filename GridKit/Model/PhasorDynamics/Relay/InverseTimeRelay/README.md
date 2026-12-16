# InverseTimeRelay

The relay operates on the magnitude of a complex input and holds its trip command until reinitialized. The travel rate approximates the operate and timed-reset curves of [IEEE C37.112](https://standards.ieee.org/ieee/C37.112/7036/).

## Model Parameters

| Symbol | Units | JSON | Description |
|---|---|---|---|
| $u_\mathrm{pickup}$ | [p.u.] | `pickup` | Pickup magnitude |
| $D$ | [-] | `TD` | Time dial |
| $A$ | [s] | `A` | Curve coefficient |
| $B$ | [s] | `B` | Curve offset |
| $\alpha$ | [-] | `alpha` | Curve exponent |
| $t_r$ | [s] | `tr` | Reset constant |
| $T_s$ | [s] | `Ts` | Trip latch response time |

### Parameter Validation

```math
\begin{aligned}
  u_\mathrm{pickup} &> 0 \\
  D &> 0 \\
  A &> 0 \\
  B &\ge 0 \\
  \alpha &> 0 \\
  t_r &> 0 \\
  T_s &> 0
\end{aligned}
```

## Model Ports

Name         | Port   | Init  | Description
-------------|--------|-------|---------------------------------
`input_real` | Input  | Known | Required real component
`input_imag` | Input  | Known | Required imaginary component
`trip`       | Output | Known | Required trip command

Use the same system base for the input and `pickup`.
In this example, the relay measures the [Branch](../../Branch/README.md) current at bus 1 and trips that terminal.

```json
[
  {"class": "Branch", "id": "L", "ports": {"bus1": 1, "bus2": 2, "ir1": 101, "ii1": 102, "trip1": 103},
   "params": {"X": 0.1}},
  {"class": "InverseTimeRelay", "id": "R", "ports": {"input_real": 101, "input_imag": 102, "trip": 103},
   "params": {"pickup": 1.0, "TD": 1.0, "A": 0.14, "B": 0.1, "alpha": 0.02, "tr": 1.0, "Ts": 0.01}}
]
```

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

Symbol | Units  | Description               | Note
-------|--------|---------------------------|-----
$u_r$  | [p.u.] | Real input component      | `input_real`
$u_i$  | [p.u.] | Imaginary input component | `input_imag`

## Model Equations

Smooth functions: [`sigmoid`](../../../../CommonMath.md#logistic-function) ($\sigma$),
[`ramp`](../../../../CommonMath.md#ramp) ($\rho$),
[`antiwindup`](../../../../CommonMath.md#antiwindup),
[`latch`](../../../../CommonMath.md#latch).

For readability, define:

```math
\begin{aligned}
  d &= \dfrac{u_r^2 + u_i^2}{u_\mathrm{pickup}^2} - 1 \\
  p &= \sigma(20d) \\
  K &= (1 + p\,d)^{\alpha/2} - 1 \\
  f_x &= \dfrac{K}{D(A + B\,\rho(K))} + \dfrac{(1 - p)d}{D t_r}
\end{aligned}
```

The travel rate is zero at pickup. The factor of 20 keeps the reset weight
below $10^{-4}$ at 1.001 times pickup.

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x} + (1 - s)\,\text{antiwindup}(x, f_x; 0, 1) \\
  0 &= -\dot{s} + \dfrac{1}{T_s}\text{latch}(s, \sigma(x - 1), 0; 1/4)
\end{aligned}
```

#### Algebraic

None.

### Coupling Terms

#### Signal Inlet Terms

The relay reads $u_r$ and $u_i$ on system base.

#### Signal Outlet Terms

The relay publishes $s$ as `trip`. The latch holds above $s=1/4$ so that a
breaker opening at $s=1/2$ cannot clear the trip by removing the overload.

## Initialization

```math
\begin{aligned}
  x &\leftarrow 0 \\
  s &\leftarrow 0
\end{aligned}
```

Initialize $\dot{x}$ and $\dot{s}$ from the differential equations.

## Monitors

Monitor     | Units  | Description             | Note
------------|--------|-------------------------|-----------------------
`input_mag` | [p.u.] | Input magnitude         | $\sqrt{u_r^2 + u_i^2}$
`x`         | [-]    | Normalized relay travel | $x$
`trip`      | [-]    | Trip command            | $s$
