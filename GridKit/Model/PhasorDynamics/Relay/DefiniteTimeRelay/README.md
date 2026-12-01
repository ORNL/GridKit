# DefiniteTimeRelay

A definite-time relay with optional lockout. Each relay models one
[element](../README.md#elements).

## Notes

- The relay measures current, voltage, or frequency. Its `trip` output can drive
  either `trip1` or `trip2` on a [Branch](../../Branch/README.md), which opens the
  terminal as $s$ rises through $1/2$.
- The element operates above $M_\mathrm{pickup}$ if
  $M_\mathrm{pickup} > M_\mathrm{ref}$ and below it otherwise.
- If pickup clears before trip, accumulated travel decays with time constant $T_r$.
  With lockout, the trip holds until reinitialized. Without lockout, the
  trip clears when pickup drops out.

## Model Parameters

| Symbol | Units | JSON | Description |
|---|---|---|---|
| $M_\mathrm{pickup}$ | [p.u.] | `Mpickup` | Pickup level |
| $M_\mathrm{ref}$ | [p.u.] | `Mref` | Reference level (0 for current, 1 for voltage and frequency) |
| $T_\mathrm{trip}$ | [s] | `Ttrip` | Nominal time from $x=0$ to $x=1$ at full pickup |
| $T_r$ | [s] | `Tr` | Travel reset time constant |
| $T_s$ | [s] | `Ts` | Trip latch response time |
| $s_\mathrm{lock}$ | [boolean] | `Lockout` | `true` (default) for lockout, `false` for self-reset |

### Parameter Validation

```math
\begin{aligned}
  M_\mathrm{pickup} &> 0 \\
  M_\mathrm{ref} &\ge 0 \\
  M_\mathrm{pickup} &\ne M_\mathrm{ref} \\
  T_\mathrm{trip} &> 0 \\
  T_r &> 0 \\
  T_s &> 0
\end{aligned}
```

All real parameters are required and must be finite.

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|-------------------------------------------
`mr`   | Input  | Known | Required measured quantity, real component
`mi`   | Input  | Known | Measured quantity, imaginary component
`trip` | Output | Known | Required trip command

Unattached `mi` defaults to zero, so absolute frequency uses `mr` alone.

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

Symbol | Units  | Description                            | Note
-------|--------|----------------------------------------|-----
$m_r$  | [p.u.] | Measured quantity, real component      | `mr`
$m_i$  | [p.u.] | Measured quantity, imaginary component | `mi`

## Model Equations

Smooth functions: [`sigmoid`](../../../../CommonMath.md#logistic-function) ($\sigma$),
[`antiwindup`](../../../../CommonMath.md#antiwindup),
[`latch`](../../../../CommonMath.md#latch).

For readability, define:

```math
\begin{aligned}
  d &= \dfrac{m_r^2 + m_i^2 - M_\mathrm{pickup}^2}{M_\mathrm{pickup}^2 - M_\mathrm{ref}^2} \\
  p &= \sigma(d) \\
  f_x &= \dfrac{p}{T_\mathrm{trip}} - \dfrac{(1 - p)x}{T_r}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x} + (1 - s_\mathrm{lock} s)\,\text{antiwindup}(x, f_x; 0, 1) \\
  0 &= -\dot{s} + \dfrac{1}{T_s}\text{latch}(s, \sigma(x - 1), (1 - s_\mathrm{lock})(1 - p))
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

Monitor | Units  | Description                 | Note
--------|--------|-----------------------------|-----------------------
`m`     | [p.u.] | Measured quantity magnitude | $\sqrt{m_r^2 + m_i^2}$
`x`     | [-]    | Normalized relay travel     | $x$
`trip`  | [-]    | Trip command                | $s$
