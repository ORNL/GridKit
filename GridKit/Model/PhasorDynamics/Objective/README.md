# SignalObjective

Integrand of the objective in the deviation of a signal from its reference.
The objective of a system is the time integral of the sum of its integrands.

## Model Parameters

Symbol           | Units       | JSON  | Description             | Typical Value | Note
-----------------|-------------|-------|-------------------------|---------------|-----
$K_l$            | unspecified | `Kl`  | Linear weight           | 0.0           |
$K_q$            | unspecified | `Kq`  | Quadratic weight        | 1.0           |
$u^\mathrm{ref}$ | unspecified | `ref` | Reference of the signal | 0.0           |

### Parameter Validation

None.

### Model Derived Parameters

None.

## Model Ports

Name    | Port  | Init  | Description
--------|-------|-------|------------------------
`input` | Input | Known | Signal of the objective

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

Symbol | Units       | Description             | Note
-------|-------------|-------------------------|--------------------
$u$    | unspecified | Signal of the objective | Signal port `input`

## Model Equations

### Internal Equations

#### Differential

None.

#### Algebraic

None.

### External Equations

```math
\begin{aligned}
  \Delta g &+= K_l\left(u-u^\mathrm{ref}\right)+K_q\left(u-u^\mathrm{ref}\right)^2
\end{aligned}
```

$g$ is the integrand of the objective.

## Initialization

None.

## Monitors

None.
