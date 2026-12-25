# Delay Model

`Delay` applies one transport delay to the $M$ entries of a vector:

```math
\mathbf{y}(t) = \mathbf{u}(t - \tau)
```

It has no variables. The model that owns it gives its input at every accepted
step and reads its output in the residual.

## Block Diagram

![Delay operator block diagram](../../../../../../docs/Figures/EMT/Delay/diagram.png)

Figure 1: Delay model

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$\tau$ | [s] | `tau` | Delay | Required, positive

### Parameter Validation

```math
\tau > 0
```

### Model Derived Parameters

None.

## Model Ports

None.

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

### Internal Equations

#### Differential

None.

#### Algebraic

None.

### External Equations

```math
\mathbf{y} \leftarrow \mathbf{u}(t - \tau)
```

## History

The operator keeps the input and its derivative at the accepted steps

```math
(t_j,\ \mathbf{u}_j,\ \mathbf{u}'_j), \qquad 0 = t_0 < t_1 < \cdots < t_n
```

back to the oldest value that a later step can read.

![Delay history record](../../../../../../docs/Figures/EMT/DelayHistory/diagram.png)

Figure 2: Delay history

Between two steps no longer than the delay, with $h = t_{j+1} - t_j$ and
$r = (t - \tau - t_j)/h$, the output is the cubic through both values and
slopes:

```math
\begin{aligned}
\mathbf{y} ={}& (1 - r)^2(1 + 2r)\,\mathbf{u}_j + r(1 - r)^2 h\,\mathbf{u}'_j \\
  &+ r^2(3 - 2r)\,\mathbf{u}_{j+1} - r^2(1 - r)h\,\mathbf{u}'_{j+1}
\end{aligned}
```

### Steps Longer than the Delay

A step to $t$ longer than the delay reads the input inside itself. With
$h = t - t_n$ and $r = 1 - \tau/h$, the output is the parabola through the
last value and slope and the value at $t$:

```math
\mathbf{y} = (1 - r^2)\,\mathbf{u}_n + r(1 - r)h\,\mathbf{u}'_n + r^2\,\mathbf{u}(t)
```

The weight $r^2$ of the present input enters the residual and the Jacobian, so
the delay does not limit the step.

### Arrivals

The integrator restarts at the arrival of a jump, a delay after the restart
that caused it. It also stops at the arrival of a turn of the input narrower
than the delay, since a later step could pass over the whole pulse.

## Initialization

Supply the input as a phasor or a constant, which is also its value before $t = 0$. The
output at $t = 0$ is the input shifted by $\tau$.

## Monitors

None.
