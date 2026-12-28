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

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$\mathbf{u}$ | `u` | Input | $[u]$ | Input vector | $\mathbf{u} \in \mathbb{R}^M$
$\mathbf{y}$ | `y` | Output | $[u]$ | Delayed output vector | $\mathbf{y} \in \mathbb{R}^M$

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
$\mathbf{u}$ | $[u]$ | Input vector | $\mathbf{u} \in \mathbb{R}^M$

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

The operator keeps the input at the accepted steps

```math
(t_j,\ \mathbf{u}_j), \qquad 0 = t_0 < t_1 < \cdots < t_n
```

back to the oldest value that a later step can read.

![Delay history record](../../../../../../docs/Figures/EMT/DelayHistory/diagram.png)

Figure 2: History of three delays, which share the accepted steps

Between consecutive accepted values, let $h = t_{j+1} - t_j$ and
$x = t - \tau - t_j$. For $0 < \omega h < 0.5$, the weights reproduce a
sinusoid at the initial angular frequency $\omega$.

```math
\mathbf{y}(t) =
\frac{\sin(\omega(h-x))}{\sin(\omega h)}\,\mathbf{u}_j +
\frac{\sin(\omega x)}{\sin(\omega h)}\,\mathbf{u}_{j+1}
```

For a constant initial input or a longer interval, the weights are
$1 - x/h$ and $x/h$.

### Steps Longer than the Delay

When $t - \tau > t_n$, the same formula uses the last accepted input and
the trial input at $t$. The trial weight enters both the residual and the
Jacobian, so the delay does not limit the step.

### Arrivals

A jump at a restart reaches the output after $\tau$ and restarts the
integrator there. A narrow peak or valley can fall entirely between steps.
The integrator stops at its delayed extremum without restarting, unless an
earlier step has already reached its leading flank.

Each input uses the solver's relative tolerance and the absolute tolerance
of the sending current, or the supplied scalar override. Two samples $a,b$
agree when

```math
|b-a| \leq \mathrm{atol} + \mathrm{rtol} \max(|a|,|b|).
```

Only changes outside this tolerance schedule a jump. A turn schedules a
stop if either neighboring value differs from the extremum by more than
this tolerance.

## Initialization

Supply the input as a phasor or a constant, which is also its value before
$t = 0$. The output at $t = 0$ is the input shifted by $\tau$.

## Monitors

None.
