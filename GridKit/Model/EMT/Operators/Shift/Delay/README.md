# Delay Model

`Delay` shifts a vector signal in time. Each path of
[Propagation](../Propagation/README.md) shares one travel time across all
$K$ entries of its fitted response.

```math
\mathbf{y}(t)=\mathbf{u}(t-\tau)
```

## Block Diagram

![Delay operator block diagram](../../../../../../docs/Figures/EMT/Delay/diagram.png)

Figure 1: Delay model

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$\tau$ | [s] | `tau` | Travel time | Finite and positive

## History Realization

Each accepted step records $(t_j,\mathbf u_j,\mathbf u'_j)$. The history
retains the bracket of the current lookup and all later samples. It adds
no DAE rows. Monitor samples and rejected trials leave the history unchanged.

![Delay history record and per-channel taps](../../../../../../docs/Figures/EMT/DelayHistory/diagram.png)

Figure 2: History lookups at different travel times

### Interpolation

For $\xi=t-\tau$ between accepted times $t_j$ and $t_{j+1}$, use cubic
Hermite interpolation in each entry of the vector.

```math
\begin{aligned}
h_j &= t_{j+1}-t_j,\qquad \theta = (\xi-t_j)/h_j \\
u(\xi)
  &= (1-\theta)^2(1+2\theta)\,u_j
   + \theta(1-\theta)^2\,h_j\,u'_j \\
  &\quad
   + \theta^2(3-2\theta)\,u_{j+1}
   - \theta^2(1-\theta)\,h_j\,u'_{j+1}
\end{aligned}
```

When $\xi>t_n$, the latest accepted time, the trial step spans the delay.
With $h=t-t_n$ and $\theta=1-\tau/h$, the interpolant uses the trial value
directly.

```math
u(\xi) = (1-\theta^2)u_n + h\theta(1-\theta)u'_n + \theta^2 u(t)
```

The Jacobian includes the factor $\theta^2$ multiplying the trial response.
The accepted interval keeps this polynomial so a restart sees the same
delayed value.

### Events

A restart records both limits at the event time. A jump at $t_e$ reaches
the output at $t_e+\tau$. The solver lands on the left limit and resumes
from the right limit. Paths arriving together share a restart.

A sampled extremum also sets a target time, so the error test sees a
narrow pulse even after a long quiet interval. Integration continues
through that target without a restart.

The first interval after a restart uses its secant and final slope to
recover the initial slope. If that step spans the delay, use linear
interpolation with trial weight $\theta$.

## Initialization

For $\xi \leq 0$, evaluate the initial constant or peak phasor analytically.

```math
\mathbf{u}(\xi)=\operatorname{Re}\!\left(\hat{\mathbf u}
  \exp(\mathrm j\omega\xi)\right)
```
