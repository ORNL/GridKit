# Propagation Model

`Propagation` applies a fitted $K \times K$ transfer matrix to the same
input in each of $M$ parallel paths. Each path delays its entire response
by $\tau_m$ before summation.

```math
\mathbf{H}(s)
  = \sum_{m=1}^M \mathbf{H}^\mathrm{mps}_m(s) \exp(-s\tau_m)
```

## Block Diagram

![Propagation operator block diagram](../../../../../../docs/Figures/EMT/Propagation/diagram.png)

Figure 1: Propagation model

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$K$ | [-] | `K` | Signal dimension | Positive integer
$\mathcal M$ | [-] | `modes` | Parallel paths | Nonempty array
$\tau_m$ | [s] | `modes[].tau` | Travel time | Finite and positive
$\mathbf H^\mathrm{mps}_m$ | [-] | `modes[].H` | Minimum-phase-shift fit | $K \times K$

The length of `modes` determines $M$ independently of $K$.

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$\mathbf{u}$ | `u` | Input | $[u]$ | Reflected wave | $\mathbf{u} \in \mathbb{R}^K$
$\mathbf{y}$ | `y` | Signal | $[u]$ | Incident wave | $\mathbf{y} \in \mathbb{R}^K$

## Submodels

Each path has a [VectorFit](../../Rational/VectorFit/README.md) with stable
poles and $\mathbf E_m=\mathbf 0$, followed by a
[Delay](../Delay/README.md). The fits own $K\sum_m Q_m$ pole states.
One [Signal](../../Reference/Signal/README.md) holds the sum.

## Model Equations

```math
\begin{aligned}
\mathbf{w}_m &\leftarrow \mathbf{h}_m^\mathrm{mps}[\mathbf{u}] \\
0 &= -\mathbf{y}(t) + \sum_{m=1}^M \mathbf{w}_m(t-\tau_m)
\end{aligned}
```

## Initialization

Initialize each fit from $\hat{\mathbf u}$ and use its response as the
prehistory of that path. For constants, $\omega=0$.

```math
\hat{\mathbf y} = \sum_{m=1}^M
  \mathbf H_m^\mathrm{mps}(\mathrm j\omega)\hat{\mathbf u}
  \exp(-\mathrm j\omega\tau_m)
```

## Monitors

`LineDistributed` exposes the two directional sums as `i_inc1` and `i_inc2`.
