# VectorFit Model

`VectorFit` evaluates a fitted transfer matrix in the time domain using
the supplied coefficients, poles and residues. For example,
[`LoadZ`](../../../Component/Load/LoadZ/README.md) uses it to map phase
currents to voltages through a frequency-dependent impedance.

For $Q$ poles, the pole indices and transfer matrix are

```math
\mathcal{Q} = \{q \in \mathbb{Z}_{>0} \mid q \le Q\}
```

```math
\mathbf{H}(s) \approx \mathbf{D} + s\mathbf{E}
  + \sum_{q \in \mathcal{Q}} \dfrac{\mathbf{R}_q}{s - p_q}
```

The matrices $\mathbf{D}$ and $\mathbf{E}$ multiply the input and its time
derivative, respectively. Each pole contributes a response weighted by its
residue matrix. The consuming model imposes any physical constraints.

> [!NOTE]
> When the output is connected to a residual, `VectorFit` tags $u_k$ as
> differential for each nonzero column $k$ of $\mathbf{E}$. An output
> evaluated only for a monitor contributes no tags.

## Block Diagram

![VectorFit rational-operator block diagram](../../../../../../docs/Figures/EMT/VectorFit/diagram.png)

Figure 1: VectorFit model

## Model Parameters

The first nonempty array among `D`, `E` and `residues` determines the number
of outputs $N$ (rows) and inputs $K$ (columns). Omitted `D` and `E` default
to zero. The input and output units are $[u]$ and $[y]$.

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$\mathbf{D}$ | $[y]/[u]$ | `D` | Constant coefficient | $\mathbf{D} \in \mathbb{R}^{N \times K}$
$\mathbf{E}$ | $\mathrm{s}[y]/[u]$ | `E` | Linear coefficient | $\mathbf{E} \in \mathbb{R}^{N \times K}$
$\mathbf{p}$ | $[\mathrm{s}^{-1}]$ | `poles` | Poles | $\mathbf{p} \in \mathbb{C}^Q$
$\mathbf{R}$ | $[y]/(\mathrm{s}[u])$ | `residues` | Residues | $\mathbf{R} \in \mathbb{C}^{N \times K \times Q}$

### Parameter Validation

Let $\mathcal{Q}_\mathrm{r} \subseteq \mathcal{Q}$ contain
the real-pole indices and
$\mathcal{Q}_\mathrm{c} \subseteq \mathcal{Q}$ the first indices of the
nonreal conjugate pairs. Define their partner-index set as

```math
\mathcal{Q}_\mathrm{c}^{+}
  = \{q+1 \mid q \in \mathcal{Q}_\mathrm{c}\}
```

The sets $\mathcal{Q}_\mathrm{r}$, $\mathcal{Q}_\mathrm{c}$, and $\mathcal{Q}_\mathrm{c}^{+}$ are pairwise disjoint.

```math
\begin{aligned}
N &\in \mathbb{Z}_{>0} \\
K &\in \mathbb{Z}_{>0} \\
Q &\in \mathbb{Z}_{\ge 0} \\
\mathcal{Q}_\mathrm{r} \cup \mathcal{Q}_\mathrm{c}
  \cup \mathcal{Q}_\mathrm{c}^{+}
  &= \mathcal{Q} \\
p_q &\in \mathbb{R},
  \quad \mathbf{R}_q \in \mathbb{R}^{N \times K},
  \quad q \in \mathcal{Q}_\mathrm{r} \\
p_{q+1} &= p_q^{\ast},
  \quad q \in \mathcal{Q}_\mathrm{c} \\
\mathbf{R}_{q+1} &= \mathbf{R}_q^{\ast},
  \quad q \in \mathcal{Q}_\mathrm{c}
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
\mathbf{a} &= \mathrm{Re}(\mathbf{p}) \\
\boldsymbol{\omega} &= \mathrm{Im}(\mathbf{p}) \\
\mathbf{A} &= \mathrm{Re}(\mathbf{R}) \\
\mathbf{B} &= \mathrm{Im}(\mathbf{R})
\end{aligned}
```

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$\mathbf{u}$ | `u` | Input | $[u]$ | Input vector | $\mathbf{u} \in \mathbb{R}^K$
$\mathbf{y}$ | `y` | Output | $[y]$ | Output vector | $\mathbf{y} \in \mathbb{R}^N$

As a device, `VectorFit` can add its output to a bus current balance or to
the residual of a [Signal](../../Reference/Signal/README.md) shared by its readers.

## Submodels

None.

### Submodel Validation

None.

### Submodel Wiring

None.

## Model Variables

### Internal Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$\mathbf{w}_q$ | $\mathrm{s}[u]$ | Real memory states | $\mathbf{w}_q \in \mathbb{R}^K$, $q \in \mathcal{Q}_\mathrm{r} \cup \mathcal{Q}_\mathrm{c}$
$\mathbf{v}_q$ | $\mathrm{s}[u]$ | Imaginary memory states | $\mathbf{v}_q \in \mathbb{R}^K$, $q \in \mathcal{Q}_\mathrm{c}$

The documented real realization has order $KQ$.

#### Algebraic

None.

### External Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$u_k$ | $[u]$ | Input | A residual uses $\mathrm{d}u_k/\mathrm{d}t$

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$u_k$ | $[u]$ | Input | No residual uses $\mathrm{d}u_k/\mathrm{d}t$

## Model Equations

### Internal Equations

#### Differential

```math
\begin{aligned}
0 &= -\dfrac{\mathrm{d}\mathbf{w}_q}{\mathrm{d}t}
     + a_q\mathbf{w}_q
     + \mathbf{u},
     \quad q \in \mathcal{Q}_\mathrm{r} \\
0 &= -\dfrac{\mathrm{d}\mathbf{w}_q}{\mathrm{d}t}
     + a_q\mathbf{w}_q
     - \omega_q\mathbf{v}_q
     + \mathbf{u} \\
0 &= -\dfrac{\mathrm{d}\mathbf{v}_q}{\mathrm{d}t}
     + \omega_q\mathbf{w}_q
     + a_q\mathbf{v}_q,
     \quad q \in \mathcal{Q}_\mathrm{c}
\end{aligned}
```

#### Algebraic

None.

### External Equations

```math
\mathbf{y} \leftarrow
  \mathbf{D}\mathbf{u}
  + \mathbf{E}\dfrac{\mathrm{d}\mathbf{u}}{\mathrm{d}t}
  + \sum_{q \in \mathcal{Q}_\mathrm{r}}
    \mathbf{A}_q\mathbf{w}_q
  + 2\sum_{q \in \mathcal{Q}_\mathrm{c}}
    (\mathbf{A}_q\mathbf{w}_q-\mathbf{B}_q\mathbf{v}_q)
```

## Initialization

Supply `u` and `y` for a standalone operator. A parent supplies the input of
an embedded operator. The response is $\hat{\mathbf{y}} = \mathbf{H}(s)\hat{\mathbf{u}}$
with $s=0$ for constants and $s=\mathrm{j}2\pi f$ for sinusoids.

For a real pole, $\hat{\mathbf{w}}_q = \hat{\mathbf{u}} / (s-a_q)$.
For a conjugate pair, let $d_q=s-a_q$. The memory states are

```math
\hat{\mathbf{w}}_q = \frac{d_q\hat{\mathbf{u}}}{d_q^2+\omega_q^2},
\qquad
\hat{\mathbf{v}}_q = \frac{\omega_q\hat{\mathbf{u}}}{d_q^2+\omega_q^2}.
```

Initialization requires $s$ to differ from every pole.

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`w` | $\mathrm{s}[u]$ | Real memory states | $\mathbf{w}_q \in \mathbb{R}^K$, $q \in \mathcal{Q}_\mathrm{r} \cup \mathcal{Q}_\mathrm{c}$
`v` | $\mathrm{s}[u]$ | Imaginary memory states | $\mathbf{v}_q \in \mathbb{R}^K$, $q \in \mathcal{Q}_\mathrm{c}$
`y` | $[y]$ | Output vector | Output, $\mathbf{y} \in \mathbb{R}^N$
