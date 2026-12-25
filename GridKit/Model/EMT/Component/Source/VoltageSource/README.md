# VoltageSource Model

`VoltageSource` represents an $N$-phase sinusoidal EMT voltage source connected
to the EMT bus through terminal admittance.

## Block Diagram

![VoltageSource model block diagram](../../../../../../docs/Figures/EMT/VoltageSource/diagram.png)

Figure 1: VoltageSource model

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$N$ | [-] | `N` | Number of phases | Required, positive integer
$\mathbf{E}$ | [V] | `E` | Source voltage magnitudes | $\mathbf{E} \in \mathbb{R}_{\ge 0}^N$, RMS
$\boldsymbol{\phi}$ | [rad] | `phi` | Source phase offsets | $\boldsymbol{\phi} \in \mathbb{R}^N$
$\omega$ | [rad/s] | `omega` | Source angular frequency | Nonnegative, zero for a DC source

### Parameter Validation

```math
\begin{aligned}
N &\in \mathbb{Z}_{>0} \\
\mathbf{E} &\in \mathbb{R}_{\ge 0}^N \\
\boldsymbol{\phi} &\in \mathbb{R}^N \\
\omega &\ge 0
\end{aligned}
```

### Model Derived Parameters

Define the phase-index set

```math
\mathcal{N} = \{1,\ldots,N\}
```

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$\mathbf{v}$, $\mathbf{i}$ | `bus` | Bus | [V], [A] | Reads the bus voltage and injects the source current | $\mathbf{v}, \mathbf{i} \in \mathbb{R}^N$

## Submodels

Symbol | Description | Type | Order | JSON | Inputs | Outputs
------ | ----------- | ---- | ----- | ---- | ------ | -------
$\mathbf{y}$ | Terminal admittance | [VectorFit](../../../Operators/Rational/VectorFit/README.md) | $NQ_{\mathbf{y}}$ | `Y` | $\mathbb{R}^N$ | $\mathbb{R}^N$

### Submodel Validation

The admittance is $N$ by $N$.

### Submodel Wiring

The input of $\mathbf{y}$ reads $\mathbf{u}$, and its output is added to the
residual of $\mathbf{i}$. The admittance contributes the derivative of $u_k$
when column $k$ of $\mathbf{E}^{\mathbf{y}}$ is nonzero.

## Model Variables

### Internal Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$u_k$ | [V] | Branch voltage | A residual uses $\mathrm{d}u_k/\mathrm{d}t$

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$u_k$ | [V] | Branch voltage | No residual uses $\mathrm{d}u_k/\mathrm{d}t$
$i_k$ | [A] | Current injection from source into EMT bus |

### External Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$v_n$ | [V] | Bus phase voltage | A residual uses $\mathrm{d}v_n/\mathrm{d}t$

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$v_n$ | [V] | Bus phase voltage | No residual uses $\mathrm{d}v_n/\mathrm{d}t$

## Model Equations

```math
e_n(t) = \sqrt{2}E_n\cos(\omega t + \phi_n),
\quad n \in \mathcal{N}
```

### Internal Equations

```math
0 = -\mathbf{i} + \mathbf{y}[\mathbf{u}]
```

#### Differential

Current residual $n$ is differential when row $n$ of $\mathbf{E}^{\mathbf{y}}$ is nonzero.

#### Algebraic

Current residual $n$ is algebraic when row $n$ of $\mathbf{E}^{\mathbf{y}}$ is zero.

```math
0 = -\mathbf{u} + \mathbf{e}(t) - \mathbf{v}
```

### External Equations

The source is device $d$ of the [bus current balance](../../../Bus/README.md#model-equations):

```math
\mathbf{i}_d \leftarrow \mathbf{i}
```

## Initialization

Supply the phase current injections `i` in amperes. They must equal the
admittance response to the branch voltage. A source of nonzero voltage and its
bus have the same frequency.

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`u` | [V] | Branch voltage | $\mathbf{u} \in \mathbb{R}^N$
`i` | [A] | Source current injection | $\mathbf{i} \in \mathbb{R}^N$
