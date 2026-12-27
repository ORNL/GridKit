# VoltageSource Model

`VoltageSource` injects current into an $N$-phase bus through a terminal
admittance driven by a sinusoidal voltage source.

## Block Diagram

![VoltageSource model block diagram](../../../../../../docs/Figures/EMT/VoltageSource/diagram.png)

Figure 1: VoltageSource model

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$N$ | [-] | `num_phases` | Number of phases | Required, positive integer
$\mathbf{E}$ | [V] | `E` | RMS source voltages | Required, one per terminal phase
$\boldsymbol{\phi}$ | [rad] | `phi` | Source phase offsets | One per terminal phase, zero if omitted
$\omega$ | [rad/s] | `omega` | Source angular frequency | Nonnegative, zero if omitted. At zero the source is $\sqrt{2}E_n\cos\phi_n$

### Parameter Validation

```math
\begin{aligned}
N &\in \mathbb{Z}_{>0} \\
\mathbf{E} &\in \mathbb{R}_{\ge 0}^N \\
\boldsymbol{\phi} &\in \mathbb{R}^N \\
\omega &\ge 0
\end{aligned}
```

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$\mathbf{v}$, $\mathbf{i}$ | `bus` | Bus | [V], [A] | Reads the bus voltage and injects the source current | $\mathbf{v}, \mathbf{i} \in \mathbb{R}^N$
$\mathbf{i}$ | `i` | Output | [A] | Current injection into the bus | Optional connection, $\mathbf{i} \in \mathbb{R}^N$

## Operators

Symbol | Description | Type | Order | JSON | Inputs | Outputs
------ | ----------- | ---- | ----- | ---- | ------ | -------
$\mathbf{y}$ | Terminal admittance | [VectorFit](../../../Operators/Rational/VectorFit/README.md) | $NQ_{\mathbf{y}}$ | `Y` | $\mathbb{R}^N$ | $\mathbb{R}^N$

The admittance maps $N$ terminal voltage differences to $N$ injected
currents. A nonzero column $k$ of $\mathbf{E}^{\mathbf{y}}$ introduces
$\mathrm{d}u_k/\mathrm{d}t$.

## Model Variables

### Internal Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$u_k$ | [V] | Voltage across the admittance | A residual uses $\mathrm{d}u_k/\mathrm{d}t$

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$u_k$ | [V] | Voltage across the admittance | No residual uses $\mathrm{d}u_k/\mathrm{d}t$
$i_k$ | [A] | Current injection into the bus | No residual uses $\mathrm{d}i_k/\mathrm{d}t$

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

The source voltage is

```math
e_n(t) = \sqrt{2}E_n\cos(\omega t + \phi_n),
\quad n = 1,\ldots,N
```

### Internal Equations

```math
\begin{aligned}
0 &= -\mathbf{u} + \mathbf{e}(t) - \mathbf{v} \\
0 &= -\mathbf{i} + \mathbf{y}[\mathbf{u}]
\end{aligned}
```

#### Differential

Row $n$ of $\mathbf{i}$ is differential when row $n$ of $\mathbf{E}^{\mathbf{y}}$ is nonzero.

#### Algebraic

The rows of $\mathbf{u}$ are algebraic. Row $n$ of $\mathbf{i}$ is algebraic
when row $n$ of $\mathbf{E}^{\mathbf{y}}$ is zero.

### Coupling Terms

Each terminal current contributes to the [current balance](../../../Bus/README.md#model-equations)
of the selected bus phase.

```math
\Delta \mathbf{i}^\mathrm{bus} \mathrel{+}= \mathbf{i}
```

## Initialization

### Initial Values

Symbol | Units | JSON | Description | Default
------ | ----- | ---- | ----------- | -------
$\mathbf{i}$ | [A] | `i` | Current injections in terminal order | Required

### Initialization Validation

Initialize the admittance memory from $\mathbf{e}-\mathbf{v}$.
The supplied current must match the response, including the imaginary
part for phasors. Nonzero source and bus voltages must have the same
frequency. With $\mathbf{E}=0$ the source acts as an admittance to ground
at the bus frequency. At DC the admittance must have no pole at zero.

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`u` | [V] | Voltage across the admittance | $\mathbf{u} \in \mathbb{R}^N$
`i` | [A] | Source current injection | $\mathbf{i} \in \mathbb{R}^N$
