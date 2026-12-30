# LoadZ Model

`LoadZ` represents an $N$-phase impedance load. Current $\mathbf{i}$ is injected
from the load into the EMT bus.

## Block Diagram

![LoadZ model block diagram](../../../../../../docs/Figures/EMT/LoadZ/diagram.png)

Figure 1: LoadZ model

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$N$ | [-] | `num_phases` | Number of phases | Required, positive integer

### Parameter Validation

```math
N \in \mathbb{Z}_{>0}
```

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$\mathbf{v}$, $\mathbf{i}$ | `bus` | Bus | [V], [A] | Reads the bus voltage and injects the load current | $\mathbf{v}, \mathbf{i} \in \mathbb{R}^N$
$\mathbf{i}$ | `i` | Output | [A] | Current injection into the bus | Optional connection, $\mathbf{i} \in \mathbb{R}^N$

## Operators

Symbol | Description | Type | Order | JSON | Inputs | Outputs
------ | ----------- | ---- | ----- | ---- | ------ | -------
$\mathbf{z}$ | Impedance | [VectorFit](../../../Operators/Rational/VectorFit/README.md) | $NQ_{\mathbf{z}}$ | `Z` | $\mathbb{R}^N$ | $\mathbb{R}^N$

The impedance maps $N$ phase currents to $N$ voltage drops.
Column $k$ of $\mathbf{E}^{\mathbf{z}}$ determines whether the operator
uses the derivative of $i_k$.

## Model Variables

### Internal Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$i_k$ | [A] | Current injection into the bus | A residual uses $\mathrm{d}i_k/\mathrm{d}t$

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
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

### Internal Equations

```math
0 = -\mathbf{v} - \mathbf{z}[\mathbf{i}]
```

#### Differential

Row $n$ is differential when row $n$ of $\mathbf{E}^{\mathbf{z}}$ is nonzero.

#### Algebraic

Row $n$ is algebraic when row $n$ of $\mathbf{E}^{\mathbf{z}}$ is zero.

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
$\mathbf{q}$ | [C] | `q` | Current integrals in pole and phase order | Required for zero poles at DC

### Initialization Validation

The impedance response must equal the negative bus voltage, including
the imaginary part for phasors.

At DC a pole at zero requires zero current and a stored integral `q` in
coulombs for each phase, in pole order. The sign follows the injected current.
For example, a capacitor with $Z(s)=4/s$ at 1 V requires
`{"i": [0.0], "q": [-0.25]}`. Omit `q` in all other cases.

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`i` | [A] | Load current injection | $\mathbf{i} \in \mathbb{R}^N$
