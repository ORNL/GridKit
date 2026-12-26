# LoadZ Model

`LoadZ` represents an $N$-phase impedance load. Current $\mathbf{i}$ is injected
from the load into the EMT bus.

## Block Diagram

![LoadZ model block diagram](../../../../../../docs/Figures/EMT/LoadZ/diagram.png)

Figure 1: LoadZ model

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$N$ | [-] | `N` | Number of phases | Required, positive integer

### Parameter Validation

```math
N \in \mathbb{Z}_{>0}
```

### Model Derived Parameters

None.

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$\mathbf{v}$, $\mathbf{i}$ | `bus` | Bus | [V], [A] | Reads the bus voltage and injects the load current | $\mathbf{v}, \mathbf{i} \in \mathbb{R}^N$
$\mathbf{i}$ | `i` | Output | [A] | Current injection into the bus | Optional connection, $\mathbf{i} \in \mathbb{R}^N$

## Submodels

Symbol | Description | Type | Order | JSON | Inputs | Outputs
------ | ----------- | ---- | ----- | ---- | ------ | -------
$\mathbf{z}$ | Impedance | [VectorFit](../../../Operators/Rational/VectorFit/README.md) | $NQ_{\mathbf{z}}$ | `Z` | $\mathbb{R}^N$ | $\mathbb{R}^N$

### Submodel Validation

The impedance is $N$ by $N$.

### Submodel Wiring

The input of $\mathbf{z}$ reads $\mathbf{i}$, and its output is added to the
residual of $\mathbf{i}$. The impedance contributes the derivative of $i_k$
when column $k$ of $\mathbf{E}^{\mathbf{z}}$ is nonzero.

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
0 = \mathbf{z}[\mathbf{i}] + \mathbf{v}
```

#### Differential

Row $n$ is differential when row $n$ of $\mathbf{E}^{\mathbf{z}}$ is nonzero.

#### Algebraic

Row $n$ is algebraic when row $n$ of $\mathbf{E}^{\mathbf{z}}$ is zero.

### External Equations

The load is device $d$ of the [bus current balance](../../../Bus/README.md#model-equations):

```math
\mathbf{i}_d \leftarrow \mathbf{i}
```

## Initialization

Supply the phase current injections `i` in amperes. The impedance response
must equal the negative bus voltage.

At DC a pole at zero requires zero current and a stored integral `q` in
coulombs for each phase, in pole order. The sign follows the injected current.
For example, a capacitor with $Z(s)=4/s$ at 1 V requires
`{"i": [0.0], "q": [-0.25]}`. Omit `q` in all other cases.

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`i` | [A] | Load current injection | $\mathbf{i} \in \mathbb{R}^N$
