# Bus Model

`Bus` represents a polyphase bus with $N$ instantaneous phase voltages.
Each phase has one current balance that sums the injections from the set
of connected devices $\mathcal{D}$. The [assembled system](../README.md#assembly)
determines which phase voltages and current balances are differential.

## Block Diagram

![Bus model block diagram](../../../../docs/Figures/EMT/Bus/diagram.png)

Figure 1: Bus model

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$N$ | [-] | `N` | Number of phases | Required, positive integer
$V^\mathrm{base}$ | [kV] | `kv` | Base voltage | Required, positive

### Parameter Validation

```math
\begin{aligned}
N &\in \mathbb{Z}_{>0} \\
V^\mathrm{base} &\in \mathbb{R}_{>0}
\end{aligned}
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

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$v_n$ | [V] | Phase voltage | A residual uses $\mathrm{d}v_n/\mathrm{d}t$

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$v_n$ | [V] | Phase voltage | No residual uses $\mathrm{d}v_n/\mathrm{d}t$

### External Variables

#### Differential

None.

#### Algebraic

None.

## Model Equations

### Internal Equations

```math
0 = \sum_{d \in \mathcal{D}} \mathbf{i}_d
```

#### Differential

Phase $n$ has a differential current balance if any injection $i_{d,n}$
contains a derivative.

#### Algebraic

The same balance is algebraic if it contains no derivatives.

### External Equations

None.

## Initialization

Supply the phase voltages `v` in volts. The current injections must sum to
zero in each phase.

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`v` | [V] | Bus voltage | $\mathbf{v} \in \mathbb{R}^N$
