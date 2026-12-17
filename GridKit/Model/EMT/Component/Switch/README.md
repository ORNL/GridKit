# Switch Model

`Switch` represents an ideal $N$-phase EMT switch between two buses. Series
current $\mathbf{i}_{12}$ is directed from terminal 1 to terminal 2. The
input `open` operates each phase: 1 is open and 0 is closed. A contact changes
state when its current is zero, so a value written to `open` takes effect on a
phase at the next zero of that phase's current, and at once on an open
contact. A command that the case names for `open` is a constant `Signal`, and
takes effect the same way. The switch
contains no energy storage; switching transients arise from the connected EMT
network.

## Block Diagram

![Switch model block diagram](../../../../../docs/Figures/EMT/Switch/diagram.png)

Figure 1: Switch model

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
$\mathbf{v}_1$, $\mathbf{i}_1$ | `bus1` | Bus | [V], [A] | Terminal 1 bus voltage and current injection | $\mathbf{v}_1, \mathbf{i}_1 \in \mathbb{R}^N$
$\mathbf{v}_2$, $\mathbf{i}_2$ | `bus2` | Bus | [V], [A] | Terminal 2 bus voltage and current injection | $\mathbf{v}_2, \mathbf{i}_2 \in \mathbb{R}^N$
$\mathrm{open}$ | `open` | Input | [-] | Command by phase | $N$ entries, 1 open and 0 closed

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

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$\mathbf{i}_{12}$ | [A] | Series current from terminal 1 to terminal 2 | $\mathbf{i}_{12} \in \mathbb{R}^N$

### External Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$v_{1,n}$ | [V] | Terminal 1 phase voltage | A residual uses $\mathrm{d}v_{1,n}/\mathrm{d}t$
$v_{2,n}$ | [V] | Terminal 2 phase voltage | A residual uses $\mathrm{d}v_{2,n}/\mathrm{d}t$
$\mathrm{open}_n$ | [-] | Phase command | Constant signal

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$v_{1,n}$ | [V] | Terminal 1 phase voltage | No residual uses $\mathrm{d}v_{1,n}/\mathrm{d}t$
$v_{2,n}$ | [V] | Terminal 2 phase voltage | No residual uses $\mathrm{d}v_{2,n}/\mathrm{d}t$

## Model Equations

### Internal Equations

#### Differential

None.

#### Algebraic

An open contact carries no current and a closed contact no voltage.

```math
0 = \mathrm{open}_n\,i_{12,n} + (1-\mathrm{open}_n)(v_{2,n}-v_{1,n})
```

### External Equations

```math
\begin{aligned}
\mathbf{i}_1 &\leftarrow -\mathbf{i}_{12} \\
\mathbf{i}_2 &\leftarrow \mathbf{i}_{12}
\end{aligned}
```

## Initialization

Initial values are `i12` (phase currents from bus 1 to bus 2), `open` (contact positions, 0 closed or 1 open).

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`i12` | [A] | Series current from terminal 1 to terminal 2 | $\mathbf{i}_{12} \in \mathbb{R}^N$
