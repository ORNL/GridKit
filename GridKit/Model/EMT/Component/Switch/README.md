# Switch Model

`Switch` represents an ideal $N$-phase EMT switch between two buses. Series
current $\mathbf{i}_{12}$ is directed from terminal 1 to terminal 2. The
input `open` operates each phase: 1 is open and 0 is closed. A phase told to
open does so at the next zero of its current, or at once if its current is
zero, and a phase told to close does so at once. A current that jumps past
zero, as at the arrival of a wave, does not open its phase. A phase that waits
for its zero stops waiting when it is told to close. The switch contains no
energy storage; switching transients arise from the connected EMT network.

The network determines what an ideal switch leaves open. Closed phases cannot
be in parallel, a bus needs an element besides open phases, and a phase cannot
close between two buses whose capacitances have different voltages.

## Block Diagram

![Switch model block diagram](../../../../../docs/Figures/EMT/Switch/diagram.png)

Figure 1: Switch model

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$N$ | [-] | `num_phases` | Number of phases | Required, positive integer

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
$\mathrm{open}$ | `open` | Input | [-] | Command by phase, 1 open and 0 closed | System input, which a case cannot connect to a signal, $\mathrm{open} \in \{0, 1\}^N$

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

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$v_{1,n}$ | [V] | Terminal 1 phase voltage | No residual uses $\mathrm{d}v_{1,n}/\mathrm{d}t$
$v_{2,n}$ | [V] | Terminal 2 phase voltage | No residual uses $\mathrm{d}v_{2,n}/\mathrm{d}t$
$\mathrm{open}_n$ | [-] | Phase command | System input

## Model Equations

### Internal Equations

#### Differential

None.

#### Algebraic

An open phase carries no current and a closed phase no voltage.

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

### Initial Values

Symbol | Units | JSON | Description | Default
------ | ----- | ---- | ----------- | -------
$\mathbf{i}_{12}$ | [A] | `i12` | Series currents in terminal order | Required
$\mathrm{open}$ | [-] | `open` | Constant 1 (open) or 0 (closed) per phase | Required

### Initialization Validation

An open phase carries zero current. A closed phase has the same voltage at
both terminals. These checks include the imaginary parts of phasors.

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`i12` | [A] | Series current from terminal 1 to terminal 2 | $\mathbf{i}_{12} \in \mathbb{R}^N$
