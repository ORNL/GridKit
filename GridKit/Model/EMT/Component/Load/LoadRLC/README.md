# LoadRLC Model

`LoadRLC` represents an $N$-phase load with a resistor, an inductor and a
capacitor in parallel on each phase. Current $\mathbf{i}$ is injected from the
load into the EMT bus.

## Block Diagram

![LoadRLC model block diagram](../../../../../../docs/Figures/EMT/LoadRLC/diagram.png)

Figure 1: LoadRLC model, phase $n$

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$N$ | [-] | `num_phases` | Number of phases | Required, positive integer
$\mathbf{R}$ | $[\Omega]$ | `R` | Resistances | $\mathbf{R} \in \mathbb{R}_{>0}^N$, no resistors if omitted
$\mathbf{L}$ | [H] | `L` | Inductances | $\mathbf{L} \in \mathbb{R}_{>0}^N$, no inductors if omitted
$\mathbf{C}$ | [F] | `C` | Capacitances | $\mathbf{C} \in \mathbb{R}_{>0}^N$, no capacitors if omitted

Phases with different branches are separate loads, each at one phase of the
bus.

### Parameter Validation

```math
\begin{aligned}
N &\in \mathbb{Z}_{>0} \\
\mathbf{R}, \mathbf{L}, \mathbf{C} &\in \mathbb{R}_{>0}^N
\end{aligned}
```

### Model Derived Parameters

None.

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$\mathbf{v}$, $\mathbf{i}$ | `bus` | Bus | [V], [A] | Reads the bus voltage and injects the load current | $\mathbf{v}, \mathbf{i} \in \mathbb{R}^N$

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
$i_{l,n}$ | [A] | Inductor current into the bus | Only with inductors

#### Algebraic

None.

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

The current of each phase is that of its branches. A branch that the load does
not have adds no current.

```math
i_n = i_{l,n} - \dfrac{1}{R_n} v_n - C_n \dfrac{\mathrm{d}v_n}{\mathrm{d}t}
```

### Internal Equations

#### Differential

```math
0 = -L_n \dfrac{\mathrm{d}i_{l,n}}{\mathrm{d}t} - v_n
```

#### Algebraic

None.

### External Equations

The load is device $d$ of the [bus current balance](../../../Bus/README.md#model-equations):

```math
\mathbf{i}_d \leftarrow \mathbf{i}
```

## Initialization

### Initial Values

Symbol | Units | JSON | Description | Default
------ | ----- | ---- | ----------- | -------
$\mathbf{i}$ | [A] | `i` | Current injections in terminal order | Required

### Initialization Validation

For a phasor at angular frequency $\omega$, the supplied current must
equal the sum of the branch currents. Omit terms for absent branches.

```math
\begin{aligned}
i_{l,n} &\leftarrow \dfrac{\mathrm{j}}{\omega L_n} v_n \\
i_n &= -\dfrac{1}{R_n} v_n + i_{l,n} - \mathrm{j}\omega C_n v_n
\end{aligned}
```

At DC a capacitor carries zero current. An inductor requires zero terminal
voltage and retains the supplied current.

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`i_l` | [A] | Inductor current into the bus | $\mathbf{i}_l \in \mathbb{R}^N$, empty without inductors
`i` | [A] | Load current injection | $\mathbf{i} \in \mathbb{R}^N$
