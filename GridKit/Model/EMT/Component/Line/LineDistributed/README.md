# LineDistributed Model

`LineDistributed` represents an $N$-phase, $K$-conductor distributed EMT line
by its characteristic admittance and the modes of its current propagation,
each with one travel time.

## Block Diagram

![LineDistributed model block diagram](../../../../../../docs/Figures/EMT/LineDistributed/diagram.png)

Figure 1: LineDistributed model

The conductor-to-phase mappings are shown in the equations and omitted from
the diagram for clarity.

## Model Parameters

Define the phase- and conductor-index sets

```math
\mathcal{N} = \{1,\ldots,N\},
\qquad
\mathcal{K} = \{1,\ldots,K\}
```

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$N$ | [-] | `N` | Number of phases | Required, positive integer
$K$ | [-] | `K` | Number of conductors | Required, positive integer
$\mathbf{c}$ | [-] | `conductors` | Phase of each conductor, from 1 | $\mathbf{c} \in \mathcal{N}^K$
$\mathbf{Y}^\mathrm{c}$ | [S] | `Yc` | Characteristic admittance per conductor pair | Required, [VectorFit](../../../Operators/Rational/VectorFit/README.md) data
$\tau_m, \mathbf{H}_m$ | [s], [-] | `H` | Modes of the current propagation | Required, list of `{tau, H}`

### Parameter Validation

```math
\begin{aligned}
N &\in \mathbb{Z}_{>0} \\
K &\in \mathbb{Z}_{>0} \\
\mathbf{c} &\in \mathcal{N}^K \\
\{c_k \mid k \in \mathcal{K}\} &= \mathcal{N}
\end{aligned}
```

### Model Derived Parameters

```math
P_{\phi,nk} =
\begin{cases}
1, & n = c_k \\
0, & n \ne c_k
\end{cases},
\quad n \in \mathcal{N},\quad k \in \mathcal{K}
```

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$\mathbf{v}_1$, $\mathbf{i}_1$ | `bus1` | Bus | [V], [A] | Injects the current at terminal 1 | $\mathbf{v}_1, \mathbf{i}_1 \in \mathbb{R}^N$
$\mathbf{v}_2$, $\mathbf{i}_2$ | `bus2` | Bus | [V], [A] | Injects the current at terminal 2 | $\mathbf{v}_2, \mathbf{i}_2 \in \mathbb{R}^N$

## Submodels

Symbol | Description | Type | Order | JSON | Inputs | Outputs
------ | ----------- | ---- | ----- | ---- | ------ | -------
$\mathbf{y}_1^\mathrm{c}$, $\mathbf{y}_2^\mathrm{c}$ | Characteristic admittance at each terminal | [VectorFit](../../../Operators/Rational/VectorFit/README.md) | $NQ_{\mathbf{y}^\mathrm{c}}$ | `Yc` | $\mathbb{R}^N$ | $\mathbb{R}^K$
$\mathbf{h}_{1,m}$, $\mathbf{h}_{2,m}$ | Mode $m$ of the current that arrives at each terminal | [VectorFit](../../../Operators/Rational/VectorFit/README.md) | $KQ_{\mathbf{h}_m}$ | `H[m].H` | $\mathbb{R}^K$ | $\mathbb{R}^K$
$\mathbf{d}_{1,m}$, $\mathbf{d}_{2,m}$ | Travel time $\tau_m$ of mode $m$ | [Delay](../../../Operators/Shift/Delay/README.md) | $0$ | `H[m].tau` | $\mathbb{R}^K$ | $\mathbb{R}^K$

`Yc` and `H` apply to both terminals. The propagation from one terminal to the
other is

```math
\mathbf{H}(s) = \sum_m \mathbf{H}_m(s)\,e^{-s\tau_m}
```

### Submodel Validation

`Yc` and each `H[m].H` must be $K \times K$, stable and proper, and each
$\tau_m$ positive.

### Submodel Wiring

```math
\begin{aligned}
\mathbf{i}_1^\mathrm{c} &\leftarrow
  \mathbf{y}_1^\mathrm{c}[\mathbf{P}_\phi^\mathsf T\mathbf{v}_1],
&\mathbf{i}_2^\mathrm{c} &\leftarrow
  \mathbf{y}_2^\mathrm{c}[\mathbf{P}_\phi^\mathsf T\mathbf{v}_2] \\
\mathbf{z}_{1,m} &\leftarrow
  \mathbf{d}_{1,m}[\mathbf{h}_{1,m}[\mathbf{i}_2^\mathrm{ref}]],
&\mathbf{z}_{2,m} &\leftarrow
  \mathbf{d}_{2,m}[\mathbf{h}_{2,m}[\mathbf{i}_1^\mathrm{ref}]]
\end{aligned}
```

## Model Variables

### Internal Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$\mathbf{x}^\mathrm{y}_1$, $\mathbf{x}^\mathrm{y}_2$ | - | Memory states of the characteristic admittances | `y1`, `y2`
$\mathbf{x}^\mathrm{h}_1$, $\mathbf{x}^\mathrm{h}_2$ | - | Memory states of the modes that arrive at each terminal | `h1`, `h2`

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$\mathbf{i}_1^\mathrm{ref}$, $\mathbf{i}_2^\mathrm{ref}$ | [A] | Reflected current at each terminal | $\in \mathbb{R}^K$
$\mathbf{i}_1^\mathrm{inc}$, $\mathbf{i}_2^\mathrm{inc}$ | [A] | Incident current at each terminal | $\in \mathbb{R}^K$

### External Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$\mathbf{v}_1$ | [V] | Voltage of the bus at terminal 1 | $\mathbf{v}_1 \in \mathbb{R}^N$
$\mathbf{v}_2$ | [V] | Voltage of the bus at terminal 2 | $\mathbf{v}_2 \in \mathbb{R}^N$

#### Algebraic

None.

## Model Equations

### Internal Equations

#### Differential

The equations of the memory states are those of
[VectorFit](../../../Operators/Rational/VectorFit/README.md).

#### Algebraic

For each terminal $j \in \{1, 2\}$,

```math
\begin{aligned}
0 &= -\dfrac{1}{2}(\mathbf{i}_j^\mathrm{ref} + \mathbf{i}_j^\mathrm{inc})
     + \mathbf{i}_j^\mathrm{c} \\
0 &= -\mathbf{i}_j^\mathrm{inc} + \sum_m \mathbf{z}_{j,m}
\end{aligned}
```

### External Equations

The line is device $d$ of the
[bus current balance](../../../Bus/README.md#model-equations) at both
terminals. The current into each bus, $\mathbf{i}_j^\mathrm{inc} -
\mathbf{i}_j^\mathrm{c}$ on the conductors, is

```math
\mathbf{i}_j \leftarrow
  \dfrac{1}{2}\mathbf{P}_\phi(\mathbf{i}_j^\mathrm{inc} - \mathbf{i}_j^\mathrm{ref})
```

## Initialization

Supply the reflected currents `i_ref1` and `i_ref2` as phasors or constants.
They are the input of the delays before the initial time. Each must satisfy
the internal equations with the initial voltage of its bus.

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`i_ref1` | [A] | Reflected current at terminal 1 | $\mathbf{i}_1^\mathrm{ref} \in \mathbb{R}^K$
`i_ref2` | [A] | Reflected current at terminal 2 | $\mathbf{i}_2^\mathrm{ref} \in \mathbb{R}^K$
`i_inc1` | [A] | Incident current at terminal 1 | $\mathbf{i}_1^\mathrm{inc} \in \mathbb{R}^K$
`i_inc2` | [A] | Incident current at terminal 2 | $\mathbf{i}_2^\mathrm{inc} \in \mathbb{R}^K$
