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
$N$ | [-] | `num_phases` | Number of phases | Required, positive integer
$K$ | [-] | `num_conductors` | Number of conductors | Required, positive integer
$\mathbf{c}$ | [-] | `conductors` | Conductor phase-index list | Required, $\mathbf{c} \in \mathcal{N}^K$
$\tau_m$ | [s] | `tau` | Travel time of each mode | Required, positive

### Parameter Validation

```math
\begin{aligned}
N &\in \mathbb{Z}_{>0} \\
K &\in \mathbb{Z}_{>0} \\
\mathbf{c} &\in \mathcal{N}^K \\
\{c_k \mid k \in \mathcal{K}\} &= \mathcal{N} \\
\tau_m &> 0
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
$\mathbf{v}_1$, $\mathbf{i}_1$ | `bus1` | Bus | [V], [A] | Reads the terminal 1 bus voltage and injects the line current | $\mathbf{v}_1, \mathbf{i}_1 \in \mathbb{R}^N$
$\mathbf{v}_2$, $\mathbf{i}_2$ | `bus2` | Bus | [V], [A] | Reads the terminal 2 bus voltage and injects the line current | $\mathbf{v}_2, \mathbf{i}_2 \in \mathbb{R}^N$

## Submodels

Symbol | Description | Type | Order | JSON | Inputs | Outputs
------ | ----------- | ---- | ----- | ---- | ------ | -------
$\mathbf{y}_1^\mathrm{c}$, $\mathbf{y}_2^\mathrm{c}$ | Characteristic admittance at each terminal | [VectorFit](../../../Operators/Rational/VectorFit/README.md) | $KQ_{\mathbf{y}^\mathrm{c}}$ | `Yc` | $\mathbb{R}^K$ | $\mathbb{R}^K$
$\mathbf{h}_{1,m}$, $\mathbf{h}_{2,m}$ | Propagation of mode $m$ toward each terminal without its travel time | [VectorFit](../../../Operators/Rational/VectorFit/README.md) | $KQ_{\mathbf{h}_m}$ | `H[m]` | $\mathbb{R}^K$ | $\mathbb{R}^K$
$\mathbf{d}_{1,m}$, $\mathbf{d}_{2,m}$ | Travel time of mode $m$ toward each terminal | [Delay](../../../Operators/Shift/Delay/README.md) | $0$ | `tau[m]` | $\mathbb{R}^K$ | $\mathbb{R}^K$

`Yc`, `H` and `tau` provide one coefficient set for both terminals, which
maintain independent states. The current propagation of the line, which is
$\mathbf{H}_{12}$ and $\mathbf{H}_{21}$ in the diagram, is

```math
\mathbf{H}(s) = \sum_m \mathbf{H}_m(s)\,e^{-s\tau_m}
```

### Submodel Validation

`H` and `tau` have one entry per mode. `Yc` and each `H[m]` are $K$ by $K$,
have poles with negative real parts and no coefficient `E`.

### Submodel Wiring

```math
\begin{aligned}
\mathbf{i}_1^\mathrm{c} &\leftarrow
  \mathbf{y}_1^\mathrm{c}[\mathbf{P}_\phi^\mathsf T\mathbf{v}_1] \\
\mathbf{i}_2^\mathrm{c} &\leftarrow
  \mathbf{y}_2^\mathrm{c}[\mathbf{P}_\phi^\mathsf T\mathbf{v}_2] \\
\mathbf{z}_{1,m} &\leftarrow
  \mathbf{d}_{1,m}[\mathbf{h}_{1,m}[\mathbf{i}_2^\mathrm{ref}]] \\
\mathbf{z}_{2,m} &\leftarrow
  \mathbf{d}_{2,m}[\mathbf{h}_{2,m}[\mathbf{i}_1^\mathrm{ref}]]
\end{aligned}
```

## Model Variables

### Internal Variables

#### Differential

None.

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$\mathbf{i}_1^\mathrm{ref}$ | [A] | Reflected current at terminal 1 | $\mathbf{i}_1^\mathrm{ref} \in \mathbb{R}^K$
$\mathbf{i}_2^\mathrm{ref}$ | [A] | Reflected current at terminal 2 | $\mathbf{i}_2^\mathrm{ref} \in \mathbb{R}^K$
$\mathbf{i}_1^\mathrm{inc}$ | [A] | Incident current at terminal 1 | $\mathbf{i}_1^\mathrm{inc} \in \mathbb{R}^K$
$\mathbf{i}_2^\mathrm{inc}$ | [A] | Incident current at terminal 2 | $\mathbf{i}_2^\mathrm{inc} \in \mathbb{R}^K$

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

## Model Equations

### Internal Equations

#### Differential

None.

#### Algebraic

```math
\begin{aligned}
0 &= -\dfrac{1}{2}(\mathbf{i}_1^\mathrm{ref} + \mathbf{i}_1^\mathrm{inc})
     + \mathbf{i}_1^\mathrm{c} \\
0 &= -\dfrac{1}{2}(\mathbf{i}_2^\mathrm{ref} + \mathbf{i}_2^\mathrm{inc})
     + \mathbf{i}_2^\mathrm{c} \\
0 &= -\mathbf{i}_1^\mathrm{inc} + \sum_m \mathbf{z}_{1,m} \\
0 &= -\mathbf{i}_2^\mathrm{inc} + \sum_m \mathbf{z}_{2,m}
\end{aligned}
```

### External Equations

The line is a device of the [bus current balance](../../../Bus/README.md#model-equations)
at each terminal. The current that it injects,
$\mathbf{i}_j^\mathrm{inc} - \mathbf{i}_j^\mathrm{c}$ of the conductors at
terminal $j$, is half the difference of the waves:

```math
\begin{aligned}
\mathbf{i}_1 &\leftarrow
  \dfrac{1}{2}\mathbf{P}_\phi(\mathbf{i}_1^\mathrm{inc} - \mathbf{i}_1^\mathrm{ref}) \\
\mathbf{i}_2 &\leftarrow
  \dfrac{1}{2}\mathbf{P}_\phi(\mathbf{i}_2^\mathrm{inc} - \mathbf{i}_2^\mathrm{ref})
\end{aligned}
```

## Initialization

### Initial Values

Symbol | Units | JSON | Description | Default
------ | ----- | ---- | ----------- | -------
$\mathbf{i}_1^\mathrm{ref}$ | [A] | `i_ref1` | Reflected current of each conductor at terminal 1 | Required
$\mathbf{i}_2^\mathrm{ref}$ | [A] | `i_ref2` | Reflected current of each conductor at terminal 2 | Required

### Initialization Validation

Supply both current vectors in conductor order. The reflected currents
before the initial time determine the incident currents through the mode
delays. Both terminal equations must hold at the supplied bus voltages.

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`i_ref1` | [A] | Reflected current at terminal 1 | $\mathbf{i}_1^\mathrm{ref} \in \mathbb{R}^K$
`i_ref2` | [A] | Reflected current at terminal 2 | $\mathbf{i}_2^\mathrm{ref} \in \mathbb{R}^K$
`i_inc1` | [A] | Incident current at terminal 1 | $\mathbf{i}_1^\mathrm{inc} \in \mathbb{R}^K$
`i_inc2` | [A] | Incident current at terminal 2 | $\mathbf{i}_2^\mathrm{inc} \in \mathbb{R}^K$
