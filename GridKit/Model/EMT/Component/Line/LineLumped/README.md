# LineLumped Model

`LineLumped` represents an $N$-phase, $K$-conductor lumped EMT line over length
$\Delta x$. Series current $\mathbf{i}_{12}$ is directed from terminal 1 to
terminal 2.

## Block Diagram

![LineLumped model block diagram](../../../../../../docs/Figures/EMT/LineLumped/diagram.png)

Figure 1: LineLumped model

The conductor-to-phase mappings are shown in the equations and omitted from
the diagram for clarity.

## Model Parameters

Let $\mathcal{N}=\{1,\ldots,N\}$ index the phases at each terminal and
$\mathcal{K}=\{1,\ldots,K\}$ the conductors.

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$N$ | [-] | `num_phases` | Number of phases | Required, positive integer
$K$ | [-] | `num_conductors` | Number of conductors | Required, positive integer
$\mathbf{c}$ | [-] | `conductors` | Local phase of each conductor | Required, one entry per conductor
$\Delta x$ | [m] | `dx` | Line segment length | Required, positive

### Parameter Validation

```math
\begin{aligned}
N &\in \mathbb{Z}_{>0} \\
K &\in \mathbb{Z}_{>0} \\
\mathbf{c} &\in \mathcal{N}^K \\
\{c_k \mid k \in \mathcal{K}\} &= \mathcal{N} \\
\Delta x &> 0
\end{aligned}
```

### Model Derived Parameters

The matrix $\mathbf{P}_\phi$ sums conductor currents by terminal phase.
Its transpose selects the voltage of each conductor.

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
$\mathbf{i}_{12}$ | `i12` | Output | [A] | Series currents from terminal 1 to terminal 2 | Optional connection, $\mathbf{i}_{12} \in \mathbb{R}^K$

`conductors` indexes each terminal's [selected phases](../../../INPUT_FORMAT.md#devices)
from 1. For example, with `"bus1": [1, 3, 1]`, `"bus2": [2, 2, 3]` and
`"conductors": [2, 1, 2]`, the conductors use bus phases $(1,3,1)$ at
terminal 1 and $(3,2,3)$ at terminal 2.

## Operators

Symbol | Description | Type | Order | JSON | Inputs | Outputs
------ | ----------- | ---- | ----- | ---- | ------ | -------
$\mathbf{z}$ | Per-unit-length series impedance | [VectorFit](../../../Operators/Rational/VectorFit/README.md) | $KQ_{\mathbf{z}}$ | `Zp` | $\mathbb{R}^K$ | $\mathbb{R}^K$
$\mathbf{y}_1$ | Per-unit-length shunt admittance at terminal 1 | [VectorFit](../../../Operators/Rational/VectorFit/README.md) | $KQ_{\mathbf{y}}$ | `Yp` | $\mathbb{R}^K$ | $\mathbb{R}^K$
$\mathbf{y}_2$ | Per-unit-length shunt admittance at terminal 2 | [VectorFit](../../../Operators/Rational/VectorFit/README.md) | $KQ_{\mathbf{y}}$ | `Yp` | $\mathbb{R}^K$ | $\mathbb{R}^K$

`Zp` and `Yp` are $K$ by $K$. Each terminal has half the line's shunt
admittance. The terminals share `Yp` coefficients and keep separate memory
states. Omit `Yp` for a line without shunts.

A nonzero column $k$ of $\mathbf{E}^{\mathbf{z}}$ introduces
$\mathrm{d}i_{12,k}/\mathrm{d}t$. A nonzero column $k$ of
$\mathbf{E}^{\mathbf{y}}$ introduces the voltage derivative of phase
$c_k$ at each terminal.

## Model Variables

### Internal Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$i_{12,k}$ | [A] | Series current from terminal 1 to terminal 2 | A residual uses $\mathrm{d}i_{12,k}/\mathrm{d}t$

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$i_{12,k}$ | [A] | Series current from terminal 1 to terminal 2 | No residual uses $\mathrm{d}i_{12,k}/\mathrm{d}t$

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

```math
0 = \mathbf{P}_\phi^\mathsf T(\mathbf{v}_1-\mathbf{v}_2)
  - \Delta x\,\mathbf{z}[\mathbf{i}_{12}]
```

#### Differential

Row $k$ is differential when row $k$ of $\mathbf{E}^{\mathbf{z}}$ is nonzero.

#### Algebraic

Row $k$ is algebraic when row $k$ of $\mathbf{E}^{\mathbf{z}}$ is zero.

### Coupling Terms

The conductor currents contribute to each terminal's
[current balance](../../../Bus/README.md#model-equations) in local phase order.

```math
\begin{aligned}
\Delta \mathbf{i}_1^\mathrm{bus} &\mathrel{+}=
  -\mathbf{P}_\phi\left(
    \mathbf{i}_{12}
    + \dfrac{\Delta x}{2}\,\mathbf{y}_1[\mathbf{P}_\phi^\mathsf T\mathbf{v}_1]
  \right) \\
\Delta \mathbf{i}_2^\mathrm{bus} &\mathrel{+}=
  \mathbf{P}_\phi\left(
    \mathbf{i}_{12}
    - \dfrac{\Delta x}{2}\,\mathbf{y}_2[\mathbf{P}_\phi^\mathsf T\mathbf{v}_2]
  \right)
\end{aligned}
```

## Initialization

### Initial Values

Symbol | Units | JSON | Description | Default
------ | ----- | ---- | ----------- | -------
$\mathbf{i}_{12}$ | [A] | `i12` | Series currents from terminal 1 to terminal 2 in conductor order | Required

### Initialization Validation

Initialize the series memory from $\mathbf{i}_{12}$ and each shunt memory
from its terminal's conductor voltages. The voltage drop across each
conductor must match its impedance response, including the imaginary
part for phasors. DC and sinusoidal voltages balance independently.
At DC neither `Zp` nor `Yp` may have a pole at zero.

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`i12` | [A] | Series current from terminal 1 to terminal 2 | $\mathbf{i}_{12} \in \mathbb{R}^K$
