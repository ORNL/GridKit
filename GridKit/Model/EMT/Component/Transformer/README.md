# Transformer Model

`Transformer` represents a three-phase ($N=3$) bank of two-winding transformers in
instantaneous phase coordinates with a duality-derived $\pi$ core. Terminal
connection maps apply the winding configuration. Currents $\mathbf{i}_1$ and
$\mathbf{i}_2$ are injected from the transformer into the EMT buses.

> [!NOTE]
> Internal quantities use the rated transformer per-unit bases. The
> magnetizing branch is split between the two winding nodes. Phases are
> magnetically independent; core topology, hysteresis, and capacitances are not
> represented.
> The reference is Jazebi et al., Duality Derived Transformer Models for
> Low-Frequency Electromagnetic Transients, Parts I and II.

## Block Diagram

![Transformer model block diagram](../../../../../docs/Figures/EMT/Transformer/diagram.png)

Figure 1: Transformer model

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$S_\mathrm{b}$ | [VA] | `S` | Rated three-phase apparent power | Required, positive
$V_1$ | [V] | `V1` | Rated line-to-line RMS voltage of winding 1 | Required, positive
$V_2$ | [V] | `V2` | Rated line-to-line RMS voltage of winding 2 | Required, positive
$f_\mathrm{b}$ | [Hz] | `f` | Rated frequency | Required, positive
$\mathbf{P}_1$ | [-] | `P1` | Terminal 1 connection map | Default $\mathbf{I}_N$
$\mathbf{P}_2$ | [-] | `P2` | Terminal 2 connection map | Default $\mathbf{I}_N$
$\tau$ | [p.u.] | `tap` | Off-nominal ratio on winding 1 | Default $1$
$R$ | [p.u.] | `R` | Short-circuit resistance | Nonnegative, defaults to $0$
$X$ | [p.u.] | `X` | Short-circuit reactance | Required, positive
$I_0$ | [p.u.] | `I0` | No-load current at rated voltage | Required, positive
$P_0$ | [W] | `P0` | No-load loss at rated voltage | Nonnegative, defaults to $0$
$\psi_\mathrm{K}$ | [p.u.] | `knee` | Knee flux linkage | Default $1.2$
$L_\mathrm{sat}$ | [p.u.] | `Lsat` | Saturated magnetizing inductance | Positive, defaults to $2X$
$\beta$ | [-] | `split` | Winding 1 share of the magnetizing branch | Default $0.5$

### Parameter Validation

```math
\begin{aligned}
S_\mathrm{b}, V_1, V_2, f_\mathrm{b} &> 0 \\
\tau &> 0 \\
R &\ge 0 \\
X &> 0 \\
P_0 &\ge 0 \\
I_0 &> \dfrac{1}{S_\mathrm{b}} P_0 \\
\psi_\mathrm{K} &> 0 \\
0 < L_\mathrm{sat} &< L_\mathrm{m} \\
0 \le \beta &\le 1 \\
\mathbf{P}_1, \mathbf{P}_2 &\in \{-1, 0, 1\}^{N \times N}
\end{aligned}
```

Each column of $\mathbf{P}_e$ has one entry $+1$. The windings of a terminal are
either all to ground, with zeros elsewhere, or all between two phases, with one
entry $-1$ per column. Ungrounded neutrals are not represented.

### Model Derived Parameters

For terminal $e \in \{1,2\}$,

```math
\begin{aligned}
\omega_\mathrm{b} &= 2\pi f_\mathrm{b} \\
V_{\mathrm{pk},e} &= \begin{cases}
  \sqrt{2/3}\,V_e & \text{windings to ground} \\
  \sqrt{2}\,V_e & \text{windings between two phases}
\end{cases} \\
I_{\mathrm{pk},e} &= \dfrac{2 S_\mathrm{b}}{3 V_{\mathrm{pk},e}} \\
R_1 = R_2 &= \dfrac{1}{2} R \\
G_\mathrm{c} &= \dfrac{1}{S_\mathrm{b}} P_0 \\
L_\mathrm{m} &= \dfrac{1}{\sqrt{I_0^2 - G_\mathrm{c}^2}} \\
\beta_1 = \beta, \qquad \beta_2 &= 1 - \beta
\end{aligned}
```

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$\mathbf{v}_1$, $\mathbf{i}_1$ | `bus1` | Bus | [V], [A] | Terminal 1 bus voltage and current injection | $\mathbf{v}_1, \mathbf{i}_1 \in \mathbb{R}^N$
$\mathbf{v}_2$, $\mathbf{i}_2$ | `bus2` | Bus | [V], [A] | Terminal 2 bus voltage and current injection | $\mathbf{v}_2, \mathbf{i}_2 \in \mathbb{R}^N$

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
$\mathbf{i}_{12}$ | [p.u.] | Series leakage current from node 1 to node 2 | $\mathbf{i}_{12} \in \mathbb{R}^N$
$\boldsymbol{\psi}_1$ | [p.u.] | Node 1 magnetizing flux linkage | $\boldsymbol{\psi}_1 \in \mathbb{R}^N$
$\boldsymbol{\psi}_2$ | [p.u.] | Node 2 magnetizing flux linkage | $\boldsymbol{\psi}_2 \in \mathbb{R}^N$

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$\mathbf{i}_\mathrm{w1}$ | [p.u.] | Winding 1 current, positive into the winding | $\mathbf{i}_\mathrm{w1} \in \mathbb{R}^N$
$\mathbf{i}_\mathrm{w2}$ | [p.u.] | Winding 2 current, positive into the winding | $\mathbf{i}_\mathrm{w2} \in \mathbb{R}^N$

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

The connection maps give the winding voltages, and the winding resistances the
node voltages:

```math
\begin{aligned}
\mathbf{v}_{\mathrm{w},e} &= \dfrac{1}{V_{\mathrm{pk},e}}\,\mathbf{P}_e^\mathsf{T}\mathbf{v}_e \\
\mathbf{e}_1 &= \mathbf{v}_\mathrm{w1} - R_1\,\mathbf{i}_\mathrm{w1} \\
\mathbf{e}_2 &= \tau\left(\mathbf{v}_\mathrm{w2} - R_2\,\mathbf{i}_\mathrm{w2}\right)
\end{aligned}
```

The magnetizing characteristic uses the
[ramp](../../../../CommonMath.md#ramp) $\rho$ and applies elementwise:

```math
\begin{aligned}
g(\psi) &= \dfrac{1}{L_\mathrm{m}}\psi
  + \left(\dfrac{1}{L_\mathrm{sat}} - \dfrac{1}{L_\mathrm{m}}\right)
    \left(\rho(\psi - \psi_\mathrm{K}) - \rho(-\psi - \psi_\mathrm{K})\right) \\
\mathbf{i}_{\mathrm{m},e} &= \beta_e\left(g(\boldsymbol{\psi}_e) + G_\mathrm{c}\,\mathbf{e}_e\right)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
0 &= -\dfrac{X}{\omega_\mathrm{b}}\dfrac{\mathrm{d}\mathbf{i}_{12}}{\mathrm{d}t}
     + \mathbf{e}_1 - \mathbf{e}_2 \\
0 &= -\dfrac{1}{\omega_\mathrm{b}}\dfrac{\mathrm{d}\boldsymbol{\psi}_1}{\mathrm{d}t}
     + \mathbf{e}_1 \\
0 &= -\dfrac{1}{\omega_\mathrm{b}}\dfrac{\mathrm{d}\boldsymbol{\psi}_2}{\mathrm{d}t}
     + \mathbf{e}_2
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
0 &= -\mathbf{i}_\mathrm{w1} + \mathbf{i}_{12} + \mathbf{i}_\mathrm{m1} \\
0 &= -\mathbf{i}_\mathrm{w2} + \tau\left(-\mathbf{i}_{12} + \mathbf{i}_\mathrm{m2}\right)
\end{aligned}
```

### External Equations

The transformer is a device of the
[bus current balance](../../Bus/README.md#model-equations) at each bus:

```math
\begin{aligned}
\mathbf{i}_1 &\leftarrow -I_\mathrm{pk1}\,\mathbf{P}_1\,\mathbf{i}_\mathrm{w1} \\
\mathbf{i}_2 &\leftarrow -I_\mathrm{pk2}\,\mathbf{P}_2\,\mathbf{i}_\mathrm{w2}
\end{aligned}
```

## Initialization

### Initial Values

Symbol | Units | JSON | Description | Default
------ | ----- | ---- | ----------- | -------
$\mathbf{i}_{12}$ | [p.u.] | `i12` | Series current from node 1 to node 2 on the transformer base | Required

### Initialization Validation

Use the bus voltage frequency $\omega$ for the current phasors. Below the knee
the magnetizing current is the flux linkage over $L_\mathrm{m}$, so the bus
voltages and `i12` give the other variables of each phase as phasors. With
$\sigma = \mathrm{j}\omega/\omega_\mathrm{b}$, and $(a,s)=(1,i_{12})$ for
winding 1 and $(\tau,-i_{12})$ for winding 2,

```math
\begin{aligned}
y_e &\leftarrow \beta_e\left(G_\mathrm{c} + \dfrac{1}{\sigma L_\mathrm{m}}\right) \\
e_e &\leftarrow \dfrac{a}{1 + a^2 R_e y_e}(v_{\mathrm{w},e} - a R_e s) \\
\psi_e &\leftarrow \dfrac{1}{\sigma} e_e \\
i_{\mathrm{w},e} &\leftarrow a(s + y_e e_e)
\end{aligned}
```

The node voltages must satisfy $e_1-e_2=\sigma X i_{12}$ in each phase.
At DC, the node voltages and flux linkages must be zero. The magnitude of the flux
linkage of each magnetizing branch must be below the knee, where the ramp is
negligible, since a saturated magnetizing current is not one phasor.

## Monitors

The magnetizing and winding currents are on the system base, and the other
values on the rated transformer base.

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`i12` | [p.u.] | Series leakage current from node 1 to node 2 | $\mathbf{i}_{12} \in \mathbb{R}^N$
`psi1` | [p.u.] | Node 1 magnetizing flux linkage | $\boldsymbol{\psi}_1 \in \mathbb{R}^N$
`psi2` | [p.u.] | Node 2 magnetizing flux linkage | $\boldsymbol{\psi}_2 \in \mathbb{R}^N$
`e1` | [p.u.] | Node 1 voltage | $\mathbf{e}_1 \in \mathbb{R}^N$
`e2` | [p.u.] | Node 2 voltage | $\mathbf{e}_2 \in \mathbb{R}^N$
`im1` | [p.u.] | Node 1 magnetizing current | $\mathbf{i}_\mathrm{m1} \in \mathbb{R}^N$
`im2` | [p.u.] | Node 2 magnetizing current | $\mathbf{i}_\mathrm{m2} \in \mathbb{R}^N$
`iw1` | [p.u.] | Winding 1 current | $\mathbf{i}_\mathrm{w1} \in \mathbb{R}^N$
`iw2` | [p.u.] | Winding 2 current | $\mathbf{i}_\mathrm{w2} \in \mathbb{R}^N$
