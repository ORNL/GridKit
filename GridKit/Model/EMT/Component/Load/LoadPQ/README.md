# LoadPQ Model

`LoadPQ` represents a balanced three-phase load of constant active and
reactive power. It has no neutral, so a zero-sequence voltage draws no
current. Below $V^{\min}$ its impedance is constant.

## Block Diagram

None.

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$P$ | [W] | `P` | Active power of the three phases | Defaults to $0$
$Q$ | [var] | `Q` | Reactive power of the three phases, positive for lagging current | Defaults to $0$
$V^{\min}$ | [V] | `Vmin` | Line-to-line RMS voltage below which the impedance is constant | Required, positive
$T_v$ | [s] | `Tv` | Voltage measurement time constant | Required, positive

### Parameter Validation

```math
\begin{aligned}
V^{\min} &> 0 \\
T_v &> 0
\end{aligned}
```

### Model Derived Parameters

None.

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$\mathbf{v}$, $\mathbf{i}$ | `bus` | Bus | [V], [A] | Injects the load current, phases a, b and c | $\mathbf{v}, \mathbf{i} \in \mathbb{R}^3$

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
$v_\mathrm{ms}$ | [p.u.] | Measured square of the line-to-line RMS voltage | Relative to $(V^{\min})^2$

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$i_n$ | [A] | Current injection into the bus |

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

The voltages $u_n$ have no zero sequence, and $v_2$ is the square of the
voltage with its floor, which uses the shared
[maximum](../../../../../CommonMath.md#maximum):

```math
\begin{aligned}
u_n &= v_n - \dfrac{1}{3}(v_a + v_b + v_c),
\quad n \in \{a, b, c\} \\
v_2 &= (V^{\min})^2\,\text{max}(v_\mathrm{ms},\; 1)
\end{aligned}
```

### Internal Equations

#### Differential

```math
0 = -\dfrac{\mathrm{d}v_\mathrm{ms}}{\mathrm{d}t}
    + \dfrac{1}{T_v}\left(\dfrac{1}{(V^{\min})^2}(u_a^2 + u_b^2 + u_c^2) - v_\mathrm{ms}\right)
```

#### Algebraic

```math
\begin{aligned}
0 &= -i_a - \dfrac{1}{v_2}\left(P u_a + \dfrac{Q}{\sqrt{3}}(u_b - u_c)\right) \\
0 &= -i_b - \dfrac{1}{v_2}\left(P u_b + \dfrac{Q}{\sqrt{3}}(u_c - u_a)\right) \\
0 &= -i_c - \dfrac{1}{v_2}\left(P u_c + \dfrac{Q}{\sqrt{3}}(u_a - u_b)\right)
\end{aligned}
```

### External Equations

The load is device $d$ of the [bus current balance](../../../Bus/README.md#model-equations):

```math
\mathbf{i}_d \leftarrow \mathbf{i}
```

## Initialization

### Initial Values

Symbol | Units | JSON | Description | Default
------ | ----- | ---- | ----------- | -------
$\mathbf{i}$ | [A] | `i` | Current injection into the bus | Required

### Initialization Validation

The phase current injections must satisfy the internal equations at the
cycle mean of the squared voltage

```math
v_\mathrm{ms} \leftarrow \dfrac{1}{2 (V^{\min})^2}\sum_n |U_n|^2,
```

where $U_n$ is the phasor of $u_n$. The equation for $v_\mathrm{ms}$ sets
its derivative, which can be nonzero for unbalanced voltages.

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`i` | [A] | Load current injection | $\mathbf{i} \in \mathbb{R}^3$
`vms` | $[\mathrm{V}^2]$ | Measured square of the line-to-line RMS voltage | $(V^{\min})^2 v_\mathrm{ms}$
