# LoadPQ Model

`LoadPQ` represents a balanced three-phase load of constant active and
reactive power. It has no neutral, so a zero-sequence voltage draws no
current. Below $V^{\min}$ its impedance is constant.

## Block Diagram

None.

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$P$ | [W] | `P` | Active power of the three phases | Default $0$
$Q$ | [var] | `Q` | Reactive power of the three phases, positive for lagging current | Default $0$
$V^{\min}$ | [V] | `Vmin` | Line-to-line RMS voltage below which the impedance is constant | Required, positive
$T_v$ | [s] | `Tv` | Voltage measurement time constant | Required, positive

### Parameter Validation

```math
V^{\min}, T_v > 0
```

### Model Derived Parameters

None.

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$\mathbf{v}$, $\mathbf{i}$ | `bus` | Bus | [V], [A] | Injects the load current | $\mathbf{v}, \mathbf{i} \in \mathbb{R}^3$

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
$v_\mathrm{ms}$ | [V$^2$] | Measured square of the line-to-line RMS voltage |

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$i_n$ | [A] | Current into the bus of phase $n$ |

### External Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$\mathbf{v}$ | [V] | Bus voltages of phases a, b and c | Bus voltage

#### Algebraic

None.

## Model Equations

The voltages $u_n$ have no zero sequence, and phases $n^+$ and $n^-$ follow and
lead phase $n$ by a third of a cycle. The floor uses the shared
[maximum](../../../../../CommonMath.md#maximum).

```math
\begin{aligned}
u_n &= v_n - \dfrac{1}{3}(v_a + v_b + v_c) \\
V_2 &= \max\left(v_\mathrm{ms},\; (V^{\min})^2\right)
\end{aligned}
```

### Internal Equations

#### Differential

```math
0 = -T_v\dfrac{\mathrm{d}v_\mathrm{ms}}{\mathrm{d}t} - v_\mathrm{ms} + u_a^2 + u_b^2 + u_c^2
```

#### Algebraic

```math
0 = -i_n - \dfrac{1}{V_2}\left(P u_n + \dfrac{Q}{\sqrt{3}}(u_{n^+} - u_{n^-})\right), \quad n \in \{a, b, c\}
```

### External Equations

```math
\mathbf{i}_d \leftarrow \mathbf{i}
```

## Initialization

Supply `i` as phasors that satisfy the internal equations. The measured voltage
is that of the bus.

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`i` | [A] | Current into the bus |
`vms` | [V$^2$] | Measured square of the line-to-line RMS voltage |
