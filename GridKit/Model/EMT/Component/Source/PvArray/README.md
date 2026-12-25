# PvArray Model

`PvArray` represents a photovoltaic array by five points of its
current-voltage curve, scaled by the irradiance.

## Block Diagram

None.

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$\mathbf{V}$ | [V] | `V` | Voltage at each point of the curve, from zero to open circuit | Required, five values
$\mathbf{I}$ | [A] | `I` | Current at each point of the curve, from short circuit to zero | Required, five values

### Parameter Validation

```math
\begin{aligned}
0 = V_0 &< V_1 < V_2 < V_3 < V_4 \\
0 < I_0, \quad I_0 \ge I_1 &\ge I_2 \ge I_3 \ge I_4 = 0
\end{aligned}
```

### Model Derived Parameters

```math
m_k = \dfrac{I_{k+1} - I_k}{V_{k+1} - V_k}, \quad k \in \{0, 1, 2, 3\}
```

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$v_+$, $i$ | `vpos` | Bus | [V], [A] | Positive terminal | Scalar
$v_-$, $-i$ | `vneg` | Bus | [V], [A] | Negative terminal | Scalar
$g$ | `irradiance` | Input | [-] | Irradiance over that of the curve | Nonnegative scalar
$i$ | `i` | Output | [A] | Current out of the positive terminal | Optional connection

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
$i$ | [A] | Current out of the positive terminal |

### External Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$v_+$ | [V] | Voltage of the positive terminal | Bus voltage
$v_-$ | [V] | Voltage of the negative terminal | Bus voltage

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$g$ | [-] | Irradiance over that of the curve | Signal input

## Model Equations

The shared [ramp](../../../../../CommonMath.md#ramp) $\rho$ rounds the three inner points.

### Internal Equations

#### Differential

None.

#### Algebraic

```math
\begin{aligned}
v &= v_+ - v_- \\
0 &= -i + g\left(I_0 + m_0 v
     + V_4\sum_{k=1}^{3}(m_k - m_{k-1})\,\rho\left(\dfrac{v - V_k}{V_4}\right)\right)
\end{aligned}
```

### External Equations

```math
\begin{aligned}
i_+ &\leftarrow i \\
i_- &\leftarrow -i
\end{aligned}
```

## Initialization

Supply `irradiance`, and `i` as a constant that satisfies the internal equation.

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`i` | [A] | Current out of the positive terminal |
