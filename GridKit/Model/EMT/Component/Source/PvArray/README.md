# PvArray Model

`PvArray` represents a photovoltaic array by five points of its
current-voltage curve, scaled by the irradiance.

## Block Diagram

None.

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$V_k$ | [V] | `V` | Voltage at each point of the curve, from zero to open circuit | Required, five values
$I_k$ | [A] | `I` | Current at each point of the curve, from short circuit to zero | Required, five values

### Parameter Validation

```math
\begin{aligned}
0 = V_0 &< V_1 < V_2 < V_3 < V_4 \\
I_0 &> 0 \\
I_0 &\ge I_1 \ge I_2 \ge I_3 \ge I_4 = 0
\end{aligned}
```

### Model Derived Parameters

```math
m_k = \dfrac{I_{k+1} - I_k}{V_{k+1} - V_k}, \quad k = 0, 1, 2, 3
```

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$v_+$, $i_+$ | `vpos` | Bus | [V], [A] | Positive terminal | Scalar
$v_-$, $i_-$ | `vneg` | Bus | [V], [A] | Negative terminal | Scalar
$g$ | `irradiance` | Input | [-] | Irradiance over that of the curve | Optional connection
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
$v_+$ | [V] | Voltage of the positive terminal | A residual uses $\mathrm{d}v_+/\mathrm{d}t$
$v_-$ | [V] | Voltage of the negative terminal | A residual uses $\mathrm{d}v_-/\mathrm{d}t$

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$v_+$ | [V] | Voltage of the positive terminal | No residual uses $\mathrm{d}v_+/\mathrm{d}t$
$v_-$ | [V] | Voltage of the negative terminal | No residual uses $\mathrm{d}v_-/\mathrm{d}t$
$g$ | [-] | Irradiance over that of the curve | Signal input

## Model Equations

The shared [ramp](../../../../../CommonMath.md#ramp) $\rho$ rounds the three
inner points of the curve.

### Internal Equations

#### Differential

None.

#### Algebraic

With the voltage $v = v_+ - v_-$ of the array,

```math
0 = -i + g\left(I_0 + m_0 v
     + V_4\sum_{k=1}^{3}(m_k - m_{k-1})\,\rho\left(\dfrac{1}{V_4}(v - V_k)\right)\right)
```

### External Equations

The array is a device of the [bus current balance](../../../Bus/README.md#model-equations)
at each terminal:

```math
\begin{aligned}
i_+ &\leftarrow i \\
i_- &\leftarrow -i
\end{aligned}
```

## Initialization

### Initial Values

Symbol | Units | JSON | Description | Default
------ | ----- | ---- | ----------- | -------
$g$ | [-] | `irradiance` | Irradiance relative to the reference curve | Required
$i$ | [A] | `i` | Current out of the positive terminal | Required

### Initialization Validation

The irradiance and current are real constants. Irradiance must be
nonnegative and the current must satisfy the array equation.

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`i` | [A] | Current out of the positive terminal | Output
