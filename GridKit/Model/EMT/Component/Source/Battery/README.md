# Battery Model

`Battery` represents a constant voltage behind a resistance between two DC
buses.

## Block Diagram

None.

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$E$ | [V] | `E` | Open-circuit voltage | Required, positive
$R$ | $[\Omega]$ | `R` | Internal resistance | Required, positive

### Parameter Validation

```math
\begin{aligned}
E &> 0 \\
R &> 0
\end{aligned}
```

### Model Derived Parameters

None.

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$v_+$, $i_+$ | `vpos` | Bus | [V], [A] | Positive terminal | Scalar
$v_-$, $i_-$ | `vneg` | Bus | [V], [A] | Negative terminal | Scalar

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

## Model Equations

### Internal Equations

#### Differential

None.

#### Algebraic

```math
0 = -i + \dfrac{1}{R}(E - (v_+ - v_-))
```

### External Equations

The battery is a device of the [bus current balance](../../../Bus/README.md#model-equations)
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
$i$ | [A] | `i` | Current out of the positive terminal | Required

### Initialization Validation

Supply a constant current that satisfies the terminal voltage equation.

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`i` | [A] | Current out of the positive terminal |
