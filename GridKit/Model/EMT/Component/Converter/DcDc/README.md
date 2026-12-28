# DcDc Model

`DcDc` represents a half-bridge DC-DC converter with an inductor on its low
side. The upper switch connects the inductor to the positive rail and the
lower switch to the negative rail. The low side is referenced to the negative
rail, and power flows in both directions.

## Block Diagram

None.

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$R$ | $[\Omega]$ | `R` | Inductor resistance | Nonnegative, defaults to $0$
$L$ | [H] | `L` | Inductance | Required, positive
$f_\mathrm{c}$ | [Hz] | `fc` | Carrier frequency | Required, positive
$\alpha$ | [-] | `alignment` | Position of the pulse in the carrier period | From $0$ to $1$, defaults to $0.5$
$\mu$ | $[\mathrm{s}^{-1}]$ | `mu` | Smoothing scale of the switching edges | Positive, defaults to $240$

### Parameter Validation

```math
\begin{aligned}
R &\ge 0 \\
L &> 0
\end{aligned}
```

### Model Derived Parameters

None.

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$v_+$, $i_+$ | `vpos` | Bus | [V], [A] | Positive rail of the DC link | Scalar
$v_-$, $i_-$ | `vneg` | Bus | [V], [A] | Negative rail of the DC link | Scalar
$v_\mathrm{low}$, $i_\mathrm{low}$ | `vlow` | Bus | [V], [A] | Low side | Scalar
$d$ | `duty` | Input | [-] | Duty ratio of the upper switch | Optional connection
$i$ | `i` | Output | [A] | Inductor current toward the switches | Optional connection

The duty ratio may come from
[DcPowerControl](../../Controller/DcPowerControl/README.md).

## Submodels

Symbol | Description | Type | Order | JSON | Inputs | Outputs
------ | ----------- | ---- | ----- | ---- | ------ | -------
$\mathbf{p}$ | Switching function of the upper switch | [PWM](../../../Operators/Modulation/PWM/README.md) | $0$ | `fc`, `alignment`, `mu` | $\mathbb{R}$ | $\mathbb{R}$

### Submodel Validation

None beyond that of [PWM](../../../Operators/Modulation/PWM/README.md#parameter-validation).

### Submodel Wiring

The modulation signal of $\mathbf{p}$ is $2d - 1$, and its output sets $s$.

## Model Variables

### Internal Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$i$ | [A] | Inductor current toward the switches |

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$s$ | [-] | Switching function of the upper switch |

### External Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$v_+$ | [V] | Voltage of the positive rail | A residual uses $\mathrm{d}v_+/\mathrm{d}t$
$v_-$ | [V] | Voltage of the negative rail | A residual uses $\mathrm{d}v_-/\mathrm{d}t$
$v_\mathrm{low}$ | [V] | Voltage of the low side | A residual uses $\mathrm{d}v_\mathrm{low}/\mathrm{d}t$

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$v_+$ | [V] | Voltage of the positive rail | No residual uses $\mathrm{d}v_+/\mathrm{d}t$
$v_-$ | [V] | Voltage of the negative rail | No residual uses $\mathrm{d}v_-/\mathrm{d}t$
$v_\mathrm{low}$ | [V] | Voltage of the low side | No residual uses $\mathrm{d}v_\mathrm{low}/\mathrm{d}t$
$d$ | [-] | Duty ratio of the upper switch | Signal input

## Model Equations

### Internal Equations

#### Differential

```math
0 = -\dfrac{\mathrm{d}i}{\mathrm{d}t}
    + \dfrac{1}{L}\left(v_\mathrm{low} - v_- - s(v_+ - v_-) - R i\right)
```

#### Algebraic

```math
0 = -s + \mathbf{p}[2d - 1]
```

### External Equations

The converter is a device of the [bus current balance](../../../Bus/README.md#model-equations)
at each rail and at the low side:

```math
\begin{aligned}
i_+ &\leftarrow s\,i \\
i_- &\leftarrow (1 - s)\,i \\
i_\mathrm{low} &\leftarrow -i
\end{aligned}
```

## Initialization

### Initial Values

Symbol | Units | JSON | Description | Default
------ | ----- | ---- | ----------- | -------
$d$ | [-] | `duty` | Duty ratio of the upper switch | Required
$i$ | [A] | `i` | Inductor current toward the switches | Required

### Initialization Validation

Supply real constants. The initial switching function determines the
inductor current derivative and the currents at the DC rails.

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`i` | [A] | Inductor current toward the switches | Output
`s` | [-] | Switching function of the upper switch |
