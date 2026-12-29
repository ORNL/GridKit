# SignalSource

A signal source publishes real and imaginary values on two output ports.

## Model Parameters

`ConstantSignalSource` sets both output values directly.

Symbol | Units       | JSON | Description                     | Typical Value | Note
-------|-------------|------|---------------------------------|---------------|-----
$S_r$  | unspecified | `Sr` | Constant real output value      | 0.0           |
$S_i$  | unspecified | `Si` | Constant imaginary output value | 0.0           |

`FunctionSignalSource` uses `Fr` for the real output and `Fi` for the imaginary output.

### Parameter Validation

Each of `Fr` and `Fi` must be `sin` or `cos`.

### Model Derived Parameters

None.

## Model Ports

Name | Port   | Description
-----|--------|-----------------------------------
`sr` | Output | Real signal component $S_r$
`si` | Output | Imaginary signal component $S_i$

## Model Variables

### Internal Variables

#### Differential

None.

#### Algebraic

None.

### External Variables

#### Differential

None.

#### Algebraic

None.

## Model Equations

### Internal Equations

#### Differential

None.

#### Algebraic

None.

### External Equations

None.

## Initialization

### Initial Values

Symbol | Units  | JSON | Description                | Default
-------|--------|------|----------------------------|--------
$S_r$  | [p.u.] | `sr` | Real signal component      |
$S_i$  | [p.u.] | `si` | Imaginary signal component |

### Output Initialization

`ConstantSignalSource` uses `Sr` and `Si`. `FunctionSignalSource` evaluates
`Fr` and `Fi` at the initial time.

## Monitors

None.
