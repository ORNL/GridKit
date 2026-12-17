# Signal Model

`Signal` owns $N$ signals $\mathbf{s}$ that models read at their inputs. A
constant signal has the value that the state gives until an event changes it.
For a signal that follows an output, the producer adds the output to the
residual of $\mathbf{s}$. The system adds one `Signal` for the inputs that a
case leaves out and one for the outputs that inputs read.

## Block Diagram

None.

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$N$ | [-] | `N` | Number of signals | Required, positive integer
$\mathrm{constant}$ | [-] | `constant` | Whether the signals are constant | Default `false`

### Parameter Validation

```math
N \in \mathbb{Z}_{>0}
```

### Model Derived Parameters

None.

## Model Ports

None.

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
$s_n$ | $[s]$ | Signal | The signal is constant or a reader uses $\mathrm{d}s_n/\mathrm{d}t$ in a residual

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$s_n$ | $[s]$ | Signal | Follows an output and no residual uses $\mathrm{d}s_n/\mathrm{d}t$

### External Variables

#### Differential

None.

#### Algebraic

None.

## Model Equations

### Internal Equations

For a constant signal,

```math
0 = -\dfrac{\mathrm{d}\mathbf{s}}{\mathrm{d}t}
```

If the signal follows an output $\mathbf{y}$,

```math
0 = -\mathbf{s} + \mathbf{y}
```

#### Differential

The constant signal equation is differential. For a signal that follows
an output, row $n$ is differential if $y_n$ contains a derivative.

#### Algebraic

When $y_n$ contains no derivatives, row $n$ is algebraic even if a reader
uses $\mathrm{d}s_n/\mathrm{d}t$ in another row.

### External Equations

None.

## Initialization

Supply `s` for a signal listed in the case. A constant signal requires
numbers. The system initializes shared signals from their producers.

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`s` | $[s]$ | Signal | $\mathbf{s} \in \mathbb{R}^N$
