# Steady State of a PhasorDynamics Case

The [`Initialization`](../../../../examples/OptimalPowerFlow/Initialization/README.md)
example uses [`OptimalPowerFlow`](../README.md) to solve for the initial state
of a [PhasorDynamics](../../PhasorDynamics/README.md) case. The two programs
exchange the solution through a [state file](../../PhasorDynamics/STATE.md).

## Models

The buses, branches, and loads are the [`Bus`](../Bus/README.md),
[`Branch`](../Branch/README.md), and [`Load`](../Load/README.md) of
`OptimalPowerFlow`. A `LoadZIP` uses its initial voltage as its nominal voltage,
so its specified power is constant in the steady-state problem.

Model                                           | Constraints     | Adds to signals
------------------------------------------------|-----------------|----------------
[`Genrou`](SynchronousMachine/GENROU/README.md) | Machine at rest | `pmech`, `efd`

Other classes and subsystems are unsupported.

## Ports

Each signal port connects to a [`Signal`](Signal/README.md) by number. An
unconnected port gets its own signal. At most one model can set a signal.
A signal with no contribution is zero.

## State

The example fixes the supplied bus voltages and machine signals. Each load's
`p` and `q` are injections into its bus, so OPF uses `-p` and `-q` as the demand.

After `evaluateConstraints()`, `SystemModel::current(id)` returns the real and
imaginary parts of the load or machine current into its bus on the system base.

```math
i_\mathrm{r} = \frac{P V_\mathrm{r} + Q V_\mathrm{i}}{V_\mathrm{r}^2 + V_\mathrm{i}^2},
\qquad
i_\mathrm{i} = \frac{P V_\mathrm{i} - Q V_\mathrm{r}}{V_\mathrm{r}^2 + V_\mathrm{i}^2}.
```
