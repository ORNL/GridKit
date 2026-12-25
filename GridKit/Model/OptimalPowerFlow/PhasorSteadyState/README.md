# Phasor Steady State

Steady-state models of [PhasorDynamics](../../PhasorDynamics/README.md) devices
for [`OptimalPowerFlow`](../README.md). A solution gives the set points of the
devices, or the initial state of a simulation as in the
[`Initialization`](../../../../examples/OptimalPowerFlow/Initialization/README.md)
example.

## Models

The buses, branches, and loads are the [`Bus`](../Bus/README.md),
[`Branch`](../Branch/README.md), and [`Load`](../Load/README.md) of
`OptimalPowerFlow`. A `LoadZIP` uses its initial voltage as its nominal voltage,
so its power is constant in the steady-state problem.

Model                                | Constraints     | Buses | Signal inputs  | Signal outputs
-------------------------------------|-----------------|-------|----------------|---------------
[`Genrou`](Machine/GENROU/README.md) | Machine at rest | `bus` | `pmech`, `efd` | `speed`

## Ports

A model has the ports of its PhasorDynamics model. Each signal has one source,
and an open signal input is an unknown of the problem.

## Terminal Current

`Bus::current(P, Q)` returns the real and imaginary parts of the current of a
load or machine into its bus on the system base.

```math
i_\mathrm{r} = \frac{P V_\mathrm{r} + Q V_\mathrm{i}}{V_\mathrm{r}^2 + V_\mathrm{i}^2},
\qquad
i_\mathrm{i} = \frac{P V_\mathrm{i} - Q V_\mathrm{r}}{V_\mathrm{r}^2 + V_\mathrm{i}^2}.
```
