# Optimal Power Flow

AC optimal power flow in Cartesian coordinates: the least-cost operating point
within the component limits.

## Formulation

```math
\begin{aligned}
\min_x \quad & f(x) \\
\text{subject to} \quad & g_l \le g(x) \le g_u \\
& x_l \le x \le x_u
\end{aligned}
```

The objective is the sum of the component contributions $f(x) = \sum_k f_k(x)$.
An equality has $g_l = g_u = 0$. Every island needs a reference bus, which the system does
not check. Cartesian voltages make a solution a starting point for phasor
dynamics.

## Components

A component owns blocks of internal variables and constraints. As in
PhasorDynamics, it can connect to buses, signal inputs, and signal outputs.
Buses derive from `BusBase` and devices from `Component`. Each binds its own
blocks of the system vectors. Device blocks come first, followed by open
signal inputs and then bus blocks. Buses start the balance equations before
devices add their injections through ports connected to those buses.

- Each port declares how many variables it reads and how many coupling terms
  it contributes. The bus shares only its voltage and power balance equations.
  For example, a generator contributes active and reactive power to the bus
  balance equations without reading the bus voltage.
- [Signal ports](../Signals/README.md) connect one output to any number of
  inputs. They share the same optimization variable and add no constraints.
  Each open input gets its own variable, which can be fixed through its bounds.

`tagInequality()` marks each constraint as an inequality or an equality, as
`tagDifferentiable()` marks the variables in PhasorDynamics. `allocate()`
composes the system and builds the sparsity patterns. `initialize()` sets
the bounds and default values. Before solving, an application can set its
starting point in `x()` and fix variables with `fixVariable()`.

Enzyme differentiates the components for the gradient, the constraint
Jacobian, and the Hessian of
$\sigma f + \lambda^T g$ at the multipliers `lambda()`.

## Data

`parseSystemModelData` reads a JSON case in the
[case format](../PhasorDynamics/INPUT_FORMAT.md) with the classes
[`Bus`](Bus/README.md), [`Branch`](Branch/README.md),
[`Generator`](Generator/README.md), and [`Load`](Load/README.md), in per unit
on the system base `va_base`. It reads the `number` and `params` of each bus and
the `class`, `id`, `ports`, and `params` of each device, and ignores other keys.
An unknown class, parameter, or port is an error. Real parameters are finite
and accept integers. `reference` and `in_service` are booleans, and $u$ is 1 in
service and 0 out of service. `Bus` and `Branch` share their class names with
PhasorDynamics but not their parameters, so a case file belongs to one family.

The [`Initialization` example](../../../examples/OptimalPowerFlow/Initialization/README.md)
builds a [steady-state model](PhasorSteadyState/README.md) from a PhasorDynamics
case and a partial state, then writes the solution for `DynamicSimulation`.
