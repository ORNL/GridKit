# Optimal Power Flow

AC optimal power flow in Cartesian coordinates over a PhasorDynamics case: the
steady state of its models with the least loading, within their limits.

## Formulation

```math
\begin{aligned}
\min_x \quad & f(x) \\
\text{subject to} \quad & g_l \le g(x) \le g_u \\
& x_l \le x \le x_u
\end{aligned}
```

The objective and each constraint sum component contributions, and an equality
has $g_l = g_u = 0$. The first bus is the angle reference of the system, and a
second island is not checked for. Cartesian voltages make a solution a starting
point for phasor dynamics.

## Components

A component owns blocks of the variables and constraints. At each port it reads
the variables of another component and adds to its constraints, so a device
adds its power to the balance of its bus. `tagInequality()` marks each
constraint as an inequality or an equality, as `tagDifferentiable()` marks the
variables in PhasorDynamics. `allocate()` composes the system and builds the
sparsity patterns, and `initialize()` sets the bounds and the flat start.
Enzyme differentiates the components for the gradient, the constraint Jacobian,
and the Hessian of $\sigma f + \lambda^T g$ at the multipliers `lambda()`.

A device may give signals. A signal is one of its variables, named by an id in
the case as in PhasorDynamics, and a port of another device that names the id
reads that variable. A machine gives `pmech` and `efd`, and its governor and
exciter read them. A converter gives its current commands, branch powers, and
branch current. Its electrical control reads them and gives its Volt/VAr
reference, which the plant control reads. A model names the PhasorDynamics
ports it reads in `PORTS` and the signals it gives in `SIGNALS`.

## Data

The family has no case format of its own. A `SystemModel` is constructed from
the `PhasorDynamics::SystemModelData` of a case in the
[case format](../PhasorDynamics/INPUT_FORMAT.md), with a state applied, and
each model reads the data of the PhasorDynamics class it is the steady state
of: [`Bus`](Bus/README.md), [`Branch`](Branch/README.md),
[`Esdc1a`](Exciter/ESDC1A/README.md), [`GastPti`](Governor/GASTPTI/README.md),
[`GenClassical`](SynchronousMachine/GenClassical/README.md),
[`Genrou`](SynchronousMachine/GENROU/README.md),
[`Gensal`](SynchronousMachine/GENSAL/README.md),
[`Hygov`](Governor/HYGOV/README.md), [`Ieeet1`](Exciter/IEEET1/README.md),
[`LoadZ`](Load/LoadZ/README.md), [`LoadZIP`](Load/LoadZIP/README.md),
[`Reecb`](Controller/REECB/README.md), [`Regca`](Converter/REGCA/README.md),
[`Repca`](Controller/REPCA/README.md), [`SexsPti`](Exciter/SEXS-PTI/README.md),
and [`Tgov1`](Governor/Tgov1/README.md).

A model reads the parameters that enter its steady state and connects the
ports of its `PORTS`, and the rest of the PhasorDynamics data is ignored. From
the state it reads the service status, the tap and phase shift of a branch, and
the current of a ZIP load, which with the state voltage of its bus is the
demand. Every other state value is ignored, and the solve starts flat.

A case does not hold voltage limits or an angle reference:
`setVoltageLimits` gives every bus its limits, and the first bus is the
reference. Each bus starts at magnitude one and at its angle in the linear
network at no load, which is zero unless a branch has a phase shift. A stabilizer has no steady-state equations and is skipped. A
`BusInfinite`, a signal-voltage bus, a signal source, and a subsystem have no
steady-state model yet and are rejected.
