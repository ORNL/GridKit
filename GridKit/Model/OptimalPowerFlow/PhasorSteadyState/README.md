# Steady State of a PhasorDynamics Case

The [`Initialization`](../../../../examples/OptimalPowerFlow/Initialization/README.md)
example uses [`OptimalPowerFlow`](../README.md) to solve for the initial state
of a [PhasorDynamics](../../PhasorDynamics/README.md) case. The two programs
exchange the solution through a [state file](../../PhasorDynamics/STATE.md).

## Models

Each island needs a specified voltage. An ordinary [bus](../Bus/README.md)
balances active and reactive power. A `BusInfinite` exchanges power freely at
its specified voltage. [Branches](../Branch/README.md) retain their tap and
phase shift. A `LoadZ` uses the impedance terms of [Load](../Load/README.md).
A `LoadZIP` takes its initial voltage as nominal, so its specified initial
power is constant in this problem.

The objective sums the squared terminal current of each machine and converter
on its own base, weighted by its rating on the system base. Controllers add
constraints only. A case cannot mix this objective with `Generator` costs.

Model | Steady-state constraints
------|-------------------------
[`Genrou`](Machine/GENROU/README.md) | Round-rotor machine at synchronous speed with saturation
[`Gensal`](../../PhasorDynamics/SynchronousMachine/GENSAL/README.md) | Salient-pole machine at synchronous speed with direct-axis saturation
[`GenClassical`](../../PhasorDynamics/SynchronousMachine/GenClassical/README.md) | Mechanical power including winding losses and field voltage behind transient reactance
[`Tgov1`](../../PhasorDynamics/Governor/Tgov1/README.md) | Droop reference and valve limits
[`GastPti`](../../PhasorDynamics/Governor/GASTPTI/README.md) | Load and temperature selector with fuel-flow limits
[`Hygov`](../../PhasorDynamics/Governor/HYGOV/README.md) | Bounded gate, gate-power curve, head, no-load flow and permanent droop at zero speed deviation
[`SexsPti`](../../PhasorDynamics/Exciter/SEXS-PTI/README.md) | Voltage reference and field-voltage limits
[`Ieeet1`](../../PhasorDynamics/Exciter/IEEET1/README.md) | Voltage reference, field saturation, speed multiplier and regulator limits
[`Esdc1a`](../../PhasorDynamics/Exciter/ESDC1A/README.md) | Saturated field, speed multiplier, regulator limits, optional zero field limit and UEL routing
[`Scrx`](../../PhasorDynamics/Exciter/SCRX/README.md) | Source multiplier, regulator limits and lag bypass
[`Ieeest`](../../PhasorDynamics/Stabilizer/IEEEST/README.md) | Limited washout output, including the zero-time-constant bypass
[`Regca`](../../PhasorDynamics/Converter/REGCA/README.md) | Terminal power and current commands with low-voltage gain, optional active-current ceiling and high-voltage reactive-current management
[`Reecb`](../../PhasorDynamics/Controller/REECB/README.md) | Active order, reactive or voltage control, voltage support and current priority
[`Repca`](../../PhasorDynamics/Controller/REPCA/README.md) | Compensated voltage, power and frequency references at zero control error, with bounded plant commands

## Ports

A model uses the ports of its PhasorDynamics counterpart. A connected input
and its source share one variable. Power and current signals use the system
base. In direct voltage control, `Reecb.qext` carries a voltage.

Open references and commands are unknowns. Open speed, stabilizer, limiter
and auxiliary inputs default to zero, and open frequency defaults to 1 p.u.
`Scrx` requires a bus and uses its voltage for open `ec` and `et` inputs.
`Reecb` infers missing power feedback from its current commands.

## State

The example fixes the supplied bus voltages and independent control inputs.
It checks all specified signals against the solution. Each `LoadZIP`'s
`p` and `q` are injections into its bus, so OPF uses `-p` and `-q` as the demand.

`Bus::current(P, Q)` returns the real and imaginary parts of the current of a
load or machine into its bus on the system base.

```math
i_\mathrm{r} = \frac{P V_\mathrm{r} + Q V_\mathrm{i}}{V_\mathrm{r}^2 + V_\mathrm{i}^2},
\qquad
i_\mathrm{i} = \frac{P V_\mathrm{i} - Q V_\mathrm{r}}{V_\mathrm{r}^2 + V_\mathrm{i}^2}.
```
