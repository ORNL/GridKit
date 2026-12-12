# Synthetic Illinois (ACTIVSg200)

Three-phase EMT case of the
[PhasorDynamics ACTIVSg200 case](../../PhasorDynamics/ACTIVSg200/README.md):
200 buses, 180 lumped lines, 66 transformers, 109 loads and 40 synchronous
machines, each with the `Tgov1` governor and the `SexsPti` exciter of the
PhasorDynamics case and a `Pmu` at its bus.

## Development

- The lines use the total positive-sequence R, X and B, with a zero-sequence
  impedance of three times and a zero-sequence capacitance of 0.6 times the
  positive-sequence value.
- Each transformer is grounded wye on both sides, with a no-load current of
  0.001 pu and a no-load loss of 20 kW.
- Switch `fault_switch` connects bus 149 to bus 201, which carries the fault
  path: 1 ohm and 1 mH in series, in parallel with 1 kilohm.

The [state](./ACTIVSg200.state.json) is the balanced 60 Hz operating point
with the generator bus voltages of the PhasorDynamics state and the
controllers at rest, and has the switch open. The case is used by the
[ThreePhaseFault](../../../examples/EMT/TransientSimulation/ThreePhaseFault/README.md),
[LineToGroundFault](../../../examples/EMT/TransientSimulation/LineToGroundFault/README.md),
[LoadReferenceStep](../../../examples/EMT/TransientSimulation/LoadReferenceStep/README.md)
and
[VoltageReferenceStep](../../../examples/EMT/TransientSimulation/VoltageReferenceStep/README.md)
examples.
