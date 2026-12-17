# Synthetic Hawaii

Three-phase EMT case of the
[PhasorDynamics Hawaii case](../../PhasorDynamics/Hawaii/README.md):
37 buses, 77 lumped lines, 12 transformers, 27 loads, 30 synchronous machines
with `Tgov1` governors and `Ieeet1` exciters, 14 of them with an `Ieeest`
stabilizer, and nine plants of `Regca`, `Reecb` and `Repca`.

## Development

- Each synchronous machine has an iron-loss resistance of 300 pu on its
  rating.
- Switch `fault_switch` connects bus 1 to bus 200, which carries a fault
  reactor of 0.01 pu. Switch `discharge_switch` connects bus 200 to the
  discharge resistor at bus 201.

The [state](./Hawaii.state.json) is the balanced 60 Hz operating point, and
has `fault_switch` open and `discharge_switch` closed. The case is used by the
[ThreePhaseFault](../../../examples/EMT/TransientSimulation/ThreePhaseFault/README.md)
example.
