# Synthetic Hawaii, Complete Controls

Three-phase EMT case of the
[PhasorDynamics Hawaii case](../../PhasorDynamics/Hawaii/README.md) with the
controls of its dynamic data: the network and machines of
[Hawaii](../Hawaii/README.md), with 12 `Ieeeg1` and 18 `Ggov1` governors, 14
`Esst4b`, 8 `Ieeet1`, 6 `Exst1Pti` and 2 `Esst1a` exciters, 14 `Ieeest`
stabilizers, and nine plants of `Regca`, `Reeca` and `Repca`.

## Development

- Each synchronous machine has an iron-loss resistance of 300 pu on its
  rating.
- Switch `fault_switch` connects bus 1 to bus 200, which carries a fault
  reactor of 0.01 pu. Switch `discharge_switch` connects bus 200 to the
  discharge resistor at bus 201.
- A `Pmu` on each machine with a `Ggov1` governor or an `Esst4b` exciter
  measures its power.
- `Trate` is the machine rating where the dynamic data gives zero.
- Eleven `Ggov1` governors start above `Vmax` = 1, which is raised to the
  fuel command of rated power, `1/Kturb + Wfnl`.
- `Vref0` of `Reeca` is the initial terminal voltage, and `Thld2` is zero.

The [state](./HawaiiComplete.state.json) is the balanced 60 Hz operating point
of [Hawaii](../Hawaii/README.md), with each control at rest. It has
`fault_switch` open, `discharge_switch` closed and `voel` of 999 at the
`Esst4b` and `Esst1a` exciters.
