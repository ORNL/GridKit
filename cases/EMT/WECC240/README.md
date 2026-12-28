# WECC240

Three-phase EMT case of the
[PhasorDynamics WECC240 case](../../PhasorDynamics/WECC240/README.md):
243 buses, 316 lumped lines, nine series capacitors, 122 transformers, 141
loads, 103 synchronous machines with `Tgov1`, `GastPti` or `Hygov` governors
and `SexsPti` exciters, ten of them with an `Ieeest` stabilizer, and 37 plants
of `Regca`, `Reecb` and `Repca`.

## Development

- At zero speed deviation, each `Hygov` gate starts at
  $(P^\mathrm{ref}+P^\mathrm{aux}) S^\mathrm{sys}/(10^6 T^\mathrm{rate} R_\mathrm{perm})$,
  with `Trate` in MW and `va_base` in VA.
- Two of the loads are `VoltageSource` models without a source voltage, whose
  admittance has a complex pole pair.
- Switch `fault_switch` connects bus 4005 to bus 8109, which carries a fault
  reactor. Switch `discharge_switch` connects bus 8109 to the discharge
  resistor at bus 8110.

The [state](./WECC240.state.json) is the balanced 60 Hz operating point, and
has `fault_switch` open and `discharge_switch` closed. The case is used by the
[ThreePhaseFault](../../../examples/EMT/TransientSimulation/ThreePhaseFault/README.md)
and
[PlantReferenceStep](../../../examples/EMT/TransientSimulation/PlantReferenceStep/README.md)
examples.
