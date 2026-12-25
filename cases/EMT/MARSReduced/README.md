# MARSReduced

Three-phase EMT case of a modular multilevel converter (MMC) with fixed cell
voltages between a 220 kV grid and a ±200 kV link. Ratings and components follow
[ORNL/TM-2022/2572](https://info.ornl.gov/sites/publications/Files/Pub188750.pdf),
Tables 2, 5 and 6 and Figures 5 and 6.

- [MmcAverage](../../../GridKit/Model/EMT/Component/Converter/MmcAverage/README.md) inserts the cells of each arm
  equally, which leaves three AC current states with an inductance of 55 mH.
- The 0.7 Ω AC source and the 1 Ω of each DC rail are assumed.

The [state](./MARSReduced.state.json) is the balanced 60 Hz operating point,
which exports 100 MW at zero reactive power. The case is used by the
[OperatingPoint](../../../examples/EMT/TransientSimulation/OperatingPoint/README.md) example.
