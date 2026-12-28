# MARSPittsburg

Three-phase EMT case of a six-arm modular multilevel converter (MMC) on a
reduced Pittsburg grid. Ratings and components follow
[ORNL/TM-2022/2572](https://info.ornl.gov/sites/publications/Files/Pub188750.pdf),
Tables 2, 5 and 6, and the grid follows its Figure 10.

- Each arm of the [Mmc](../../../GridKit/Model/EMT/Component/Converter/Mmc/README.md) has 111 photovoltaic,
  37 storage and 102 normal cells of 7.7 mF at 1.6 kV. Cells of the same type
  and arm share their states.
- Two assumed 50 km line sections and a 0.7 Ω source give a short-circuit
  ratio near 7.
- Switches `SW_ABC` and `SW_AB` connect bus 2, between the sections, to a
  three-phase and a phase A to phase B fault branch. Phases B and C of `SW_AB`
  are closed, and phase A applies the fault.
- The rail impedances, cell supplies, current limit and control gains are
  assumed.

The [state](./MARSPittsburg.state.json) is the balanced 60 Hz operating point at
223 kV, 100 MW and 16.5 Mvar on 400 MVA, with zero photovoltaic and storage
power. The case is used by the
[LineToLineFault](../../../examples/EMT/TransientSimulation/LineToLineFault/README.md) example.
