# XFC15

Three-phase EMT case of fifteen 1 MW fast chargers on five 34.5 kV feeders behind
a 230/34.5 kV transformer, following Figures 1 to 3 of
[Debnath and Choi](https://doi.org/10.1109/TPWRS.2022.3212639). Each feeder
supplies three chargers through a 34.5 kV/480 V transformer.

- Each charger has an 8 kHz [Bridge](../../../GridKit/Model/EMT/Component/Converter/Bridge/README.md) with an LCL
  filter, a 1200 V link, a 3.6 kHz [DcDc](../../../GridKit/Model/EMT/Component/Converter/DcDc/README.md) stage and
  a 500 V [Battery](../../../GridKit/Model/EMT/Component/Source/Battery/README.md). The pulse trains are resolved.
- The 2 km trunk and the 3 km feeders are uncoupled lumped sections.
- The line, transformer and control parameters and the switching frequencies are
  estimated.

The [state](./XFC15.state.json) charges each battery at 1840 A. Charging power is
negative, on the 15 MVA system base. The case is used by the
[ChargingPowerStep](../../../examples/EMT/TransientSimulation/ChargingPowerStep/README.md) example.
