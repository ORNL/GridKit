# ReintegratePV

Three-phase EMT case of a photovoltaic array, a 5 kHz boost stage and a 10 kHz
inverter with an LCL filter on a 480 V grid. The circuit follows Figure 2 of
[Marthi et al.](https://doi.org/10.1109/PESGM52009.2025.11225390), and the
equipment values follow Tables I and II of
[Choi et al.](https://www.osti.gov/servlets/purl/3009488)

- The [PvArray](../../../GridKit/Model/EMT/Component/Source/PvArray/README.md) curve and the control gains are
  estimated.
- [Mppt](../../../GridKit/Model/EMT/Component/Controller/Mppt/README.md) sets the power order of the boost stage.
- The pulse trains of both converters are resolved.

The [state](./ReintegratePV.state.json) has the array at 829 V, the DC link at
1200 V and a zero reactive power order. The case is used by the
[OperatingPoint](../../../examples/EMT/TransientSimulation/OperatingPoint/README.md) example.
