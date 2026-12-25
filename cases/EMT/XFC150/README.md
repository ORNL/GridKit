# XFC150

Three-phase EMT case of 150 fast chargers on the IEEE 118-bus network of the
[PSCAD project](https://www.pscad.com/knowledge-base/article/29), following
[Debnath and Choi](https://doi.org/10.1109/TPWRS.2022.3212639).

- Ten loads near 15 MW are replaced by distribution systems at buses 97, 14, 21,
  44, 50, 51, 43, 52, 57 and 58. Their locations are estimated.
- Each distribution system follows [XFC15](../XFC15/README.md) behind a
  138/34.5 kV transformer. One charger with $N_p=15$ represents its fifteen
  identical chargers.
- Lines 80–97 and 97–96 are each two lossless
  [LineDistributed](../../../GridKit/Model/EMT/Component/Line/LineDistributed/README.md) sections with a quarter
  of the resistance at each end and half at the midpoint. The other lines are
  lumped.

The [state](./XFC150.Bergeron.state.json) is the balanced 60 Hz operating point
with each charger at 1 MW. The case is used by the
[ChargingPowerStep](../../../examples/EMT/TransientSimulation/ChargingPowerStep/README.md) example.
