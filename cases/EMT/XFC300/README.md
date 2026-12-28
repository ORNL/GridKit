# XFC300

Three-phase EMT case of 300 fast chargers on the IEEE 9-bus network of the
[PSCAD project](https://www.pscad.com/knowledge-base/article/25), following
Figure 4 of [Debnath and Choi](https://doi.org/10.1109/TPWRS.2022.3212639). The
three loads are replaced by 20 distribution systems of
[XFC15](../XFC15/README.md).

| Bus | Charger | Distribution systems | Chargers |
| --- | --- | ---: | ---: |
| 5 | `ds1_xfc1A` | 8 | 120 |
| 6 | `ds9_xfc1A` | 6 | 90 |
| 8 | `ds15_xfc1A` | 6 | 90 |

- One charger per bus represents the identical chargers of that bus through
  $N_p$. Its trunk, feeders and transformers are the parallel equivalents.
- Each of the six lines is two lossless
  [LineDistributed](../../../GridKit/Model/EMT/Component/Line/LineDistributed/README.md) sections with a quarter
  of the resistance at each end and half at the midpoint. Travel times are 246
  to 662 µs.
- Switch `SW_AB` connects bus 8 to a phase A to phase B fault branch.

The [state](./XFC300.Bergeron.state.json) is the balanced 60 Hz operating point
with each charger at 1 MW. The case is used by the
[ChargingPowerStep](../../../examples/EMT/TransientSimulation/ChargingPowerStep/README.md) example.
