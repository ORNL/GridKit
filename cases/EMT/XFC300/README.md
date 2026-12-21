# IEEE 9-bus network with 300 fast chargers

The three loads of [IEEE9](../IEEE9/README.md) are replaced with 20 copies
of [XFC15](../XFC15/README.md). Matching [Debnath and Choi, Fig. 4](https://doi.org/10.1109/TPWRS.2022.3212639)
to the PSCAD bus diagram gives the following allocation.

| Bus | Distribution systems | Stations | Chargers |
| --- | --- | ---: | ---: |
| 5 | `ds1`–`ds8` | 40 | 120 |
| 6 | `ds9`–`ds14` | 30 | 90 |
| 8 | `ds15`–`ds20` | 30 | 90 |

Each charger has its own converters, controls, PMU and battery. All
per-unit signals and controller gains use 100 MVA. The source EMFs stay
at the IEEE9 settings. Solving the network with each charger drawing
1 MW at unity power factor gives 493.8, 497.0 and 492.9 V RMS at the
stations supplied from buses 5, 6 and 8. PWM alignment balances each
link at initialization.

The [examples](../../../examples/EMT/XFC300/README.md) use single π
sections throughout. The paper uses Bergeron transmission lines. The
feeder impedances, controller gains, choice of six switched networks
and fault location and impedance are assumptions. The A–B fault draws
equal and opposite currents through 1 Ω at bus 8. Only the A contact
closes, with the B contact already connected. The fault remains applied
through the end of the study.
