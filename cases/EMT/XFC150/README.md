# Fast charging on IEEE 118

[Debnath and Choi](https://doi.org/10.1109/TPWRS.2022.3212639) specify
ten distribution grids with five three-charger stations each. The paper
leaves the replacement buses and affected orders unspecified. This case
replaces the ten [IEEE118](../IEEE118/README.md) loads nearest 15 MW,
breaking ties by bus number. Distribution systems 1–10 connect to buses
97, 14, 21, 44, 50, 51, 43, 52, 57 and 58 in that order.

Each feeder follows [XFC15](../XFC15/README.md) with a 138/34.5 kV
transformer. The AC solution includes all 150 chargers at 1 MW each
and the feeder losses. The common phasor angle is advanced by 90° to
use a negative-going sine reference. The system base is 100 MVA.

The 8 kHz bridge and 3.6 kHz DC–DC PWM use `mu = 240` to suppress
carrier ripple. Each converter and control retains its own states.
At 0.1 s the 15 battery power orders on feeder 1 decrease by one
third, estimated from the change in [Figure 15](../../../examples/EMT/XFC150/README.md).
