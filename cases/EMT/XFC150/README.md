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
third, estimated from Figure 15. See the [PSCAD comparisons](../../../examples/EMT/Validation/XFC150/README.md).

The [grouped](XFC150.Grouped.case.json) and [Bergeron](XFC150.Bergeron.case.json)
cases resolve the carriers at $\mu/f_c=25$. They use one representative
switched charger per feeder with the [parallel scaling](../XFC300/README.md#parallel-feeders)
for $m=1$. The first retains the transmission π sections. The second
uses [two propagation sections](../XFC300/README.md#transmission-lines)
on each line incident on the monitored bus, 80–97 and 97–96. The other
170 transmission lines retain π sections. Both cases use the
[IEEE 118 project](https://www.pscad.com/knowledge-base/article/29)
coefficients. Each network has its own balanced AC solution.
