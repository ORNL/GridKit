# IEEE 9-bus network with 300 fast chargers

The three loads of [IEEE9](../IEEE9/README.md) are replaced with 20 copies
of [XFC15](../XFC15/README.md). Matching [Debnath and Choi, Fig. 4](https://doi.org/10.1109/TPWRS.2022.3212639)
to the PSCAD bus diagram gives the following allocation.

| Bus | Distribution systems | Stations | Chargers |
| --- | --- | ---: | ---: |
| 5 | `ds1`–`ds8` | 40 | 120 |
| 6 | `ds9`–`ds14` | 30 | 90 |
| 8 | `ds15`–`ds20` | 30 | 90 |

The source EMFs stay at the IEEE9 settings. Each charger initially
draws 1 MW at unity power factor. Signals use 100 MVA. The common
carrier alignment balances each DC link at initialization.

## Parallel feeders

The [full case](XFC300.case.json) has 300 sets of converter and controller
states. The [grouped case](XFC300.Grouped.case.json) retains one switched
charger per transmission load bus. This reduction requires identical
parameters, states, PWM phases and orders within each group.

For $m$ identical distribution systems on a bus, the trunk represents
$m$ parallel branches and the station feeder represents $5m$. Divide
series impedances by the number of copies and multiply shunt admittances,
transformer MVA and core losses by that number. The bridge injects its
own grid current and a constant `VectorFit` injects $(15m-1)$ copies
into the station bus. The DC circuit and controls retain individual
ratings. Divide trunk current and power by $m$ to recover one feeder.

## Transmission lines

The [Bergeron case](XFC300.Bergeron.case.json) uses the same grouping.
For each of the six lines take the total positive-sequence $R,L,C$
from the [public project](https://www.pscad.com/knowledge-base/article/25).
Two lossless [LineDistributed](../../../GridKit/Model/EMT/Component/Line/LineDistributed/README.md)
sections use $Y_c=\sqrt{C/L}$ and a pure delay $\sqrt{LC}/2$ each.
[LineLumped](../../../GridKit/Model/EMT/Component/Line/LineLumped/README.md)
places $R/4$ at each end and $R/2$ at the midpoint. Total travel times
range from 246 to 662 µs. The balanced 60 Hz network solve initializes
each reflected current as $Y_c v+i$ with $i$ positive into the section.
Distribution lines retain π sections.

The [fault case](XFC300.Fault.case.json) keeps the shortest line,
7–8, as a π section. Its terminal capacitance allows the fault-bus
voltage to evolve continuously. The other five lines use the same
Bergeron model. Recalculate the balanced initial state after changing
the line representation.

The [examples](../../../examples/EMT/Validation/XFC300/README.md) assume the feeder
impedances, gains, six networks receiving a power change and fault location.
The A–B fault draws equal and opposite currents through 1 Ω at bus 8.
Only contact A closes. Contact B is already connected. The fault remains
applied through the end of the study. The line data omit sequence coupling.
