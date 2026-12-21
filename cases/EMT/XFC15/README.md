# Fifteen fast chargers

Figures 2 and 3 of [Debnath and Choi](https://doi.org/10.1109/TPWRS.2022.3212639)
show five feeders behind a 230/34.5 kV transformer. Each station supplies
three chargers through a 34.5 kV/480 V transformer. Each `Regca` draws 1 MW
at the initial 480 V operating point. The model omits switching, the LCL
filter, DC link, battery and upstream transmission network.

The 60 Hz grid, controls and impedances are assumed. A 2 km trunk and five
3 km feeders each use one uncoupled π section with 0.2 Ω/km, 1 mH/km and
10 nF/km per phase. Transformer ratings are 20 MVA and 4 MVA. The source
voltage accounts for losses and voltage drop at full load.

The [examples](../../../examples/EMT/XFC15) use 1 µs steps. Event sizes
are estimates from the plots. Charger power is negative for consumption,
and power at the point of connection (POC) is positive into the feeders.

| Example | Event | Paper |
| --- | --- | --- |
| PowerStep | Halve all 15 active-current orders at 0.2 s | Fig. 9 |
| VoltageStep | Switch a 4 Ω per-phase shunt onto the 1 Ω source at 0.2 s for a 20% voltage drop | Fig. 10 |
| POCStep | Halve orders A and B at each station at 0.1 s to approximate the 15 to 10 MW step in one distribution grid | Fig. 15 |

The references use balanced 60 Hz phasor solutions before and after each
event. They check active power at the POC and charger 1A after settling.
The paper's PSCAD waveforms and IEEE 9- and 118-bus networks are excluded.
