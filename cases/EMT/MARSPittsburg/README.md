# MARS Pittsburg AC faults

This case uses the two π sections and midpoint fault of Figure 10 in
*Multi-Port Autonomous Reconfigurable Solar Power Plant* (ORNL/TM-2022/2572).
It starts at 223 kV and 100 MW on the 220 kV system. A fixed 60 Hz source
and a grid-following `Regca` with `Reecb` represent the grid and plant.
The model omits WECC frequency dynamics, the MMC, the DC system and VSG
support.

The assumed grid has two 50 km sections and a 0.7 Ω source. Total series
impedance targets a short-circuit ratio of 7 on 400 MVA. The controller
limits current to 1.16 pu on 100 MVA. Parallel RL fault impedances were
chosen to approximate the voltage dips without VSG support in Figures 16
and 17. The A–B branch uses `VectorFit` to draw equal and opposite currents
from phases A and B. Only the A contact switches.

The [examples](../../../examples/EMT/MARSPittsburg) use the 10 µs step
shown in Figure 10. The three-phase fault starts at 3.5 s and the A–B
fault at 8 s. Each affected contact opens at its first current zero after
the 250 ms fault command. The references check terminal RMS voltage from
a three-phase phasor solution including the PMU's half-cycle filter.
During the A–B fault the model supplies about 100 MW versus about 93 MW
in Figure 17.
