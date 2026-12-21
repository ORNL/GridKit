# MARS Pittsburg AC faults

This case uses the two π sections and midpoint fault of Figure 10 in
*Multi-Port Autonomous Reconfigurable Solar Power Plant* (ORNL/TM-2022/2572).
It starts at 223 kV and 100 MW on the 220 kV system. A 60 Hz source supplies the grid.
A `Reecb` controller drives the inner current loop of a two-level PWM bridge
through its active and reactive current orders. The model omits the MMC
submodules, PV and storage converters, WECC frequency dynamics and VSG support.

Table 5 supplies the grid impedance (0.83333 Ω, 40 mH) and the arm values
(0.1 Ω, 30 mH) used here on the converter side. The 1 µF shunt with 40 Ω
series damping, 4.5 kHz carrier ($\mu=112{,}500$ s⁻¹), inner gains and
split DC source are assumptions. The rails start at ±200 kV with 100 µF
and 5 Ω source resistance per rail.

The assumed grid has two 50 km sections and a 0.7 Ω source. Total series
impedance targets a short-circuit ratio of 7 on 400 MVA. The controller
limits current to 1.16 pu on 100 MVA. Parallel RL fault impedances were
chosen to approximate the voltage dips without VSG support in Figures 16
and 17. The A–B branch uses `VectorFit` to draw equal and opposite currents
from phases A and B. Only the A contact switches.

The [examples](../../../examples/EMT/MARSPittsburg) use adaptive IDA.
The three-phase fault starts at 3.5 s and the A–B fault at 8 s. Each
affected contact opens at its first current zero after the 250 ms fault
command. The references check terminal RMS voltage against a three-phase
phasor solution including the PMU's half-cycle filter. Late in the A–B
fault the plant supplies about 99 MW versus about 93 MW in Figure 17.
