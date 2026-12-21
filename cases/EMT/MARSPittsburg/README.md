# MARS Pittsburg AC faults

This case uses the two π sections and midpoint fault of Figure 10 in
*Multi-Port Autonomous Reconfigurable Solar Power Plant* (ORNL/TM-2022/2572).
The plant starts at 223 kV, 100 MW and 16.5 Mvar. The reactive power
order estimates the pre-fault levels in Figures 16c and 17c. A 60 Hz
source supplies the grid.
`Reecb` supplies current orders to the two-level bridge. The model omits
the MMC submodules, PV controls, WECC frequency dynamics and VSG support.

Table 5 supplies the grid impedance (0.83333 Ω, 40 mH) and the arm values
(0.1 Ω, 30 mH) used here on the converter side. The 1 µF shunt with 40 Ω
series damping, 4.5 kHz carrier and current gains are assumed. The rails
start at ±200 kV with 100 µF each.

One [DcDc](../../../GridKit/Model/EMT/Component/Converter/DcDc/README.md)
leg supplies the link at the 10 kHz frequency in Table 5. For this
aggregate approximation, scaling 2.5 mH by $250/6$ and 1 mF by $6/250$
gives 104.17 mH and 24 µF. The six arms and 250 positions per arm motivate
the scaling. The duty of 0.60, winding resistance of 2.5 Ω and floating
243.57 kV source behind 6 Ω are assumed. The source uses the
[same Norton circuit as XFC15](../XFC15/README.md).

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
phasor solution including the PMU's half-cycle filter.
