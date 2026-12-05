# OnePipeFast Validation

This study uses the single-pipe fast transient case of
[Gyrya and Zlotnik](https://doi.org/10.1016/j.apm.2018.07.051), as distributed
with [GasTranSim](https://github.com/kaarthiksundar/GasTranSim.jl).

A 20 km pipe carries ideal gas from a 6.5 MPa supply at bus 1. The withdrawal
at bus 2 steps from 0 to 787.63 kg/s at 600 s and down to 78.76 kg/s at 1800 s.
GasTranSim ramps each step over the preceding second.

The monitored variables are compared against
`reference/OnePipeFast.ref.csv`, generated from the
[GasTranSim case](../GasTranSim/OnePipeFast) on the same 53 segments with a 1 s
time step.

![Monitored variables](figures/OnePipeFast.png)
