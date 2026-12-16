# OnePipeFast Validation

This study uses the reusable
[OnePipeFast case](../../../../cases/Gas/Toy/README.md), the single-pipe fast
transient of [Gyrya and Zlotnik](https://doi.org/10.1016/j.apm.2018.07.051) as
distributed with [GasTranSim](https://github.com/kaarthiksundar/GasTranSim.jl).

A 20 km pipe carries ideal gas from a 6.5 MPa reservoir at node 1. The
withdrawal at node 2 steps from 0 to 787.63 kg/s at 600 s and down to
78.76 kg/s at 1800 s. GasTranSim ramps each step over the preceding second.

The monitored variables are compared against `reference/OnePipeFast.ref.csv`,
generated from the [GasTranSim case](../GasTranSim/OnePipeFast) on the same 53
segments with a 1 s time step.

![GridKit and GasTranSim pressure and flow](figures/OnePipeFast.png)
