# RE-INTEGRATE RLC circuit

Figure 4 of [Marthi et al.](https://doi.org/10.1109/PESGM52009.2025.11225390)
connects a 5 V battery with 1 mΩ internal resistance to two parallel branches.
The three parallel capacitors sum to 12 mF. Moving the capacitors to the
grounded end of each series branch makes the voltages at buses 1 and 2
equal to $v_{0-1}$ and $v_{5-4}$. The currents in `L21` and `L43` follow the
arrows in the figure. The unit-length `LineLumped` elements use total R and L.

The [examples](../../../examples/EMT/Validation/ReintegrateRLC) close `S1` at 10 ms
from an unenergized state. Subtract 10 ms from monitor time to compare the
next 0.5 s with Figure 5. Adaptive IDA samples the
solution every 100 µs, 1 ms or 10 ms. The analytical checks use the matrix
exponential of the linear circuit after closing for both capacitor voltages
and all four inductor currents. Battery current is the sum of the three
`L43` currents minus the `L21` current.
