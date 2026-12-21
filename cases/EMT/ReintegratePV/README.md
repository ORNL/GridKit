# Grid-connected PV inverter

The circuit follows [Marthi et al., Fig. 2](https://doi.org/10.1109/PESGM52009.2025.11225390).
The paper gives the topology and waveforms. The five array points,
component values, switching frequencies and control gains are estimates.

The [array](../../../GridKit/Model/EMT/Component/Source/PvArray/README.md)
starts at 750 V with 10 mF and 1 kΩ in parallel. A 10 kHz `DcDc` boost leg
feeds two 20 mF link capacitors and a 1 kΩ bleeder. The 5 kHz `Bridge`
uses an LCL filter with series capacitor damping. `DcLinkControl` and
`CurrentControl` regulate the link to 1,200 V and reactive power to zero
on a 480 V, 60 Hz grid.

The [initial state](ReintegratePV.state.json) supplies 948 kW to the grid.
The PWM alignment balances the instantaneous link currents. Phase A starts
at a rising inverter-current zero, consistent with Figure 3c. Irradiance
and upper-switch duty stay at 1 p.u. and 0.62175 throughout the
[three-second run](../../../examples/EMT/ReintegratePV/README.md).
