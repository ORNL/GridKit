# Fifteen fast chargers

Figures 2 and 3 of [Debnath and Choi](https://doi.org/10.1109/TPWRS.2022.3212639)
show five feeders behind a 230/34.5 kV transformer. Each station supplies
three chargers through a 34.5 kV/480 V transformer. Each 1 MW rectifier uses a
[Bridge](../../../GridKit/Model/EMT/Component/Converter/Bridge/README.md)
with a damped LCL filter, a dq current loop and 5 kHz PWM
($\mu=125{,}000$ s⁻¹). Each rail starts at ±600 V with 20 mF to ground.

A [DcDc](../../../GridKit/Model/EMT/Component/Converter/DcDc/README.md)
leg connects each link to a floating battery as in Figure 1. The assumed
10 kHz leg uses 300 µH and 3 mΩ. It starts at duty 0.43 and −1,900 A.
[DcPowerControl](../../../GridKit/Model/EMT/Component/Controller/README.md#dcpowercontrol)
regulates battery terminal power through the duty ratio. At 510.3 V the
initial order is −969.57 kW, or −0.064638 p.u. on the 15 MVA system base.
Negative current charges the battery.

Each [DcLinkControl](../../../GridKit/Model/EMT/Component/Controller/README.md#dclinkcontrol)
regulates the link to 1,200 V and grid reactive power to zero through the
dq current loop. Its PMU measures that charger's grid-side current and
station voltage. The current limit is 0.1 p.u. on the system base.

The battery is a 491.3 V source behind 10 mΩ with 10 mF across its
terminals. The two `VectorFit` injections form the Norton source.
`LineLumped` implements the parallel RC impedance $R/(1+sRC)$.
PWM alignment balances the two converters' instantaneous link currents
at initialization.

The 60 Hz grid, controller gains, filters and impedances are assumed. A 2 km
trunk and five 3 km feeders each use one uncoupled π section with
0.2 Ω/km, 1 mH/km and 10 nF/km per phase. Transformer ratings are 20 MVA
and 4 MVA. The source voltage includes the full-load drop.

The [examples](../../../examples/EMT/XFC15) use adaptive IDA. Event sizes
are estimates from the plots. Charger power is negative for consumption,
and power at the point of connection (POC) is positive into the feeders.

| Example | Event | Paper |
| --- | --- | --- |
| PowerStep | Halve all 15 DC power orders at 0.2 s | Fig. 9 |
| VoltageStep | Switch a 4 Ω per-phase shunt onto the 1 Ω source at 0.2 s for a 20% voltage drop | Fig. 10 |
| POCStep | Halve the DC power orders of chargers A and B at each station at 0.1 s to approximate the 15 to 10 MW step | Fig. 15 |

The voltage-loop gains were estimated from Figures 9 and 10. The DC link
is still recovering at 0.4 s. The reference files sample separate adaptive
GridKit runs at `rel_tol = 1e-5` before and during each transient. They
check numerical agreement for this feeder model. The paper's PSCAD traces
and IEEE 9- and 118-bus networks are excluded.
