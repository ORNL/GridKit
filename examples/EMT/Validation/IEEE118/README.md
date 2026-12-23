# IEEE 118-bus network

The [network](../../../../cases/EMT/IEEE118/README.md) uses π sections
in [GridKit](IEEE118.solver.json) and Bergeron lines in
[PSCAD](reference/IEEE118.pscx). EMTDC steps at 10 µs. The runs cover
0.15 s and the [source 65 trace](figures/IEEE118.gen65.png) uses 50 µs samples.

The [terminal powers](reference/IEEE118.power.ref.csv) use the last six
60 Hz cycles. Source values are mean meter readings. Branch labels give
the bus order in the case. Power enters the branch at the first bus and
includes the local shunt. Both calculations use phase A fundamentals.

| Terminals | Active power | Reactive power |
| --- | --- | --- |
| Sources | [MW](figures/IEEE118.Sources.p.png) | [Mvar](figures/IEEE118.Sources.q.png) |
| Branches | [MW](figures/IEEE118.Branches.p.png) | [Mvar](figures/IEEE118.Branches.q.png) |

Source 65 has the largest differences among the ten monitored sources,
9.34 MW and 8.53 Mvar. Its oscillation persists into the averaging window.
The 32 monitored branches include winding 1 of transformer 17–30.

![Source 65 active power](figures/IEEE118.gen65.png)
