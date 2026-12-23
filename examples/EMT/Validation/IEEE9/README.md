# IEEE 9-bus network

The [network](../../../../cases/EMT/IEEE9/README.md) uses π sections
in [GridKit](IEEE9.solver.json) and Bergeron lines in
[PSCAD](reference/IEEE9.pscx). EMTDC steps at 10 µs. The runs cover
0.25 s and the [source 1 trace](figures/IEEE9.gen1.png) uses 50 µs samples.

The [terminal powers](reference/IEEE9.power.ref.csv) use the last six
60 Hz cycles. Source values are mean meter readings. Branch labels give
the bus order in the case. Power enters the branch at the first bus and
includes the local shunt. Both calculations use phase A fundamentals.

| Terminals | Active power | Reactive power |
| --- | --- | --- |
| Sources | [MW](figures/IEEE9.Sources.p.png) | [Mvar](figures/IEEE9.Sources.q.png) |
| Branches | [MW](figures/IEEE9.Branches.p.png) | [Mvar](figures/IEEE9.Branches.q.png) |

Across the three sources the largest differences are 0.214 MW and
0.244 Mvar. All six line active powers agree within 0.09 MW.

![Source 1 active power](figures/IEEE9.gen1.png)
