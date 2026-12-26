# IEEE39 Stabilizer Tuning

This example tunes the 50 settings of the ten stabilizers in the reusable
[IEEE39 case](../../../../cases/PhasorDynamics/IEEE39/README.md) for 0.15 s
faults at buses 16, 21 and 29:

```bash
StabilizerTuning bus16.solver.json bus21.solver.json bus29.solver.json --output-file IEEE39.tuned.case.json
```

Ipopt converges in 12 iterations. The objective of the three faults falls to
68.7 % of that of the case. The tuning also helps faults it did not include:

| Fault | Included | Tuned objective [% of the case] |
| --- | --- | --- |
| Bus 16 | Yes | 62.0 |
| Bus 21 | Yes | 65.2 |
| Bus 29 | Yes | 77.7 |
| Bus 4 | No | 91.2 |
| Bus 26 | No | 75.6 |

The later swings decay sooner. The first swing hardly changes.

![Generator speed deviation](figures/IEEE39.omega.png)

The test tunes for the fault at bus 16 only, with a loose tolerance.
