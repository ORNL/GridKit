# ACTIVSg2000 Validation

The [ACTIVSg2000 case](../../../../cases/PhasorDynamics/ACTIVSg2000/README.md)
reads wind speeds in m/s from `wind.csv`. The fault at bus 7346 clears
at 1.15 s. Wind changes start at 2 s.

To replay measurements, change `file_name` and the column names in
`ACTIVSg2000.solver.json`. Supply `t` in seconds over [0, 10]. The first
sample must match the state file (10.0 and 10.5 m/s, respectively).

```json
"inputs": [
    {
        "file_name": "wind.csv",
        "method": "pchip",
        "signal_map": {"west_wind_ms": 1363, "east_wind_ms": 1364}
    }
]
```

The simulation runs without a reference comparison. The figures and
reference file describe the original case.

![Generator speed deviation](figures/ACTIVSg2000.omega.png)
![Generator real power](figures/ACTIVSg2000.p.png)
![Generator reactive power](figures/ACTIVSg2000.q.png)
![Bus voltage magnitude](figures/ACTIVSg2000.vmag.png)
