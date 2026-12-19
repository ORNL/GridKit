# ACTIVSg2000 Validation

## Bus fault and wind speed changes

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

## Generator outage

[`GeneratorOutage.solver.json`](GeneratorOutage.solver.json) opens transformer
`branch_7099_7095_1` at 1 s. This isolates the generator at bus 7099 without
tripping its turbine. Wind speeds stay at 10.0 and 10.5 m/s.

The PMUs at buses 1050 and 7310 supply the four local REPCE controllers.
The PMU at bus 7095 measures frequency on the grid side of the transformer.
The plot converts p.u. to Hz and compares the three measurements with the
inertia-weighted frequency of the 333 connected machines.

Run from the repository root.

```bash
cmake --build build --target DynamicSimulation
ctest --test-dir build -R '^ACTIVSg2000_generator_outage$' --output-on-failure
cd build/examples/PhasorDynamics/Validation/ACTIVSg2000
python3 plot_outage.py
```
