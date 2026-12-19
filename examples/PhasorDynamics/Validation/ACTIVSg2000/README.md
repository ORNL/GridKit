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

The simulations run without a reference comparison. The following figures and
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

![Generator outage](figures/GeneratorOutage/ACTIVSg2000.outage.png)

The comparison run disconnects the four REPCE `freq` inputs, holding
each at its initial value of 1 p.u.

![Wind frequency response](figures/GeneratorOutage/ACTIVSg2000.feedback.png)

## Wind ramp

[`WindRamp.solver.json`](WindRamp.solver.json) drives the two Aerodynamics
groups with synthetic wind speeds from [`wind_ramp.csv`](wind_ramp.csv).
The speeds fall from 10.0 and 10.5 m/s to 5.0 and 5.5 m/s over 480 s
and stay constant for 120 s. All 334 synchronous machines remain connected.
Primary governor response leaves a small frequency offset.

The smoothed REPCE deadband allows a small response inside ±0.036 Hz.
At low wind, the WTGPTB pitch state reaches about −0.054°.
Aerodynamics uses zero pitch for negative inputs.

![Wind ramp and frequency](figures/WindRamp/ACTIVSg2000.wind.png)

The power balance uses additional monitors for machine and load `p`
and branch `p1` and `p2` at 5 s intervals.

![Active power balance](figures/WindRamp/ACTIVSg2000.balance.png)

## Reproduce the outage and wind ramp

Run from the repository root to regenerate the first figure of each study
in `figures/GeneratorOutage/` and `figures/WindRamp/`.

```bash
example=examples/PhasorDynamics/Validation/ACTIVSg2000
src="$PWD/$example"
cmake --build build --target DynamicSimulation
ctest --test-dir build -R '^ACTIVSg2000_(generator_outage|wind_ramp)$' --output-on-failure
cd "build/$example"
python3 "$src/plot_outage.py"
python3 "$src/plot_wind.py"
```
