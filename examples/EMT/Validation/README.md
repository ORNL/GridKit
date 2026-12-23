# EMT validation

These studies compare adaptive GridKit simulations with PSCAD 5.1 runs of
the same reconstructed circuits. The [case descriptions](../../../cases/EMT)
identify estimated parameters and model reductions. The PSCAD projects
share those assumptions, so agreement cannot establish the accuracy of the
original studies.

| Example | Comparison |
| --- | --- |
| [ReintegrateRLC](ReintegrateRLC/README.md) | Battery energization at three EMTDC steps, with an analytical check |
| [ReintegratePV](ReintegratePV/README.md) | PV array, boost converter and inverter |
| [IEEE9](IEEE9/README.md) | Three sources and six transmission lines |
| [IEEE118](IEEE118/README.md) | Ten sources and 32 branches |
| [XFC15](XFC15/README.md) | Individual chargers under power and voltage steps |
| [XFC150](XFC150/README.md) | Power step on IEEE 118 with π and Bergeron lines |
| [XFC300](XFC300/README.md) | Individual and grouped chargers, power step and A–B fault |
| [MARSReduced](MARSReduced/README.md) | Fixed cell voltages with and without winding losses |
| [MARSPittsburg](MARSPittsburg/README.md) | Dynamic cells, switched supplies and faults with and without VSG support |

## Run and plot

From the repository root, use an Enzyme build for all examples except
ReintegrateRLC, which can also run without Enzyme. Plotting requires
Python, NumPy and Matplotlib.

```bash
cmake --preset enzyme
cmake --build build --target TransientSimulation -j 10
example=examples/EMT/Validation/XFC15
solver=XFC15.PowerStep.solver.json
exe="$PWD/build/application/EMT/TransientSimulation"
(cd "build/$example" && "$exe" "$solver")
python3 examples/EMT/Validation/plot.py "build/$example/$solver" --dir "$example/figures"
```

Run the registered checks with
`ctest --test-dir build/examples/EMT/Validation --output-on-failure`.
The solver's `reference_file` selects the numerical check where one is
defined. The plots always compare against PSCAD.

## References

Each `reference/` contains the PSCAD projects and selected results in SI
units. Open a project with the PSCAD master library. To refresh the CSVs,
export the GridParse channel recordings as `<runs>/<project>/<project>.csv`
with time `t` in seconds and the original channel names. Run
`python3 examples/EMT/Validation/reference.py <runs>` and reconfigure
CMake to copy the CSVs into the build tree.

GridKit uses adaptive IDA at `rel_tol = 1e-3`. Its monitor interval sets the
output spacing. PSCAD energizes the network from a cold start while GridKit
uses the supplied initial state. The comparisons retain simulation time and
use the first GridKit sample at repeated event times. Averages use the same
samples in both runs and appear at the midpoint of each interval.

Blue shows GridKit, orange shows PSCAD and green shows GridKit minus PSCAD.
Both panels have the same vertical span. The circle marks the largest
absolute difference. The relative RMSE and peak error use the PSCAD RMS
and maximum absolute value, respectively. A dotted line marks a step and
shading marks a fault command.

## CPU time

Each entry is a single run in seconds. GridKit reports integration and
monitor output after initialization (`Complete in`). EMTDC reports
`Total CPU Time` for the corresponding project. The timers, initial
conditions and model sizes differ. Some GridKit runs ran concurrently.
These measurements do not establish solver speedups.

| Study | Simulated (s) | GridKit (s) | EMTDC (s) |
| --- | ---: | ---: | ---: |
| RLC, 100 µs | 0.51 | 0.00407 | 0.062 |
| RLC, 1 ms | 0.51 | 0.000671 | 0.031 |
| RLC, 10 ms | 0.51 | 0.000312 | 0.015 |
| PV inverter | 3 | 8.13 | 66.42 |
| IEEE 9 | 0.25 | 0.096 | 0.688 |
| IEEE 118 | 0.15 | 0.073 | 1.73 |
| XFC15, steady | 0.2 | 8.54 | 9.14 |
| XFC15, power step | 0.4 | 14.53 | 32.27 |
| XFC15, voltage step | 0.4 | 18.28 | 22.48 |
| XFC150, individual continuous duty, π | 0.2 | 1.27 | 518.69 |
| XFC150, grouped switching, π | 0.2 | 21.06 | 518.69 |
| XFC150, grouped switching, local Bergeron | 0.2 | 49.44 | 168.64 |
| XFC300, individual, π | 1/60 | 24.79 | 73.47 |
| XFC300, grouped, π | 1/60 | 0.187 | 73.47 |
| XFC300, steady | 0.25 | 8.93 | 314.80 |
| XFC300, power step | 0.4 | 18.94 | 475.74 |
| XFC300, A–B fault | 0.24 | 14.20 | 274.74 |
| MARS, fixed cells | 3 | 0.110 | 1.22 |
| MARS, fixed cells with losses | 3 | 0.106 | 2.30 |
| Pittsburg, individual cells | 0.5 | 5.07 | 1.16 |
| Pittsburg, grouped switching | 0.035 | 3.27 | 0.250 |
| Pittsburg, three-phase fault | 5 | 1.04 | 6.73 |
| Pittsburg, three-phase fault with VSG | 5 | 1.05 | 6.39 |
| Pittsburg, A–B fault | 10 | 1.56 | 18.33 |
| Pittsburg, A–B fault with VSG | 10 | 1.50 | 18.41 |

The two XFC150 π studies share one EMTDC run, as do the two XFC300
first-cycle studies. PSCAD models each charger individually in all cases.
