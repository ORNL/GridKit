# SteadyState

Steady state of a PhasorDynamics case, solved by Ipopt with exact sparse
derivatives from the flat start, and written as a PhasorDynamics state file.
The machines and converters share the demand in proportion to their ratings.

```bash
SteadyState --case-file ACTIVSg500.case.json --state-file ACTIVSg500.state.json --output-state-file ACTIVSg500.steady.state.json
```

`--state-file` gives the demand, which is the current of each ZIP load at the
voltage of its bus, and the tap, phase shift, and service status of each
device. Every other value of it is ignored. `--output-state-file` receives the
same state with the solved bus voltages and the currents of the machines,
converters, and loads.

| Option | Default | Purpose |
| --- | --- | --- |
| `--demand` | 1 | Factor on the demand of every ZIP load |
| `--voltage-min`, `--voltage-max` | 0.9, 1.1 | Limits of every bus voltage magnitude |
| `--max-iterations` | 500 | Ipopt iterations after which the solve fails |
| `--solver-tolerance` | 1e-8 | Ipopt convergence tolerance |
| `--reference-loading`, `--tolerance` | none, 1e-6 | Optimal loading to check, and the relative tolerance of the check |

A case with a `BusInfinite`, a signal-voltage bus, or a signal source has no
steady-state model yet and is rejected. A stabilizer is skipped.

## Operating Points

Three operating points of each case in `cases/PhasorDynamics/` that the models
cover. A simulation from each one stays at rest: over 10 s without events no
monitored value moves by more than the deviation shown, and PhasorDynamics
reports no limit adjusted at initialization.

| Case | Operating points | Optimal loading | Largest deviation |
| --- | --- | --- | --- |
| ThreeBusGenrou | demand 0.8, 1.0, 1.2 | 0.261869, 0.415073, 0.606823 | 4e-15 |
| TwoBusGensal | demand 0.6, 0.8, 1.0 | 0.298256, 0.531258, 0.832169 | 8e-14 |
| TwoArea | lowest voltage 0.88, 0.90, 0.92 | 24.430577, 25.553677, 26.702015 | 4e-14 |
| IEEE39 | demand 0.4, 0.45, 0.5 | 15.971233, 19.559570, 23.732870 | 2e-13 |
| Hawaii | demand 0.8, 1.0, 1.2 | 4.728155, 7.424810, 10.752551 | 2e-16 |
| WECC240 | demand 0.8, 1.0, 1.2 | 412.670071, 634.724869, 913.804664 | 6e-13 |
| ACTIVSg200 | demand 0.8, 1.0, 1.2 | 6.420861, 10.222365, 15.084472 | 5e-15 |
| ACTIVSg500 | demand 0.8, 1.0, 1.2 | 12.761725, 19.707103, 28.338992 | 3e-15 |
| ACTIVSg2000 | demand 0.8, 1.0, 1.2 | 239.448061, 360.318488, 520.862723 | 4e-16 |
| ACTIVSg10k | demand 0.8, 1.0, 1.2 | 568.595614, 863.565833, 1424.737097 | 1e-15 |
| ACTIVSg25k | demand 0.8, 1.0, 1.1 | 1027.335228, 1595.107428, 2038.042935 | 2e-15 |

TwoArea has only impedance loads, whose demand follows the voltage, so its
operating points differ in the lowest voltage. IEEE39, TwoBusGensal, and
ACTIVSg25k have no steady state at a higher demand than shown under the
placeholder current limit of the machines.
