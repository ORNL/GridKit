# OptimalPowerFlow

| Examples | Purpose |
| --- | --- |
| [SteadyState](SteadyState/README.md) | Steady state of a PhasorDynamics case, written as a PhasorDynamics state file. |

## Running an Example

Build GridKit with Enzyme and Ipopt. For an installation under
`/path/to/install`:

```bash
cd /path/to/install/share/gridkit/examples/OptimalPowerFlow/SteadyState
/path/to/install/bin/SteadyState --case-file ACTIVSg500.case.json --state-file ACTIVSg500.state.json
```

`--solver-tolerance` sets the Ipopt tolerance, 1e-8 by default. With
`--reference-loading`, the example fails when the optimal loading differs from
it by more than `--tolerance`, relative, 1e-6 by default.
