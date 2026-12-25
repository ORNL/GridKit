# Initialization

`Initialization` writes the complete initial state of a PhasorDynamics case from
its slack voltage and load power. It fixes the supplied voltages and signal
inputs of the
[steady-state model](../../../GridKit/Model/OptimalPowerFlow/PhasorSteadyState/README.md),
solves for the others, and checks the supplied signals against the solution.
The input requires `Vr` and `Vi` for at least one bus and `p` and `q` for each
`LoadZIP`. The output gives each load's terminal current as `ir` and `ii`.

`--voltage-min` and `--voltage-max` limit the voltage of each bus not in the
input state, 0.9 and 1.1 p.u. by default.

## TwoBusZipLoad

A machine at bus 0 supplies a load at bus 1. The load's power is negative
because the input specifies power into the bus.

```json
"buses": {
    "0": { "Vr": 1.0, "Vi": 0.0 }
},
"devices": {
    "LD1": { "p": -0.5, "q": -0.1 }
}
```

Build GridKit with Enzyme, Ipopt, and SUNDIALS. The following commands assume
an installation under `/path/to/install`.

```bash
cd /path/to/install/share/gridkit/examples/OptimalPowerFlow/Initialization
/path/to/install/bin/Initialization --case-file TwoBusZipLoad.case.json --state-file TwoBusZipLoad-demand.state.json --output-state-file TwoBusZipLoad.state.json
/path/to/install/bin/DynamicSimulation TwoBusZipLoad.solver.json
```

The machine is at rest until the fault at bus 1 from 1.0 s to 1.1 s. It has no
governor, so its speed does not return.

![Machine speed deviation](figures/TwoBusZipLoad.omega.png)
