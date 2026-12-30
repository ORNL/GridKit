# Initialization

`Initialization` writes the complete initial state of a PhasorDynamics case from
its slack voltage and load power. It starts the
[steady-state model](../../../GridKit/Model/OptimalPowerFlow/PhasorSteadyState/README.md)
at the supplied voltages and signal inputs and holds them fixed during the
solve. Supply `Vr` and `Vi` for at least one bus and `p` and `q` for each
`LoadZIP`. Each supplied voltage must have nonzero magnitude. The output gives
each load's terminal current as `ir` and `ii`.

`--voltage-min` and `--voltage-max` limit the voltage of each bus not in the
input state, 0.9 and 1.1 p.u. by default.

## TwoBusZipLoad

![TwoBusZipLoad one-line diagram](figures/TwoBusZipLoad.png)

One `Genrou` at bus 0 supplies one `LoadZIP` at bus 1 through a lossless
`Branch`. The load's power is negative because the input specifies power
into the bus.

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

The machine runs at synchronous speed until the fault at bus 1 from 1.0 s
to 1.1 s. The plot shows the speed deviation, `speed` minus 1 p.u. With no
governor, the machine remains above synchronous speed through the end of the run.

![Machine speed deviation](figures/TwoBusZipLoad.omega.png)
