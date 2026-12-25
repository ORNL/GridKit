# Initialization

`Initialization` solves the [steady-state model](../../../GridKit/Model/OptimalPowerFlow/PhasorSteadyState/README.md)
of a PhasorDynamics case and writes bus voltages, terminal currents, branch
settings and signal values for `DynamicSimulation`.

Ipopt stops at the first feasible dispatch. The maximum violation of the
unscaled equations and bounds must be within `constr_viol_tol` (default
$10^{-6}$). The same tolerance applies to supplied signals. The squared
current objective guides the solve without requiring optimality.

Supply `Vr` and `Vi` for at least one bus per island and every `BusInfinite`.
Give `p` and `q` for each `LoadZIP`. A `LoadZ` uses its case impedance.
Optional control inputs such as `pref` and `vref` constrain the dispatch.
The example checks all supplied signals against the solution, including
redundant specifications. Subsystems and out-of-service branches are unsupported.

`--voltage-min` and `--voltage-max` limit the voltage of each bus not in the
input state, 0.9 and 1.1 p.u. by default.

For a new dispatch, `--voltage-guess-file previous.state.json` starts the
solve from the previous bus voltages. Only voltages in `--state-file` are
fixed. Buses missing from both files start at $1+j0$ p.u.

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
