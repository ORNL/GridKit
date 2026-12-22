# Initialization

`Initialization` writes the complete steady state of a PhasorDynamics case from an
incomplete [state file](../../../GridKit/Model/PhasorDynamics/STATE.md). It holds
each value that the file gives and solves for the others. The only constraints are
the [PhasorDynamics system at steady state](../../../GridKit/Model/OptimalPowerFlow/PhasorDynamics/README.md).

A `LoadZIP` takes its admittance from its initial current, so the file gives its `ir`
and `ii`. An input without a signal that stays zero, such as `vs`, is not written.
Neither are the devices of a subsystem.

## TwoArea

[TwoArea](../../../cases/PhasorDynamics/TwoArea/README.md) has four machines with
governors and exciters, and two impedance loads. `TwoArea.init.state.json` gives
`Vr` and `Vi` of each bus, and `ir` and `ii` of each machine. An `Ieeet1` with zero
`Ke` sets it from the initial field voltage, which needs the machine current. The
other devices need no values.

Build GridKit with Enzyme, Ipopt, and SUNDIALS. For an installation under
`/path/to/install`:

```bash
cd /path/to/install/share/gridkit/examples/OptimalPowerFlow/Initialization
/path/to/install/bin/Initialization --case-file TwoArea.case.json --state-file TwoArea.init.state.json --output-state-file TwoArea.state.json
/path/to/install/bin/DynamicSimulation TwoArea.solver.json
```

The machines are at rest until the fault at bus 7 from 1.0 s to 1.1 s.

![Machine speed deviation](figures/TwoArea.omega.png)
