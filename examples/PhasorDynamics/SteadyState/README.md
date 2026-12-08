# ACTIVSg200 steady-state initialization

Run from the repository root:

```bash
build/application/PhasorDynamics/SteadyState examples/PhasorDynamics/SteadyState/ACTIVSg200.init.json > solved.state.json
```

The study starts from flat bus voltages. Its targets come from the published
GridKit case operating point on the 100 MVA system base. Each LoadZIP specifies
active and reactive injection at its nominal operating voltage. Consumption
has negative injection. Each generator specifies active power and bus voltage
magnitude, except the generator at bus 189, which balances the system at a fixed
voltage magnitude and zero angle.

`ACTIVSg200.state.json` is the solved state for DynamicSimulation. Its voltage
angles are relative to bus 189.
