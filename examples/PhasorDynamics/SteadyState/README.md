# Steady-state initialization

Run these studies from the repository root with an Enzyme and SUNDIALS KLU build.

```bash
build/application/PhasorDynamics/SteadyState examples/PhasorDynamics/SteadyState/ACTIVSg200.init.json > solved.state.json
build/application/PhasorDynamics/SteadyState examples/PhasorDynamics/SteadyState/ACTIVSg2000.init.json > solved2000.state.json
```

Both studies use DC power flow to estimate the initial voltage angles.
Targets use the published GridKit operating point on the 100 MVA system base.
LoadZIP consumption has negative injection. Generators specify active power
and bus voltage magnitude. Additional generators at the same bus specify
reactive power. The balancing generator fixes the voltage magnitude and angle
at bus 189 for ACTIVSg200 and bus 7099 for ACTIVSg2000.

Use the output as `state_file` in DynamicSimulation.

`TapController.init.json` illustrates a transformer regulating its secondary
voltage from an infinite bus.
