# Synthetic South Carolina (ACTIVSg500)

## One-Line Diagram

![ACTIVSg500 one-line diagram](ACTIVSg500.png)

Figure 1: One-line diagram of the ACTIVSg500 case.[^1]

## Development

The complete dynamics of this case are modeled in GridKit.

This case was validated against PowerWorld. The comparison results are provided [here](../../../examples/PhasorDynamics/Validation/ACTIVSg500/README.md).

`ACTIVSg500.steady.state.json` is the steady state that the [SteadyState](../../../examples/OptimalPowerFlow/SteadyState/README.md) example solves for the demand of `ACTIVSg500.state.json`. A simulation from it is provided [here](../../../examples/PhasorDynamics/DynamicSimulation/ACTIVSg500/README.md).

[^1]: Texas A&M University, [Grid Repository](https://electricgrids.engr.tamu.edu/electric-grid-test-cases/activsg500/).
