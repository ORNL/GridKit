# Synthetic Western United States (ACTIVSg10k)

## One-Line Diagram

![ACTIVSg10k one-line diagram](ACTIVSg10k.png)

Figure 1: One-line diagram of the ACTIVSg10k case.[^1]

## Development

Unimplemented models:

- `ESAC1A`
- [ESAC6A](../../../GridKit/Model/PhasorDynamics/Exciter/ESAC6A/README.md)
- [ESDC2A](../../../GridKit/Model/PhasorDynamics/Exciter/ESDC2A/README.md)
- [ESST4B](../../../GridKit/Model/PhasorDynamics/Exciter/ESST4B/README.md)
- [EXAC1](../../../GridKit/Model/PhasorDynamics/Exciter/EXAC1/README.md)
- [EXAC2](../../../GridKit/Model/PhasorDynamics/Exciter/EXAC2/README.md)
- [EXPIC1](../../../GridKit/Model/PhasorDynamics/Exciter/EXPIC1/README.md)
- [GGOV1](../../../GridKit/Model/PhasorDynamics/Governor/GGOV1/README.md)
- [IEEEG1](../../../GridKit/Model/PhasorDynamics/Governor/IEEEG1/README.md)
- [SCRX](../../../GridKit/Model/PhasorDynamics/Exciter/SCRX/README.md)

This case was validated against PowerWorld. The comparison results are provided [here](../../../examples/PhasorDynamics/Validation/ACTIVSg10k/README.md).

The [SteadyState](../../../examples/OptimalPowerFlow/SteadyState/README.md) example solves steady states of this case at any demand. Simulations from five of them are provided [here](../../../examples/PhasorDynamics/DynamicSimulation/ACTIVSg10kDemand/README.md).

[^1]: Texas A&M University, [Grid Repository](https://electricgrids.engr.tamu.edu/electric-grid-test-cases/activsg10k/).
