# Synthetic Western United States (ACTIVSg10k)

## One-Line Diagram

![ACTIVSg10k one-line diagram](ACTIVSg10k.png)

Figure 1: One-line diagram of the ACTIVSg10k case.[^1]

## Development

> **Developer note**
>
> Once initialization stops expanding limits, revert the increases made to preserve the current operating point (`Vrmax` for `20453_1_ieeet1`, `21757_1_ieeet1`, `28771_1_ieeet1`, `28855_1_ieeet1`, and `30460_1_ieeet1`) and generate a new operating point and reference solution.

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

[^1]: Texas A&M University, [Grid Repository](https://electricgrids.engr.tamu.edu/electric-grid-test-cases/activsg10k/).
