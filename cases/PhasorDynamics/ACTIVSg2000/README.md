# Synthetic Texas (ACTIVSg2000)

## One-Line Diagram

![ACTIVSg2000 one-line diagram](ACTIVSg2000.png)

Figure 1: One-line diagram of the ACTIVSg2000 case.[^1]

## Development

> **Developer note**
>
> Once initialization stops expanding limits, revert the increases made to preserve the current operating point (`Hdam` for 16 HYGOV governors and `Vrmax` for `3105_1_ieeet1`, `6214_1_ieeet1`, `6216_1_ieeet1`, and `6266_1_ieeet1`) and generate a new operating point and reference solution.

Unimplemented models:

- `DLSH`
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

This case was validated against PowerWorld. The comparison results are provided [here](../../../examples/PhasorDynamics/Validation/ACTIVSg2000/README.md).

[^1]: Texas A&M University, [Grid Repository](https://electricgrids.engr.tamu.edu/electric-grid-test-cases/activsg2000/).
