# Synthetic Northeastern United States (ACTIVSg25k)

## One-Line Diagram

![ACTIVSg25k one-line diagram](ACTIVSg25k.png)

Figure 1: One-line diagram of the ACTIVSg25k case.[^1]

## Development

> **Developer note**
>
> Once initialization stops expanding limits, revert the increases made to preserve the current operating point (`Vrmax` for `40093_1_ieeet1`, `40093_2_ieeet1`, `40094_1_ieeet1`, and `55731_1_ieeet1` through `55731_5_ieeet1`) and generate a new operating point and reference solution.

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
- [REEC_A](../../../GridKit/Model/PhasorDynamics/Controller/REECA/README.md)
- [SCRX](../../../GridKit/Model/PhasorDynamics/Exciter/SCRX/README.md)
- `WT3E1`
- `WT3G1`
- `WT3P1`
- `WT3T1`

Simulation and validation studies have not yet been implemented for this case.

[^1]: Texas A&M University, [Grid Repository](https://electricgrids.engr.tamu.edu/electric-grid-test-cases/activsg25k/).
