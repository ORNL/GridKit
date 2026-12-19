# Synthetic Texas (ACTIVSg2000)

## One-Line Diagram

![ACTIVSg2000 one-line diagram](ACTIVSg2000.png)

Figure 1: One-line diagram of the ACTIVSg2000 case.[^1]

## Wind generation

At buses 1050 and 7310, [Type 3 and Type 4 wind plants](../../../GridKit/Model/PhasorDynamics/Wind/README.md)
respectively supply 20% of unit 1’s original current. The synchronous unit
retains 80% of its rating and dispatch. Initial bus injections are unchanged.

Each plant splits its rating equally between the original configuration and
a group of three turbines driven by synthetic wind speeds in `wind.csv`.

Bus  | Original configuration | Wind speed [m/s] | Signal | Initial speed [m/s]
-----|------------------------|------------------|--------|--------------------
1050 | WTGARA and WTGTA       | `west_wind_ms`   | 1363   | 10.0
7310 | WTGTB                  | `east_wind_ms`   | 1364   | 10.5

## Frequency measurements

At buses 1050 and 7310, both REPCE controllers share the local
[PMU](../../../GridKit/Model/PhasorDynamics/Measurement/PMU/README.md)
frequency in p.u. A third PMU measures bus 7095 on the grid side of the
generator transformer at bus 7099. TGOV1 and HYGOV use rotor speed deviation.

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

The [PowerWorld comparison](../../../examples/PhasorDynamics/Validation/ACTIVSg2000/README.md) uses the original case without wind generation.

[^1]: Texas A&M University, [Grid Repository](https://electricgrids.engr.tamu.edu/electric-grid-test-cases/activsg2000/).
