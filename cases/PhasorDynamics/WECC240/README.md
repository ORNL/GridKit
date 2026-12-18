# Western Electricity Coordinating Council (WECC)

## One-Line Diagram

![WECC240 one-line diagram](WECC240.jpg)

Figure 1: One-line diagram of the WECC240 case.[^1]

## Development

> **Developer note**
>
> Once initialization stops expanding limits, revert the increases made to preserve the current operating point (`Efdmax` for `3135_NG_sexs_pti` and `Qmax` for `5032_W_repca`) and generate a new operating point and reference solution.

The complete dynamics of this case are modeled in GridKit.

This case was validated against PowerWorld. The comparison results are provided [here](../../../examples/PhasorDynamics/Validation/WECC240/README.md).

[^1]: [National Laboratory of the Rockies Test Case Repository](https://www.nlr.gov/grid/test-case-repository).
