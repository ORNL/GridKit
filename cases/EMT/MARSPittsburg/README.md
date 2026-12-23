# MARS Pittsburg AC faults

The [MMC](../../../GridKit/Model/EMT/Component/Converter/Mmc/README.md)
uses the Pittsburg ratings and components in [ORNL/TM-2022/2572](https://info.ornl.gov/sites/publications/Files/Pub188750.pdf),
Tables 2, 5 and 6. Six arms each contain 111 PV, 37 storage and 102 normal
cells with 7.7 mF capacitors at 1.6 kV. Each active cell has a nonisolated
DC–DC leg with 1 mF, 2.5 mH and 10 kHz PWM. With `mu = 240` the leg
uses its continuous duty. The `Switched` case uses $\mu/f_c=25$ to resolve
the 10 kHz pulse train. Cell insertion is averaged throughout.

The fault studies start at 223 kV, 100 MW and an estimated 16.5 Mvar on
400 MVA. The ±200 kV link supplies the plant. PV and storage orders are
zero. Identical cells share states within each type and arm. The separate
`Cells` case integrates all 1,500 capacitors and 888 supply circuits with
32.8 MW PV and −32.8 MW storage for 0.5 s. The `Switched` case uses
the same ratings and orders for 35 ms. It groups identical cells by
arm and type, giving 18 capacitor voltages and 12 supply circuits.

The [energy balancing controller](../../../GridKit/Model/EMT/Component/Converter/Mmc/README.md#model-equations)
adds a fundamental circulating current when the cell types diverge.
The assumed 16 A/V gain and dimensionless balancing gain of 40 provide
current authority for the simultaneous generation and charging orders.
The report gives the controller structure and omits those gains.
The idle fault cases set `Kbal` to zero since the local orders vanish
and all three cell types have the same initial voltage.

The reduced grid follows Figure 10. Two assumed 50 km π sections and a
0.7 Ω source give a short-circuit ratio near 7. Parallel RL fault branches
at the midpoint approximate the published dips. The A–B branch draws
equal and opposite currents. Only contact A switches. The complete
31-bus local model and bulk frequency dynamics are unavailable.

The 1 Ω rail impedances, 800 V cell supplies, 0.2 Ω battery resistance,
current limit of 1 p.u. and control gains are assumptions. A 60 µs voltage
measurement lag, continuous balancing and continuous PI loops approximate
the three scheduled control layers. [MmcControl](../../../GridKit/Model/EMT/Component/Controller/README.md#mmccontrol)
uses filtered frequency support from Eq. 3 and an assumed voltage droop.
The `VSG` state changes only the support input.

See [fault comparisons and cell voltages](../../../examples/EMT/Validation/MARSPittsburg/README.md).
