# Fifteen fast chargers

Figures 1–3 of [Debnath and Choi](https://doi.org/10.1109/TPWRS.2022.3212639)
show five 34.5 kV feeders behind a 230/34.5 kV transformer. Each station
supplies three 1 MW chargers through a 34.5 kV/480 V transformer.

Each [Bridge](../../../GridKit/Model/EMT/Component/Converter/Bridge/README.md)
uses a 300 µH, 200 µF, 125 µH LCL filter with 1 mΩ windings and a 20 kΩ
capacitor shunt. The two 9.9 mF rails start at ±600 V. A 20 kΩ resistor
spans the link. The [DcDc](../../../GridKit/Model/EMT/Component/Converter/DcDc/README.md)
leg connects through 1 mH and 1 mΩ to a floating 500 V battery behind
20 mΩ. The Norton equivalent includes a parallel 1 mF and 20 kΩ branch.

The [ORNL project](https://code.ornl.gov/2qx/oedi/-/blob/main/model/IBR_a.pscx#L2986)
contains an unused XFC definition. Its component values, controller settings
and carrier constants motivate this reconstruction. The 8 kHz rectifier,
3.6 kHz DC leg and PI gains are estimates. Both PWM models use
$\mu/f_c=25$. The current loop uses 0.15 Ω and an 80 ms integral time.
The link and power gains use the 15 MVA system base. The link reference
is 1,200 V and the reactive power order is zero.

The [initial state](XFC15.state.json) balances the instantaneous rail
currents by PWM alignment. Each battery initially charges at 1,840 A
and 536.8 V. Its terminal power is negative. Power into the feeders is
positive. The assumed 2 km trunk and five 3 km feeders use one uncoupled
π section each with 0.2 Ω/km, 1 mH/km and 10 nF/km per phase.
Transformer ratings are 20 MVA and 4 MVA.

The [examples](../../../examples/EMT/Validation/XFC15/README.md) halve all 15 battery
power orders or switch a 4 Ω shunt across the 1 Ω supply at 0.2 s.
