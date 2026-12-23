# Grid-connected PV inverter

The circuit follows [Marthi et al., Fig. 2](https://doi.org/10.1109/PESGM52009.2025.11225390).
[Choi et al., Tables I–II](https://www.osti.gov/servlets/purl/3009488)
supply candidate equipment values. The values printed with both an exponent
and a milli prefix are interpreted as F and H, consistent with the
[ORNL converter equations](https://code.ornl.gov/2qx/oedi/-/blob/main/model/IBR_a.pscx#L2986).
The original panel data and control gains are unknown.

The [array](../../../GridKit/Model/EMT/Component/Source/PvArray/README.md)
starts at 829 V under constant irradiance. Its estimated five-point curve
has a knee at 800 V. [Mppt](../../../GridKit/Model/EMT/Component/Controller/README.md#mppt)
adjusts the low-side power order from the measured array voltage and
current. `DcPowerControl` drives the 5 kHz boost leg through 1 mH and 1 mΩ.

The 10 kHz inverter supplies a 480 V, 60 Hz grid. The LCL filter uses
300 µH, 200 µF and 125 µH. The filter, array and DC-link capacitors each
have a 20 kΩ shunt. Two 9.9 mF rails give 4.95 mF across the balanced link.
A 100 µs first-order filter on the dq voltage approximates the controller
measurement bandwidth. Control is continuous throughout.

The [initial state](ReintegratePV.state.json) balances the rail currents
by PWM alignment. The [example](../../../examples/EMT/Validation/ReintegratePV/README.md)
starts under load with a 1,200 V link and zero reactive power order.
