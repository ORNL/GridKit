# WECC240 Generator Trip

This example uses the [case](WECC240.case.json) and [state](WECC240.state.json)
in this folder, built from the public ParaEMT WECC240 data, whose plants use
`Repca`, `Reecb` and `Regca`, each with its own `Pmu`.

The closed breaker connects buses 8217 and 1431 at the same voltage and
carries 2251 MW. At bus 3933, shifting 9.612 kW from NG to ND brings ND
to its lower limit of zero active power.

Switch `palo_verde_nuclear_breaker` opens from 1 s to trip the Palo Verde nuclear
unit, each phase at its next current zero, at 1002.0, 1004.2 and 1007.1 ms.
The frequencies are those of the machines left in service.

![Breaker opening](figures/WECC240.opening.png)
![Synchronous machines](figures/WECC240.machines.png)
![Governors and exciters](figures/WECC240.controllers.png)
