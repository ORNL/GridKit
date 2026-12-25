# WECC240 Generator Trip

This example uses the
[ParaEMT WECC240 case](../../../../cases/EMT/WECC240ParaEMT/README.md).

Switch `palo_verde_nuclear_breaker` opens from 1 s to trip the Palo Verde nuclear
unit, each phase at its next current zero, at 1002.0, 1004.2 and 1007.2 ms.
The frequency and torque plots show the 110 machines left in service.

![Breaker opening](figures/WECC240.opening.png)
![Synchronous machines](figures/WECC240.machines.png)
![Governors and exciters](figures/WECC240.controllers.png)
