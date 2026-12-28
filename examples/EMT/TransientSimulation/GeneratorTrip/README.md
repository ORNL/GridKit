# WECC240 Generator Trip

This example uses the
[ParaEMT WECC240 case](../../../../cases/EMT/WECC240ParaEMT/README.md).

At 1 s, switch `palo_verde_nuclear_breaker` receives the command to trip the
Palo Verde nuclear unit. Each phase opens at its next current zero. Phase B
opens at 1002.0 ms, A at 1004.2 ms and C at 1007.2 ms.
The frequency and torque plots show the 110 machines left in service.

![Breaker opening](figures/WECC240.opening.png)
![Synchronous machines](figures/WECC240.machines.png)
![Governors and exciters](figures/WECC240.controllers.png)
