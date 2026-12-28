# ACTIVSg200 Load Reference Step

This example uses the
[ACTIVSg200 case](../../../../cases/EMT/ACTIVSg200/README.md).
At 1 s the load reference `pref` of governor `189_1_tgov1` steps from 0.2846
to 0.25 on the system power base. At nominal speed this lowers the governor's
power target by 69 MW. Mechanical power falls from 569 MW to 518 MW by 15 s.

![Synchronous machines](figures/ACTIVSg200.machines.png)
![Governors and exciters](figures/ACTIVSg200.controllers.png)
