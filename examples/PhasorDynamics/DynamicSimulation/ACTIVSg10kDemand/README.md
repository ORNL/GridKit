# ACTIVSg10k Bus Fault at Five Demand Levels

This example uses the reusable
[ACTIVSg10k case](../../../../cases/PhasorDynamics/ACTIVSg10k/README.md) at
five operating points. Each state is the steady state that the
[SteadyState](../../../OptimalPowerFlow/SteadyState/README.md) example solves
from the flat start for the demand of the case times a factor, so each
simulation starts at rest. Bus 30399 is faulted at 1 s and the fault is cleared
at 1.15 s.

The state files are not tracked. From the build folder of the `SteadyState`
example, each one comes from the OptimalPowerFlow
[ACTIVSg10k case](../../../../cases/OptimalPowerFlow/ACTIVSg10k/README.md):

```bash
SteadyState --case-file ACTIVSg10k.case.json --demand 0.8 --state-file ACTIVSg10k.080.state.json
SteadyState --case-file ACTIVSg10k.case.json --demand 0.9 --state-file ACTIVSg10k.090.state.json
SteadyState --case-file ACTIVSg10k.case.json --demand 1.0 --state-file ACTIVSg10k.100.state.json
SteadyState --case-file ACTIVSg10k.case.json --demand 1.1 --state-file ACTIVSg10k.110.state.json
SteadyState --case-file ACTIVSg10k.case.json --demand 1.2 --state-file ACTIVSg10k.120.state.json
```

and, with the state files moved to the build folder of this example, each
simulation is

```bash
DynamicSimulation ACTIVSg10k.080.solver.json
```

| Demand | Iterations | Mechanical power [GW] | Voltage magnitude [p.u.] | Steam governors at their valve limit | Largest speed deviation before the fault | Largest speed deviation |
| --- | --- | --- | --- | --- | --- | --- |
| 0.8 | 251 | 107.0 | 0.931 to 1.100 | 0 of 926 | 3e-16 | 0.0035 |
| 0.9 | 148 | 120.1 | 0.919 to 1.100 | 23 of 926 | 4e-14 | 0.0038 |
| 1.0 | 45 | 133.3 | 0.926 to 1.100 | 174 of 926 | 5e-16 | 0.0041 |
| 1.1 | 55 | 146.7 | 0.944 to 1.100 | 558 of 926 | 1e-15 | 0.0044 |
| 1.2 | 72 | 161.1 | 0.939 to 1.100 | 884 of 926 | 3e-16 | 0.0046 |

![Mean generator speed deviation at each demand](figures/ACTIVSg10k.omega.mean.png)
![Generator speed deviation at a demand of 0.8](figures/ACTIVSg10k.080.omega.png)
![Generator speed deviation at a demand of 0.9](figures/ACTIVSg10k.090.omega.png)
![Generator speed deviation at a demand of 1.0](figures/ACTIVSg10k.100.omega.png)
![Generator speed deviation at a demand of 1.1](figures/ACTIVSg10k.110.omega.png)
![Generator speed deviation at a demand of 1.2](figures/ACTIVSg10k.120.omega.png)
