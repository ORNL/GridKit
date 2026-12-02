# ThreeBusGenrou Line Switching

This example uses the reusable
[ThreeBusGenrou case](../../../../../cases/PhasorDynamics/Toy/README.md). Its
state is the steady state that the
[SteadyState](../../../../OptimalPowerFlow/SteadyState/README.md) example
solves, so the simulation starts at rest. Branch `branch_1_3` is taken out of
service at 1 s and put back in service at 5 s.

![Bus voltage magnitude](figures/ThreeBusGenrou.Vm.png)
![Generator speed](figures/ThreeBusGenrou.speed.png)
![Field voltage](figures/ThreeBusGenrou.efd.png)
