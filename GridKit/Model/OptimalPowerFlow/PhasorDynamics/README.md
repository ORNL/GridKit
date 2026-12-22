# PhasorDynamics

Steady state of a PhasorDynamics case.

## SteadyState

The constraints are the residual $F$ of the
[PhasorDynamics](../../PhasorDynamics/README.md) system at zero derivatives:

```math
0 = F(y, \dot{y} = 0, u)
```

$y$ is the state of the system. $u$ is each input without a signal that
initialization sets, such as `pref` of a governor or `vref` of an exciter. Other
inputs without a signal, such as `vs`, `vuel`, and `voel`, are zero.

There is no objective. The variables have no limits until an application holds them,
as [Initialization](../../../../examples/OptimalPowerFlow/Initialization/README.md)
does with the values that a state file gives.

Every PhasorDynamics component is supported.
