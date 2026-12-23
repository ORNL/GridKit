# Initialization

`Initialization` writes the complete steady state of a PhasorDynamics case from an
incomplete [state file](../../../GridKit/Model/PhasorDynamics/STATE.md). It finds the
steady state closest to the values that the file gives:

```math
\begin{aligned}
\min_{x = (y, u)} \quad & \frac{1}{2} \sum_{k \in \mathcal{G}} \left(x_k - \hat{x}_k\right)^2 \\
\text{subject to} \quad & 0 = F(y, \dot{y} = 0, u)
\end{aligned}
```

$F$ is the residual of the [PhasorDynamics](../../../GridKit/Model/PhasorDynamics/README.md)
system and $y$ its state. $u$ is each input without a signal that initialization sets,
such as `pref` of a governor or `vref` of an exciter. $\mathcal{G}$ is the set of given
values $\hat{x}_k$. The objective is zero when the given values agree with the case.

A value that the file omits is solved for. An omitted bus voltage starts at one p.u. and
zero angle. If the given values allow several steady states, the result depends on this
start.

A `LoadZIP` takes its admittance from its initial current and voltage, so the file gives
its `ir` and `ii` and the voltage of its bus. An input without a signal that stays zero,
such as `vs`, is not written. Neither are the devices of a subsystem.

## TwoArea

[TwoArea](../../../cases/PhasorDynamics/TwoArea/README.md) has four machines with
governors and exciters, and two impedance loads. `TwoArea.init.state.json` gives
`Vr` and `Vi` of each bus, and `ir` and `ii` of each machine. An `Ieeet1` with zero
`Ke` sets it from the initial field voltage, which needs the machine current. The
other devices need no values.

Build GridKit with Enzyme, Ipopt, and SUNDIALS. For an installation under
`/path/to/install`:

```bash
cd /path/to/install/share/gridkit/examples/OptimalPowerFlow/Initialization
/path/to/install/bin/Initialization --case-file TwoArea.case.json --state-file TwoArea.init.state.json --output-state-file TwoArea.state.json
/path/to/install/bin/DynamicSimulation TwoArea.solver.json
```

The machines are at rest until the fault at bus 7 from 1.0 s to 1.1 s.

![Machine speed deviation](figures/TwoArea.omega.png)
