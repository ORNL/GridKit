# Initialization

`Initialization` writes the complete steady state of a PhasorDynamics case. It solves an
[optimal power flow](../../../GridKit/Model/OptimalPowerFlow/README.md) whose equalities
are the [PhasorDynamics](../../../GridKit/Model/PhasorDynamics/README.md) system at rest:

```math
\begin{aligned}
\min_{x = (y, u)} \quad & \frac{1}{2} \sum_{k \in \mathcal{T}} \left(h_k(x) - \hat{h}_k\right)^2 \\
\text{subject to} \quad & 0 = F(y, \dot{y} = 0, u) \\
& h_k^{\min} \le h_k(x) \le h_k^{\max}, \quad k \in \mathcal{L}
\end{aligned}
```

$F$ is the residual of the system and $y$ its state. $u$ is each input without a signal
that initialization sets, such as `pref` of a governor or `vref` of an exciter.

## Input

The input is a [state file](../../../GridKit/Model/PhasorDynamics/STATE.md) that may be
incomplete. Each value that it gives is a [`Target`](../../../GridKit/Model/OptimalPowerFlow/Target/README.md).
The optional `limits` give a [`Limit`](../../../GridKit/Model/OptimalPowerFlow/Limit/README.md)
to any value by the same name:

```json
{
    "buses": {
        "1": {"Vm": 1.03, "Vi": 0.0}
    },
    "devices": {
        "machine": {"p": 7.0},
        "load": {"p": -9.7, "q": -1.0}
    },
    "limits": {
        "buses": {"7": {"Vm": {"min": 0.95, "max": 1.05}}},
        "devices": {"exciter": {"efd": {"min": 0.0}}}
    }
}
```

Entry        | Names
-------------|------
Bus          | `Vr`, `Vi`, and the magnitude `Vm`
Terminal     | `ir`, `ii`, and the powers `p`, `q` into the bus
Any device   | Its signals, such as `pmech`, `efd`, `pref`, `vref`

Values that the file does not give are solved for. An omitted bus voltage starts at one
p.u. and zero angle, and an omitted field voltage at one p.u. If the targets and limits
allow several steady states, the result depends on this start.

The impedance of a `LoadZ` is a parameter, so its powers follow from the voltage. A
`LoadZIP` takes its admittance from its initial current and voltage, so the file gives
its `ir` and `ii` and the voltage of its bus. An input without a signal that keeps its
value, such as `vs`, is not a variable. Neither are the devices of a subsystem.

## Output

The output gives every value of each device, and replaces each given value with its value
at the solution. A model can set a parameter from its initial values, such as `Ke` of an
`Ieeet1`. The solution is therefore solved again as the target until it starts at rest.

## TwoArea

[TwoArea](../../../cases/PhasorDynamics/TwoArea/README.md) has four machines with
governors and exciters, and two impedance loads. Two files give a part of its state.

`TwoArea-loads.init.state.json` gives only `p` and `q` of each load, and limits `Vm` of
each bus to between 0.9 and 1.1 p.u. The loads do not determine how the machines share
the power, so the output is one of several steady states.

`TwoArea.init.state.json` gives `Vr` and `Vi` of each bus, `ir` and `ii` of each machine,
and `efd` of each exciter. An `Ieeet1` with zero `Ke` sets it from the initial field
voltage. The other devices need no values.

Build GridKit with Enzyme, Ipopt, and SUNDIALS. For an installation under
`/path/to/install`:

```bash
cd /path/to/install/share/gridkit/examples/OptimalPowerFlow/Initialization
/path/to/install/bin/Initialization --case-file TwoArea.case.json --state-file TwoArea.init.state.json --output-state-file TwoArea.state.json
/path/to/install/bin/DynamicSimulation TwoArea.solver.json
```

The machines are at rest until the fault at bus 7 from 1.0 s to 1.1 s.

![Machine speed deviation](figures/TwoArea.omega.png)
