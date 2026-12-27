# Power Electronics

In the [microgrid example](../../../examples/PowerElectronics/Microgrid/README.md),
each inverter connects to a bus. The [C++ example](../../../api/systems.md#microgrid)
shows how to register nodes and devices with
{cpp:class}`GridKit::PowerElectronics::SystemModel`.

```{toctree}
:maxdepth: 1
:titlesonly:
:class: gk-catalog

Distributed generator <DistributedGenerator/README>
Microgrid bus <MicrogridBusDQ/README>
Microgrid line <MicrogridLine/README>
Microgrid load <MicrogridLoad/README>
```

## Circuit elements

- {cpp:class}`~GridKit::PowerElectronics::Resistor`, {cpp:class}`~GridKit::PowerElectronics::Inductor` and {cpp:class}`~GridKit::PowerElectronics::Capacitor`
- {cpp:class}`~GridKit::PowerElectronics::VoltageSource` and {cpp:class}`~GridKit::PowerElectronics::LinearTransformer`
- {cpp:class}`~GridKit::PowerElectronics::TransmissionLine`
- {cpp:class}`~GridKit::PowerElectronics::InductionMotor` and {cpp:class}`~GridKit::PowerElectronics::SynchronousMachine`

## Connections

A component owns its internal variables. Components connected to the same
node contribute to a shared equation. The system assigns the indices for
these connections when it allocates the model.

```{include} ../../../../GridKit/Model/PowerElectronics/README.md
:start-after: Example with two components is as follows.
:relative-images:
```
