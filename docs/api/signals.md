# Signals

In [Phasor Dynamics](../GridKit/Model/PhasorDynamics/README.md), an output
and its inputs share a signal ID. For example, a
[TGOV1 governor](../GridKit/Model/PhasorDynamics/Governor/Tgov1/README.md)
supplies mechanical power to a
[GENROU machine](../GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/README.md)
through `pmech`.

- The [case](../GridKit/Model/PhasorDynamics/INPUT_FORMAT.md#signals) connects the ports.
- The [state](../GridKit/Model/PhasorDynamics/STATE.md#devices) can set their initial values.

## Phasor Dynamics

{cpp:class}`~GridKit::PhasorDynamics::SignalOut` writes a value to a
{cpp:class}`~GridKit::PhasorDynamics::SignalNode`.
{cpp:class}`~GridKit::PhasorDynamics::SignalIn` reads it.
For voltage and current connections, see
{cpp:class}`~GridKit::PhasorDynamics::BusPort`.

## Power Electronics

A {cpp:class}`GridKit::PowerElectronics::SignalNode` carries a control
value. A {cpp:class}`GridKit::PowerElectronics::Bus` carries a voltage.
Both implement {cpp:class}`~GridKit::PowerElectronics::NodeBase`.
