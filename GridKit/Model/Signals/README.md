# Signals

Signal nodes and the ports that connect model components to them. The
signal library is independent of any model family, so PhasorDynamics
components, and components of other families, can exchange signals through it.

- `SignalNode`: a node carrying a scalar signal; see `SignalNode/README.md`.
- `SignalOut` and `SignalIn`: signal outlet and inlet ports of a component.
- `SignalPorts`: the set of signal inlets and outlets of a component.
- `SignalModelData`: concept that a component's data must satisfy to use `SignalPorts`.
