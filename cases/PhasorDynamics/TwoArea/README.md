# Two-Area Kundur

## One-Line Diagram

![TwoArea one-line diagram](TwoArea.png)

Figure 1: One-line diagram of the TwoArea case.[^1]

## Development

This case is derived from the Kundur two-area system and includes exciters for use in GridKit.

[TwoAreaRelays](TwoAreaRelays.case.json) adds three overcurrent relays and reuses
[TwoArea.state.json](TwoArea.state.json). The [relay example](../../../examples/PhasorDynamics/DynamicSimulation/Relays/README.md)
compares the same line outage with and without these relays.

[^1]: PowerWorld, [Simulator Help](https://www.powerworld.com/WebHelp/).
