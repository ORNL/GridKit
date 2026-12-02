# Toy Cases

## Development

Two- to four-bus cases used by the PhasorDynamics examples and integration tests:

- [TwoBusBasic](./TwoBusBasic.case.json): GENROU machine.
- [TwoBusGensal](./TwoBusGensal.case.json): GENSAL machine with TGOV1 and IEEET1 controls.
- [TwoBusIeeet1](./TwoBusIeeet1.case.json): GENROU machine with TGOV1 and IEEET1 controls.
- [TwoBusTgov1](./TwoBusTgov1.case.json): GENROU machine with a TGOV1 governor.
- [ThreeBusBasic](./ThreeBusBasic.case.json): GENROU machines and a constant-impedance load.
- [ThreeBusClassical](./ThreeBusClassical.case.json): Classical machines and a constant-impedance load.
- [ThreeBusConstantSource](./ThreeBusConstantSource.case.json): GENROU machine on a `SignalVoltageOut` bus fed by a constant signal source.
- [ThreeBusGenrou](./ThreeBusGenrou.case.json): GENROU machines with TGOV1 and IEEET1 controls, a ZIP load and a shunt; the dynamic equivalent of the OptimalPowerFlow [ThreeBusGenrou](../../OptimalPowerFlow/ThreeBusGenrou/README.md) case.
- [ThreeBusZipLoad](./ThreeBusZipLoad.case.json): Classical machines and a ZIP load.
- [FourBusLimits](./FourBusLimits.case.json): GENROU with ESDC1A and a REGCA/REECB/REPCA plant beside a long charged line.
