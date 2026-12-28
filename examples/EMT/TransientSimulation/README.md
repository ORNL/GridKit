# TransientSimulation

The [TransientSimulation application](../../../application/EMT/README.md)
reads the network and initial state from the case files. Each solver file
selects the monitored variables and schedules the events.

| Example | Description |
| --- | --- |
| [ThreePhaseFault](ThreePhaseFault/README.md) | Three-phase faults cleared at the current zeros, with a PSCAD comparison on Hawaii. |
| [LineToGroundFault](LineToGroundFault/README.md) | An ACTIVSg200 line-to-ground fault cleared at the current zero. |
| [GeneratorTrip](GeneratorTrip/README.md) | A ParaEMT WECC240 unit tripped by a breaker that opens at the current zeros. |
| [LoadReferenceStep](LoadReferenceStep/README.md) | A step of the load reference of an ACTIVSg200 governor. |
| [VoltageReferenceStep](VoltageReferenceStep/README.md) | A step of the voltage reference of an ACTIVSg200 exciter. |
| [PlantReferenceStep](PlantReferenceStep/README.md) | A step of the power reference of a WECC240 plant. |
| [LineToLineFault](LineToLineFault/README.md) | A phase A to phase B fault near the MARSPittsburg converter, cleared at the current zero. |
| [ChargingPowerStep](ChargingPowerStep/README.md) | Steps of the charging power on the XFC15, XFC150 and XFC300 cases. |
| [OperatingPoint](OperatingPoint/README.md) | Loaded converters on the MARSReduced and ReintegratePV cases. |

## Run

From the repository root with an Enzyme build, run

```sh
cmake --build build --target TransientSimulation -j 10
ctest --test-dir build -R '^EMT_' --output-on-failure
```

Each test writes its monitor CSV to the corresponding example directory
under `build/examples/EMT/`. Switch commands have a sample on each side of
the event. IDA also records the current zero at which each phase opens.
