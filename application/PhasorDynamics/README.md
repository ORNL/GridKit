# Input file for GridKit phasor dynamics application

## Root elements

   Name                | Value
 ----------------------|-------------------------------------------------------
  `system_model_file`  | Path to the system model file[^1]
  `state_file`         | Path to the state file with the initial state (optional)
  `partition_file`     | Path to a partition file[^2] that splits the flat case into subsystems. `DynamicSimulation` solves them as one system with IDA, and `PartitionedDynamicSimulation` uses the partitioned integrator, with one partition per top-level subsystem (optional, ignored by `ContingencyAnalysis`)
  `dt_monitor`         | Monitor output time interval for recorded simulation results (default: 0, no intermediate monitoring)
  `tmax`               | A floating-point value for max time
  `rel_tol`            | Relative solver tolerance (default: 1.0e-7)
  `abs_tol`            | Absolute solver tolerance override (default: 1.0e-9)
  `dt_fixed`           | Fixed solver time step size, or 0 for adaptive stepping (default: 0)
  `max_steps`          | Maximum number of solver time steps, 0 for the IDA default, or a negative number for unlimited steps (default: 0)
  `max_order`          | Maximum IDA integration method order from 1 to 5 (default: 5; fixed stepping is capped at 2)
  `consistent_ic_type` | IDA consistent initial condition calculation type; one of { "y", "ya_ydp" } (default: "ya_ydp")
  `events`             | An array of event groups (see [Events](#events) below)
  `output_file`        | Path to output (CSV) file (optional)
  `output_layout`      | Layout of `output_file`; one of { "wide", "long" } (default: "wide"). "long" writes one row per variable and sample. Event times are written twice, before and after the event, so use `sample` rather than `t` to identify a sample. Not supported with `reference_file`
  `reference_file`     | A string containing the name of the case (optional)
  `error_type`         | One of { "relative" (default), "absolute" }
  `error_tolerance`    | A floating-point value for highest allowable total error (default: 1.0e-4)
  `abs_err_threshold`  | A floating-point value for the smallest value at which to scale relative error (default: machine epsilon for double-precision)

[^1]: See system model [case format](../../GridKit/Model/PhasorDynamics/INPUT_FORMAT.md)
[^2]: See [partition format](../../GridKit/Model/PhasorDynamics/Partition/README.md)

## Events

Each event group describes a system event that occurs at a given time point

   Name              | Value
 --------------------|-------------------------------------------------------
  `time`             | A floating point value for time event occurs
  `type`             | Event type (one of { "fault_on", "fault_off", "in_service", "out_of_service" })
  `bus`              | Number of the faulted bus (omitted for `ContingencyAnalysis`, which faults every bus in turn using the same `R` and `X`)
  `R`                | Fault resistance in per unit (required for "fault_on")
  `X`                | Fault reactance in per unit (required for "fault_on")
  `device`           | `id` of the branch to put in service ("in_service") or take out of service ("out_of_service"), in the top-level system or any subsystem

## Steady-state initialization

`SteadyState study.json > solved.state.json` solves a power flow with KINSOL.
Use the output as the `state_file` for DynamicSimulation. Paths in the study
are relative to the study file. For example, with the study in the
`cases/PhasorDynamics/Toy` directory:

```json
{
  "system_model_file": "TwoBusBasic.case.json",
  "target": [
    {"device": "DV1", "field": "p", "value": 1.0},
    {"bus": 0, "field": "Vm", "value": 1.0}
  ]
}
```

An optional `state_file` supplies the starting guess. Each infinite bus fixes
its saved phasor (default `1 + j0`) and supplies the balancing exchange.
Use `fix` with the same entry syntax for bus `Vr` or `Vi`, a terminal current,
or a signal such as `efd`, `pmech`, or `pref`. Device keys are case IDs.
Targets are terminal `p` or `q`, bus `Vm`, or bus `angle` in radians.
For machines on one bus, `"reactive_sharing": [{"first":"G1","second":"G2","fraction":0.4}]`
assigns 40% of their combined reactive generation to G1.

The dense solve supports Bus, BusInfinite, Branch, in-service LoadZ, LoadZIP, in-service GENROU,
TGOV1, SEXS-PTI, and ConstantSignalSource. LoadZIP takes its solved bus
voltage as nominal; specify the load injection there (negative for consumption).
See the [ACTIVSg200 study](../../examples/PhasorDynamics/SteadyState/README.md)
for a flat-start example.
Each island needs a voltage angle reference. TGOV1 dispatch must satisfy its
valve limits at equilibrium.
