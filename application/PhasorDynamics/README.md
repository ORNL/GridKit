# Input file for GridKit phasor dynamics application

The solver, case, state, and partition files can each use JSON or MessagePack.
Use `.msgpack` for a MessagePack document with the same fields and types as
the corresponding JSON document. The solver resolves input paths relative
to its own directory, so a `.solver.json` can reference a `.state.msgpack`
and a `.solver.msgpack` can reference a `.case.json`.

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
  `output_file`        | Path to output file (optional)
  `output_format`      | Format of `output_file`; one of { "csv", "binary" } (default: "csv"). "binary" writes the CSV header line, then each sample as native doubles (`t` first) with no separators. Wide layout only; not supported with `reference_file`
  `output_layout`      | Layout of `output_file`; one of { "wide", "long" } (default: "wide"). "long" writes one row per variable and sample. Event times are written twice, before and after the event, so use `sample` rather than `t` to identify a sample. Not supported with `reference_file`
  `monitored_variables` | [Variables to record](#monitored-variables) (default: case `mon` selections)
  `reference_file`     | A string containing the name of the case (optional)
  `error_type`         | One of { "relative" (default), "absolute" }
  `error_tolerance`    | A floating-point value for highest allowable total error (default: 1.0e-4)
  `abs_err_threshold`  | A floating-point value for the smallest value at which to scale relative error (default: machine epsilon for double-precision)

[^1]: See system model [case format](../../GridKit/Model/PhasorDynamics/INPUT_FORMAT.md)
[^2]: See [partition format](../../GridKit/Model/PhasorDynamics/Partition/README.md)

## Monitored variables

Set `monitored_variables` in the solver file to replace all case `mon` selections,
including those in subsystems. Omit it to use the case selections.

```json
{
    "monitored_variables": {
        "Bus": { "*": ["Vm"], "1001": ["Vm", "Va"] },
        "Genrou": { "*": ["omega"], "1050_1_genrou": [] }
    }
}
```

Use `Bus` with bus numbers as strings, or a device class with case device IDs.
Class and variable names are case-sensitive. Within each class, `"*"` sets the
default list. An explicit ID replaces that list for one instance. Use `[]` to
exclude it. Unlisted classes and instances without a default are unmonitored.
If nothing is selected, including when `monitored_variables` is `{}`, the study
writes no monitor output.

## Events

Each event group describes a system event that occurs at a given time point

   Name              | Value
 --------------------|-------------------------------------------------------
  `time`             | A floating point value for time event occurs
  `type`             | Event type (one of { "fault_on", "fault_off", "in_service", "out_of_service" })
  `bus`              | Number of the faulted bus (omitted for `ContingencyAnalysis`, which faults every bus in turn using the same `R` and `X`)
  `R`                | Fault resistance in per unit (required for "fault_on")
  `X`                | Fault reactance in per unit (required for "fault_on")
  `rise_time`        | Time in seconds for "fault_on" to rise from 10% to 90%
  `fall_time`        | Time in seconds for "fault_off" to fall from 90% to 10%
  `device`           | `id` of the branch to put in service ("in_service") or take out of service ("out_of_service"), in the top-level system or any subsystem

Each [sigmoid](../../GridKit/CommonMath.md#logistic-function) is centered at `time`.
Both durations are optional and must be positive. They default to
$2\ln(9)/(16\,\mathrm{MU})$ seconds (about 1.144 ms at `MU = 240`).
