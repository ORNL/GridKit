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
  `outputs`            | Optional array of independent [outputs](#outputs)
  `output_file`        | Path to output file, relative to the solver file unless absolute (optional)
  `source`             | `model` (default) or `solver`
  `monitors`           | [Model variables](#monitors) or [solver statistics](#solver-output) to record in `output_file` (default: none)
  `sampling`           | `output` (default) or `accepted_step` for solver statistics
  `output_format`      | Format of `output_file`; one of { "csv", "json", "yaml" } (default: "csv"). Only "csv" is supported with `reference_file`
  `output_delim`       | Delimiter of `output_file` in the "csv" format (default: ","). Only "," is supported with `reference_file`
  `output_layout`      | Layout of `output_file`; one of { "wide", "long" } (default: "wide"). "long" writes one row per variable and sample. Event times are written twice, before and after the event, so use `sample` rather than `t` to identify a sample. Not supported with `reference_file`
  `reference_file`     | Path to the reference CSV for this output (optional)
  `error_type`         | One of { "relative" (default), "absolute" }
  `error_tolerance`    | Maximum total error (default: 1.0e-4) or one tolerance per column in output order
  `abs_err_threshold`  | A floating-point value for the smallest value at which to scale relative error (default: machine epsilon for double-precision)

[^1]: See system model [case format](../../GridKit/Model/PhasorDynamics/INPUT_FORMAT.md)
[^2]: See [partition format](../../GridKit/Model/PhasorDynamics/Partition/README.md)

## Outputs

Declare one output at the root, any number in `outputs`, or both. Each
entry specifies its own `output_file` and `monitors` and uses the same
options as the root output. Settings apply only to the file that declares
them. Output paths must be distinct from inputs, references and other outputs.

This example records bus voltage at the requested output times and IDA
statistics at each accepted step.

```json
{
    "output_file": "voltage.csv",
    "monitors": { "Bus": { "16": ["Vm"] } },
    "outputs": [
        {
            "source": "solver",
            "output_file": "steps.csv",
            "sampling": "accepted_step",
            "monitors": ["step", "order", "nonlinear_iterations"]
        }
    ]
}
```

## Monitors

Variable names are case-sensitive, including bus variables such as `Vm`.
Use `"*"` to set the default for a class. A list for a device ID or bus
number replaces that default. Use `[]` to skip that device or bus.

```json
{
    "monitors": {
        "Genrou": { "*": ["omega"] },
        "Gensal": { "*": ["omega"] }
    }
}
```

Without a selection, `output_file` is not written.

## Solver output

For `"source": "solver"`, `monitors` lists names from
[`IdaMonitorableVariables`](../../GridKit/Solver/Dynamic/Ida.hpp).
Use `["*"]` for all variables. The output class is `Ida` and its ID is `0`.
`PartitionedDynamicSimulation` supports only model outputs.

`call` is 0 for restart, 1 for consistent initialization and 2 for a solve.
`flag` is the IDA return code, including failures. By default, `t` is the
requested output time and `current_time` is the time IDA has reached.
With `"sampling": "accepted_step"`, each accepted step gets a row. A step
can pass an event before IDA restarts at the event time. All solver outputs
include initialization and failures.

Counters and timers accumulate across restarts. Subtract successive rows
to measure the work between samples. Only requested callbacks are timed.
`jacobian_seconds` measures the model Jacobian callback. Dense numerical
differentiation uses the residual callback.

## Output file

In the "wide" layout each sample is one row. The "csv" header is `t`, then
one column per recorded variable named `<class>_<id>_<variable>`, where
`<id>` is the device `id` or the bus `name`:

```
t,Genrou_DV1_delta,Genrou_DV1_omega
```

In the "long" layout each recorded variable of each sample is one row:

```
sample,t,class,id,variable,value
```

The "json" and "yaml" formats write the same samples or records as a list.
In the "wide" layout each sample has `t` and one object per `<class>_<id>`.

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
