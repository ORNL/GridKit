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
  `events`             | An array of [events](#events)
  `output_file`        | Path to output file, relative to the solver file unless absolute (optional)
  `monitors`           | [Variables to record](#monitors) in `output_file` (default: none)
  `output_format`      | Format of `output_file`; one of { "csv", "json", "yaml" } (default: "csv"). Only "csv" is supported with `reference_file`
  `output_delim`       | Delimiter of `output_file` in the "csv" format (default: ","). Only "," is supported with `reference_file`
  `output_layout`      | Layout of `output_file`; one of { "wide", "long" } (default: "wide"). "long" writes one row per variable and sample. Not supported with `reference_file`
  `reference_file`     | A string containing the name of the case (optional)
  `error_type`         | One of { "relative" (default), "absolute" }
  `error_tolerance`    | A floating-point value for highest allowable total error (default: 1.0e-4)
  `abs_err_threshold`  | A floating-point value for the smallest value at which to scale relative error (default: machine epsilon for double-precision)

[^1]: See system model [case format](../../GridKit/Model/PhasorDynamics/INPUT_FORMAT.md)
[^2]: See [partition format](../../GridKit/Model/PhasorDynamics/Partition/README.md)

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

The applications connect smooth signal sources before integration. Each
transition is centered at `time` and requires no integrator restart.
Rise and fall times must be positive and default to 1 ms.
If several changes target the same input at the same time, the last one wins.

   Name              | Value
 --------------------|-------------------------------------------------------
  `time`             | Event time in seconds
  `type`             | Event type (one of { "fault_on", "fault_off", "in_service", "out_of_service" })
  `bus`              | Number of the faulted bus (omitted for `ContingencyAnalysis`, which faults each internal `Bus` in turn using the same `R` and `X`)
  `R`                | Fault resistance in per unit (required for "fault_on")
  `X`                | Fault reactance in per unit (required for "fault_on")
  `rise_time`        | Time in seconds for "fault_on" or "out_of_service" to rise from 10% to 90%
  `fall_time`        | Time in seconds for "fault_off" or "in_service" to fall from 90% to 10%
  `device`           | Device `id` for "out_of_service" and "in_service", in the top-level system or any subsystem
  `class`            | Device class (default `Branch`), one of `Branch`, `GenClassical`, `Genrou`, `Gensal` or `Regca`
  `port`             | Branch terminal `trip1` or `trip2` (both if omitted), or `trip` for machines and converters

Leave scheduled inputs unconnected in the case. Scheduled trip commands
start at 0. An `out_of_service` event raises the command to 1 and an
`in_service` event lowers it to 0.

Scheduled faults drive the [bus](../../GridKit/Model/PhasorDynamics/Bus/README.md)
`fault` input from 0 to 1 and back. Use the same `R` and `X` for all
faults on a given bus. In a hierarchical system, schedule faults only on
internal buses of leaf subsystems. External buses cannot host fault events.

When a smooth transition has one sample and the reference has two at that
time, the comparison skips that instant.
