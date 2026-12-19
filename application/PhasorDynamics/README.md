# Input file for GridKit phasor dynamics application

## Root elements

   Name                | Value
 ----------------------|-------------------------------------------------------
  `system_model_file`  | Path to the system model file[^1]
  `state_file`         | Path to the state file with the initial state (optional)
  `inputs`             | [Signal inputs](#signal-inputs) from CSV files (optional)
  `partition_file`     | Path to a partition file[^2] that splits the flat case into subsystems. `DynamicSimulation` solves them as one system with IDA, and `PartitionedDynamicSimulation` uses the partitioned integrator, with one partition per top-level subsystem (optional, ignored by `ContingencyAnalysis`)
  `dt_monitor`         | Monitor output time interval for recorded simulation results (default: 0, no intermediate monitoring)
  `tmax`               | A floating-point value for max time
  `rel_tol`            | Relative solver tolerance (default: 1.0e-7)
  `abs_tol`            | Absolute solver tolerance override (default: 1.0e-9)
  `dt_fixed`           | Fixed solver time step size, or 0 for adaptive stepping (default: 0)
  `dt_max`             | Maximum adaptive step in seconds, or 0 for no limit. Mutually exclusive with positive `dt_fixed` (default: 0)
  `max_steps`          | Maximum number of solver time steps, 0 for the IDA default, or a negative number for unlimited steps (default: 0)
  `max_order`          | Maximum IDA integration method order from 1 to 5 (default: 5; fixed stepping is capped at 2)
  `consistent_ic_type` | IDA consistent initial condition calculation type; one of { "y", "ya_ydp" } (default: "ya_ydp")
  `events`             | An array of [events](#events) (optional)
  `output_file`        | Path to output (CSV) file (optional)
  `output_layout`      | Layout of `output_file`; one of { "wide", "long" } (default: "wide"). "long" writes one row per variable and sample. Event times are written twice, before and after the event, so use `sample` rather than `t` to identify a sample. Not supported with `reference_file`
  `reference_file`     | A string containing the name of the case (optional)
  `error_type`         | One of { "relative" (default), "absolute" }
  `error_tolerance`    | A floating-point value for highest allowable total error (default: 1.0e-4)
  `abs_err_threshold`  | A floating-point value for the smallest value at which to scale relative error (default: machine epsilon for double-precision)

[^1]: See system model [case format](../../GridKit/Model/PhasorDynamics/INPUT_FORMAT.md)
[^2]: See [partition format](../../GridKit/Model/PhasorDynamics/Partition/README.md)

## Signal inputs

`signal_map` maps each CSV column name to an integer signal ID in the case.
Here `vr_history` drives signal 3 and `vi_history` drives signal 4.
Each signal can have only one source.

```json
"inputs": [
    {
        "file_name": "voltage.csv",
        "signal_map": {"vr_history": 3, "vi_history": 4}
    }
]
```

Paths are relative to the solver file. Each numeric CSV needs a header and at
least two samples. The `t` column gives strictly increasing times in seconds
covering zero through `tmax`. Values use the receiving port's units and system base.

Adaptive integration stops at each sample time without restarting or adding
monitor rows. Use `dt_max` to limit steps between samples. With fixed stepping,
choose `dt_fixed` small enough to resolve the input.

| Method | Fit |
| --- | --- |
| `pchip` (default) | Shape-preserving cubic interpolation |
| `linear` | Linear interpolation |
| `spline` | Natural cubic spline with optional `lambda` ≥ 0 (default 0) |

The spline minimizes $\sum_i (y_i-f(t_i))^2 + \lambda\int (f''(t))^2\,dt$.
Zero `lambda` interpolates the samples. Larger values increase smoothing.
The fitted value at zero must agree with the receiving model's initialization.

See the [three-bus example](../../examples/PhasorDynamics/DynamicSimulation/Toy/SignalInputs/README.md).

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
