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

Run `SteadyState study.init.json > solved.state.json` with Enzyme, KINSOL and
KLU enabled. Supply the result as the `state_file` for DynamicSimulation.
Paths are relative to the study file.

```json
{
  "system_model_file": "TwoBusBasic.case.json",
  "target": [
    {"device": "DV1", "field": "p", "value": 1.0},
    {"bus": 0, "field": "Vm", "value": 1.0}
  ]
}
```

- `target` specifies bus `Vm` or `angle` (rad), or device `p` or `q` injected
  into the bus on the system base. Specify negative power for consumption.
  LoadZIP uses the solved voltage as nominal. When several generators regulate
  one bus, specify `Vm` once and a `q` target for each additional generator.
- `fix` uses the same entry syntax for `Vr`, `Vi`, terminal currents and signals.
  A connected signal has one value at both ends.
- `"free": [{"device": "BR1", "field": "tap"}]` lets the solver determine a
  disconnected `tap` or `phase` on an in-service branch. Supply one independent
  constraint per free input. Its saved value or default becomes the initial guess.
- An optional `state_file` provides starting values, service status and
  disconnected input settings. Unconstrained references are solved anew.
- When active injections are specified, the solver estimates missing voltage
  angles with a DC power flow using the initial branch tap and phase signals.
  If that estimate is unavailable, the AC solve uses the original guesses.
- Each island needs an angle reference. An infinite bus holds its prescribed
  phasor (default `1 + j0`) and balances the island.

The solver checks the complete state by initializing a fresh dynamic model
before writing JSON. See the [example studies](../../examples/PhasorDynamics/SteadyState/README.md).
