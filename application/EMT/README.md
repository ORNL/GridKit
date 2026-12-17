# Input file for GridKit EMT application

## Root elements

   Name                         | Value
 -------------------------------|-------------------------------------------------------
  `system_model_file`           | Path to the system model file[^1]
  `state_file`                  | Path to the state file[^1]
  `dt_monitor`                  | Monitor output time interval (default: 0)
  `tmax`                        | Final time
  `rel_tol`                     | Relative solver tolerance (default: 1.0e-2)
  `abs_tol`                     | Absolute solver tolerance override (default: 0, model tolerances)
  `dt_fixed`                    | Fixed solver time step size (default: 0, adaptive)
  `max_steps`                   | Maximum solver steps per output interval (default: unlimited)
  `max_order`                   | Maximum IDA integration method order (default: 2)
  `suppress_algebraic_errors`   | Leave algebraic variables out of the error test (default: false for systems with delays, true otherwise)
  `events`                      | Array of [events](#events)
  `output_file`                 | Path to output (CSV) file (optional)
  `output_layout`               | One of { "wide", "long" } (default: "wide")
  `reference_file`              | Path to a reference (CSV) file of monitored columns at monitor times, compared with the wide `output_file` (optional)
  `error_tolerance`             | Highest allowable total relative error against `reference_file` (default: 1.0e-4)

[^1]: See [EMT input format](../../GridKit/Model/EMT/INPUT_FORMAT.md)

## Events

An event sets unconnected inputs or constant signals by device id.
List events in chronological order. Events at the same time take effect
together, in file order. Each switch phase opens at its current zero.

   Name              | Value
 --------------------|-------------------------------------------------------
  `time`             | Event time, after the initial time and before `tmax`
  `devices`          | Input or signal values by device id, each an array of numbers
