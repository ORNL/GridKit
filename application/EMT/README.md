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
  `suppress_algebraic_errors`   | Leave the algebraic variables out of the [error test](#error-test) (default: true)
  `events`                      | Array of [events](#events)
  `monitors`                    | [Monitor selections](../../GridKit/Model/EMT/INPUT_FORMAT.md#monitoring) by class and ID
  `output_file`                 | CSV path relative to the solver file, requires selected monitors
  `output_layout`               | One of { "wide", "long" } (default: "wide")
  `reference_file`              | Optional CSV of monitored columns at monitor times. Requires `output_file` with the default `"wide"` layout
  `error_tolerance`             | Highest allowable total relative error against `reference_file` (default: 1.0e-4)

[^1]: From the solver file, see [EMT input format](../../GridKit/Model/EMT/INPUT_FORMAT.md)

## Events

An event sets signal inputs that the case leaves out, by device id.
List events in chronological order. Events at the same time take effect
together. If an input occurs more than once at the same time, its last
value in file order wins. Each switch phase opens at its current zero. The
output has the values before and after the events of one time, and those at
each opening.

   Name              | Value
 --------------------|-------------------------------------------------------
  `time`             | Event time, after the initial time and before `tmax`
  `devices`          | Signal input values by device id, each an array of numbers

## Error test

The error test sets the step size. Without the algebraic variables in it,
the steps resolve only the waveforms of the differential variables, and the
values between two steps are interpolated. A network without a capacitance or
an inductance that follows its sources, such as a resistive one, needs
`suppress_algebraic_errors` false. With the algebraic variables in it, the
simulation stops where one of them jumps, such as the voltage behind a switch
that opens in front of an inductance without a capacitance.
