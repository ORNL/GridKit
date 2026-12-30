# Input file for GridKit EMT application

## Root elements

   Name                         | Value
 -------------------------------|-------------------------------------------------------
  `system_model_file`           | Path to the system model file[^1]
  `state_file`                  | Path to the state file[^1]
  `partition_file`             | For MPI, a list of parts in place of the system model and state files
  `dt_monitor`                  | Monitor output time interval (default: 0)
  `trace_steps`                 | Log IDA returns and restarts on rank zero (default: false)
  `tmax`                        | Final time
  `rel_tol`                     | Relative solver tolerance (default: 1.0e-2)
  `expected_openings`           | Optional list of required switch openings and their time windows
  `event_ic_tol`                | Optional positive weighted L2 correction target for consistent initialization at commanded jumps
  `abs_tol`                     | Absolute solver tolerance override (default: 0, model tolerances)
  `dt_fixed`                    | Fixed solver time step size (default: 0, adaptive)
  `max_steps`                   | Maximum solver steps per output interval (default: unlimited)
  `max_order`                   | Maximum IDA integration method order (default: 2)
  `suppress_algebraic_errors`   | Leave the algebraic variables out of the [error test](#error-test) (default: false for a case with delays, true otherwise)
  `block_klu`                   | Use block KLU with parts from the elimination tree (default `false`)
  `interface_buses`             | Bus numbers whose voltages separate the parts of block KLU
  `partition_costs`             | Optional JSON output of measured block KLU costs
  `events`                      | Array of [events](#events)
  `monitors`                    | [Monitor selections](../../GridKit/Model/EMT/INPUT_FORMAT.md#monitoring) by class and ID
  `output_file`                 | Path to output file, from the working directory (optional)
  `output_format`               | `csv` (default) or `binary` for wide output without a reference file
  `output_layout`               | One of { "wide", "long" } (default: "wide")
  `reference_file`              | Optional CSV of monitored columns at monitor times. Requires `output_file` with the default `"wide"` layout
  `error_tolerance`             | Highest allowable total relative error against `reference_file` (default: 1.0e-4)

[^1]: From the solver file, see [EMT input format](../../GridKit/Model/EMT/INPUT_FORMAT.md)

## Binary monitors

Set `"output_format": "binary"` to store only the channels selected by
`monitors` in the solver file. Each file starts with `GKMON1` and the wide CSV header. Each sample
stores the byte count and low bytes of the bitwise XOR of each double with
its previous value, initially zero. Time is the first column. Repeated
times and values are preserved exactly.

Use `ExtractMonitor samples.rank0.bin 'Bus_1_v[1]' > phase.csv` to extract
time and one channel. Omit the column names for all channels in that file.

## Block KLU

With sparse SUNDIALS, setting `interface_buses` selects block KLU. For radial
feeders, list the transmission buses at their transformers. The solver factors
each connected part separately and solves the Schur complement for the interface
voltages. A singular part joins the interface.

`partition_costs` also selects block KLU. For each independent part it records
its first variable index, nonzeros in L and U, peak KLU bytes and cumulative
local solve time in seconds. Indices start at zero. MPI runs report independent
rank maxima for initialization and integration. Event consistency solves
(`IDACalcIC`) are included in integration. Block KLU also reports stage
times and exact reuse counts without writing per-part costs.

## Distributed cases

Build with `GridKit_ENABLE_MPI=ON` and SUNDIALS MPI+X. Set
`GridKit_ENABLE_OPENMP=ON` independently to use threads within a rank.
Run `mpiexec -n 2 TransientSimulation solver.json` with a
[partition file](../../tests/IntegrationTests/EMT/Distributed/parts.json).

Each part supplies a case and state relative to the partition file. Keep
devices and their signal connections together. Repeat shared buses with
the same initial voltages and list them in each part's `interface_buses`.
The first part listing a bus owns its voltage and output. Output and
reference names include the rank, e.g. `mon.rank0.csv`.

Rank zero assigns whole parts at launch. Pin a part with `rank` (from zero).
For automatic placement, supply `buses` and `devices` counts. An optional
profile supplies `fill`, `bytes` and `solve_seconds` under `cost` for every
part. Each rank reads only its assigned cases.

With KLU, each rank eliminates its local parts. For large interfaces,
ranks on the same node form a group when possible. Group leaders eliminate
variables confined to their group. Rank zero factors
the remaining sparse Schur complement. The solution returns through the
same groups for local back-substitution. Without KLU the distributed solver uses unpreconditioned
SPGMR, which can fail to converge on switched networks.

Use `trace_steps` to compare adaptive steps. Each IDA return reports the
cumulative step count, last and proposed step sizes in seconds, order, next
arrival, active stop, return reason and cumulative error test failures.
With line history IDA returns after each step. Otherwise one return can
cover several steps. Tracing leaves the monitor times unchanged.

## Events

An event sets signal inputs that the case leaves out, by device id.
List events in chronological order. Events at the same time take effect
together, in file order. Each switch phase opens at its current zero. The
output has the values before and after the events of one time, those at each
opening, and those after a jump arrives through a line. The solver logs
applied openings separately from command times and reports how many
openings are still pending at the final time.

Use `expected_openings` to check the exact set of openings without monitor
output. Each entry names a `device` from the events, a one-based `phase`, and
inclusive `earliest` and `latest` times in seconds. Specify each device and
phase once. A missing, repeated, unexpected, late or pending opening fails
the run, as does an opening before its window.

For a command affecting few states, `event_ic_tol` sets a weighted L2 target
for the consistent initial conditions. IDA divides the target by the square
root of the global state count. The weighted RMS coefficient has a floor of
four times machine epsilon to the two-thirds power. With double precision
and `event_ic_tol = 1e-7`, the floor applies from about 465,000 states.
Fixed steps scale both the coefficient and the line search with the error
weights. Ordinary steps, line arrivals and current-zero openings keep
their usual tolerances.

   Name              | Value
 --------------------|-------------------------------------------------------
  `time`             | Event time, after the initial time and before `tmax`
  `devices`          | Signal input values by device id, each an array of numbers

## Error test

The error test sets the step size. Without the algebraic variables in it,
the steps resolve only the waveforms of the differential variables, and the
values between two steps are interpolated. A network without a capacitance or
an inductance that follows its sources, such as a resistive one, needs
`suppress_algebraic_errors` false. The waves of a
[LineDistributed](../../GridKit/Model/EMT/Component/Line/LineDistributed/README.md)
are algebraic, so a case with one has them in the test by default.

No step passes the test with an algebraic variable that jumps, such as the
voltage behind a switch that opens in front of an inductance without a
capacitance. IDA reports the failed test. A case with delays then leaves the
algebraic variables out of that step, any other simulation stops.

## TexasTD

[Run the 10 ms phase A fault with MPI](../../examples/EMT/TexasTD/README.md).

Split the original one-record-per-line exports once in a shared run directory.

```sh
PartitionTexasTD /path/to/TexasTD.case.json /path/to/TexasTD.state.json texas
PartitionTexasTD --verify texas/parts.json
```

The export has 5,642 distribution networks connected at 4,448 transmission
buses. The splitter keeps each network and its transformer together. Rank
zero owns transmission and the shared voltages. Each feeder keeps its buses,
devices and states. Set `partition_file` to `texas/parts.json` and choose
2 to 5,643 MPI ranks at launch.

For measured placement, set `partition_costs` to `cost.json` for one run.
Use all rank files from that run and keep the profile beside the inputs.

```sh
PartitionTexasTD --profile texas/parts.json cost.rank*.json > texas/measured.json
PartitionTexasTD --verify texas/measured.json
```

Set `partition_file` to `texas/measured.json` and remove `partition_costs`.
Both manifests work across rank counts.
