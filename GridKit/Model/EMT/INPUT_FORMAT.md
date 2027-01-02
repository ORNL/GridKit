# EMT Case Format

EMT cases use the root layout of the
[grid dynamics case format](../PhasorDynamics/INPUT_FORMAT.md). Values are SI
unless a model states otherwise, complex values are `[re, im]`, and matrices
are arrays of rows.

## System Parameters

  Name        | Value
  ------------|-------------------------------------------------------
  `freq_base` | Finite, positive system frequency base [Hz]
  `va_base`   | Finite, positive system power base [VA]

## Buses

  Name     | Value
  ---------|-------------------------------------------------------
  `number` | Nonnegative integer bus number
  `class`  | `"Bus"`
  `params` | [Bus](Bus/README.md) parameters `num_phases` and `base_voltage_kv`

## Devices

  Name        | Value
  ------------|-------------------------------------------------------
  `class`     | Model class
  `id`        | Nonempty device ID, unique across all classes
  `ports`     | Bus connections and signal numbers keyed by port name
  `params`    | Model parameters by README `JSON` name

A bus number selects all phases in order. An array `[bus, phase, ...]`
selects distinct phases numbered from 1 in terminal order. For example,
`"ports": {"bus1": [1, 3, 1], "bus2": [2, 1, 2]}` connects phases 3 and 1
of bus 1 to phases 1 and 2 of bus 2. A single phase uses `[bus, phase]`.
Initial values and signal entries follow the model's local order.

A signal number has one source and any number of readers. For example,
`"ports": {"bus": 1, "i": 8}` on a `LoadZ` injects current at bus 1 and
publishes that same current on signal 8. The optional `signals` list names
connectors by `signal_id` and `name`. The system infers unnamed connectors
from the output ports. Omit an input to leave it open.

## Monitoring

Select variables in the solver file's `monitors` object. Each class maps
bus numbers or device IDs to lists of monitor names. An individual list
replaces the `"*"` default, including an empty list. By default the system
monitors no variables.

```json
{
  "monitors": {
    "Bus": {"*": ["v"]},
    "LoadZ": {"LD1": ["i"]}
  }
}
```

Add each output before allocation. Each `MonitorSpec` selects its own
variables, and an output that selects none is not written. For example, to
record every bus voltage in a CSV file,

```cpp
GridKit::Model::MonitorSpec output;
output.sink.file_name = "voltages.csv";
output.monitors["Bus"]["*"] = {"v"};
if (system.addMonitorSink(output) != 0)
{
  return 1;
}
```

## State File

The `.state.json` file gives bus voltages by number and device initial
values by ID. Include all required fields, including zeros. Omit devices
with no initial values. Each vector contains either real values
or peak phasors `[re, im]` at the initial time. Phasors require a positive
`frequency` $f$ in Hz. For each phasor $\hat{x}$ the initial value is
$\operatorname{Re}\hat{x}$ and its derivative is $-2\pi f\operatorname{Im}\hat{x}$.

See the **Initial Values** tables for [Bus](Bus/README.md#initial-values),
[LineLumped](Component/Line/LineLumped/README.md#initial-values),
[LoadZ](Component/Load/LoadZ/README.md#initial-values),
[Pll](Operators/Reference/Pll/README.md#initial-values),
[Pmu](Operators/Reference/Pmu/README.md#initial-values),
[Switch](Component/Switch/README.md#initial-values) and
[VoltageSource](Component/Source/VoltageSource/README.md#initial-values).
`Pll` and `Pmu` require an Enzyme-enabled build.

Connecting a port does not change the state file. For example, `LoadZ`
requires the initial current `i` whether or not it publishes that current
on a signal. Readers receive it directly from the load. Set open inputs
through the [system](README.md#initialization). A switch's `open` field
gives its initial contact positions. Later [events](../../../application/EMT/README.md#events)
command the switch.

For an inductive and a capacitive load with reactances of 1 ohm at 60 Hz at
the same bus, a consistent state is

```json
{
  "frequency": 60.0,
  "buses": {"1": {"v": [[1.0, -1.0]]}},
  "devices": {
    "L1": {"i": [[1.0, 1.0]]},
    "C1": {"i": [[-1.0, -1.0]]}
  }
}
```
