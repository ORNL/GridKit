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

A vector signal also uses one number. For example, connect the two
components of `CurrentControl.mdq` to `Bridge.mdq` with the same signal
number on both devices.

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

Call `applyMonitors` with that object and the case data before constructing
the system. Add output sinks with `SystemModel::addMonitorSink` before
allocation.

## State File

The `.state.json` file gives every bus by number and every device by id,
including zero values. Each vector contains either real values
or peak phasors `[re, im]` at the initial time. Phasors require a positive
`frequency` $f$ in Hz. For each phasor $\hat{x}$ the initial value is
$\operatorname{Re}\hat{x}$ and its derivative is $-2\pi f\operatorname{Im}\hat{x}$.

See the **Initial Values** tables for [Bus](Bus/README.md#initial-values),
[controllers](Component/Controller/README.md#initial-values),
[Battery](Component/Source/Battery/README.md#initial-values),
[Bridge](Component/Converter/Bridge/README.md#initial-values),
[DcDc](Component/Converter/DcDc/README.md#initial-values),
[LineDistributed](Component/Line/LineDistributed/README.md#initial-values),
[LineLumped](Component/Line/LineLumped/README.md#initial-values),
[LoadPQ](Component/Load/LoadPQ/README.md#initial-values),
[LoadRLC](Component/Load/LoadRLC/README.md#initial-values),
[LoadZ](Component/Load/LoadZ/README.md#initial-values),
[Machine](Component/Source/Machine/README.md#initial-values),
[Mmc](Component/Converter/Mmc/README.md#initial-values),
[MmcAverage](Component/Converter/MmcAverage/README.md#initial-values),
[Pll](Operators/Reference/Pll/README.md#initial-values),
[Pmu](Operators/Reference/Pmu/README.md#initial-values),
[PvArray](Component/Source/PvArray/README.md#initial-values),
[Regca](Component/Converter/Regca/README.md#initial-values),
[Switch](Component/Switch/README.md#initial-values),
[Transformer](Component/Transformer/README.md#initial-values) and
[VoltageSource](Component/Source/VoltageSource/README.md#initial-values).
Controllers, `Battery`, `Bridge`, `DcDc`, `LoadPQ`, `Machine`, `MmcAverage`,
`Pll`, `Pmu`, `PvArray`, `Regca` and `Transformer` require an Enzyme-enabled build.

Supply each signal input and output under its port name, even when the case
leaves the port open. Real values are constants unless the model specifies
an instantaneous output whose derivative follows from its equations. Open
inputs are constant between events. Connected ports must agree on the supplied values,
including the imaginary part of each phasor.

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
