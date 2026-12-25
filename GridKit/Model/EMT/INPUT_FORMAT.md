# EMT Case Format

EMT cases use the root layout of the
[grid dynamics case format](../PhasorDynamics/INPUT_FORMAT.md). Values are SI,
complex values are `[re, im]`, and matrices are arrays of rows.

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
  `params` | [Bus](Bus/README.md) parameters
  `mon`    | Monitors by README name (optional)

## Devices

  Name        | Value
  ------------|-------------------------------------------------------
  `class`     | Model class
  `id`        | Device id
  `ports`     | Bus number at each bus port and signal number at each signal port. A signal input left out is a system input
  `params`    | Model parameters by README `JSON` name
  `mon`       | Monitors by README name (optional)

A signal number has one source, the output that names it, and any number of
readers. The `signals` list of the root layout is optional.

## State File

Supply every bus by number and every device by id, including zero values.
Both ends of a connection must agree. Each vector contains either constants
or peak phasors `[re, im]` at the initial time. Phasors require a positive
`frequency` $f$ in Hz. For each phasor $\hat{x}$ the initial value is
$\operatorname{Re}\hat{x}$ and its derivative is $-2\pi f\operatorname{Im}\hat{x}$.

Model | Required initial values
----- | -----------------------
`Bus` | `v`, phase voltages [V]
`LoadZ` | `i`, phase currents injected into the bus [A]

A model with signal inputs also requires a value for each of them, which is
constant for an input left out of the case. For an inductive and a capacitive
load with reactances of 1 ohm at 60 Hz at the same bus, a consistent state is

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
