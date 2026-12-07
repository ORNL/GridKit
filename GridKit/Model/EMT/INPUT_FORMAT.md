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
  `buses`     | Number of each bus
  `inputs`    | What each input reads: a bus number for its voltage, or `"owner.name"` for a variable or an output of device or bus `owner`. An input left out reads a constant signal (optional)
  `outputs`   | Bus number whose current balance each output is added to (optional)
  `params`    | Model parameters by README `JSON` name
  `mon`       | Monitors by README name, with those of a submodel as `symbol.name` (optional)

A reference `"owner.name"` names device `owner`, or bus number `owner` when
no device has that id. A variable is read in place, and an output through a
signal that the system adds.

## State File

Initial values by bus number and device id: internal variables, inputs that
the case leaves out, outputs that an input reads, and submodels nested by
symbol. A number is a constant. A complex value is the peak phasor, at the
initial time, of a sinusoid at `frequency` [Hz]. An angle that advances at
`frequency` is `[angle, -1]`. Omitted values are zero.

```json
{
  "frequency": 60.0,
  "buses": {"1": {"v": [[7.0, -6.5]]}},
  "devices": {"LD1": {"i": [[-2.5, 1.25]], "z": {"w": [[-0.25, 0.5]]}}, "Y1": {"u": [1.0]}}
}
```
