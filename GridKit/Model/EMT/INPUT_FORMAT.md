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

A signal number has one source and any number of readers. For example,
`"ports": {"bus": 1, "i": 8}` on a `LoadZ` injects current at bus 1 and
publishes that same current on signal 8. The `signals` list is optional.

## State File

The `.state.json` file gives every bus by number and every device by id,
including zero values. Each vector contains either real values
or peak phasors `[re, im]` at the initial time. Phasors require a positive
`frequency` $f$ in Hz. For each phasor $\hat{x}$ the initial value is
$\operatorname{Re}\hat{x}$ and its derivative is $-2\pi f\operatorname{Im}\hat{x}$.

Model | Required initial values
----- | -----------------------
`Bus` | `v`, phase voltages [V]
`LineLumped` | `i12`, conductor currents from bus 1 to bus 2 [A]
`LoadRLC` | `i`, phase currents injected into the bus [A]
`LoadZ` | `i`, phase currents injected into the bus [A]. Supply `q`, their integrals [C], only for [zero poles at DC](Component/Load/LoadZ/README.md#initialization)
`Machine` | `theta`, rotor angle [rad], `omega`, rotor speed [p.u.], `pm`, mechanical power on the system base [p.u.], `efd` and `ifd`, field voltage and current on the exciter base [p.u.], and `i`, phase currents injected into the bus [A]
`Pll` | `theta`, angle [rad], and `omega`, frequency [rad/s]
`Pmu` | `i`, phase currents [A], `vrms`, line-to-line RMS voltage [V], `theta`, angle [rad], `omega`, frequency [rad/s], `p`, active power [W], and `q`, reactive power [var]
`Regca` | `vt`, line-to-line RMS terminal voltage [V], `theta`, its angle [rad], `ipcmd` and `iqcmd`, active- and reactive-current commands on the system base [p.u.], and `i`, phase currents injected into the bus [A]
`Switch` | `i12`, phase currents from bus 1 to bus 2 [A], and `open`, 1 open or 0 closed for each phase
`Transformer` | `i12`, series currents from node 1 to node 2 [p.u. on the transformer rating]
`VoltageSource` | `i`, phase currents injected into the bus [A]
[Controllers](Component/Controller/README.md) | All signal inputs and outputs by port name

Supply each signal input and output under its port name, even when the case
leaves the port open. Real values are constants unless the model specifies
an instantaneous output whose derivative follows from its equations, such as
the angle of a `Pll`. Open inputs are constant. Connected ports must agree on
the supplied values, including the imaginary part of each phasor.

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
