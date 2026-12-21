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

Supply every bus by number and every device by id, including zero values.
Both ends of a connection must agree. Each vector contains either constants
or peak phasors `[re, im]` at the initial time. Phasors require a positive
`frequency` $f$ in Hz. For each phasor $\hat{x}$ the initial value is
$\operatorname{Re}\hat{x}$ and its derivative is $-2\pi f\operatorname{Im}\hat{x}$.

Supply angles in radians as real numbers. The model sets the angle derivative from the angular frequency.

Model | Required initial values
----- | -----------------------
`Bus` | `v`, phase voltages [V]
`LineDistributed` | `i_ref1` and `i_ref2`, reflected conductor currents at terminals 1 and 2 [A]
`LineLumped` | `i12`, conductor currents from bus 1 to bus 2 [A]
`LoadZ` | `i`, phase currents injected into the bus [A]
`Signal` | `s`, signal values
`VectorFit` | `u` and `y`, input and output vectors, including unconnected ports
`VoltageSource` | `i`, phase currents injected into the bus [A]
[PvArray](Component/Source/PvArray/README.md) | `irradiance`, relative to reference irradiance [p.u.]
`Pll` | `v`, `theta`, `omega`
`Pmu` | `v`, `i`, `vrms`, `theta`, `omega`, `p`, `q`
`Switch` | `i12`, `open` (0 closed, 1 open per phase)
[LoadPQ](Component/Load/LoadPQ/README.md) | `i`, phase currents injected into the bus [A]
`LoadRLC` | `i`, phase currents injected into the bus [A]
`Machine` | `theta`, `omega`, `pm`, `efd`, `i`, `id`, `iq`, `i0`, `ifd`, `i1d`, `i1q`, `i2q`, `te`
`Transformer` | `i1`, `i2`, `e1`, `e2`, `im1`, `im2`, `iw1`, `iw2`
`Park` | `abc`, `theta`, `dq`, `axis`
[Bridge](Component/Converter/Bridge/README.md) | `i`, `vo`, `ig`, `theta`, `mdq`
[CurrentControl](Component/Controller/CurrentControl/README.md) | `vpos`, `vneg`, `vdq`, `idq`, `omega`, `axis`, `ip`, `iq`, `mdq`
[DcDc](Component/Converter/DcDc/README.md) | `i`, `duty`
[Mmc](Component/Converter/Mmc/README.md) | `i`, `theta`, `mdq`, `ppv`, `pess`
`Regca` | `vt`, `theta`, `ipcmd`, `iqcmd`, `i`
[Controllers](Component/Controller/README.md) | All inputs and the variables listed under “Read by other models”

An input left out of the case requires constants. The parent device
initializes its submodels. For a 2 Ω load and an operator of gain 0.5 S
injecting at the same bus, a consistent state is

```json
{
  "frequency": 60.0,
  "buses": {"1": {"v": [[2.0, -1.0]]}},
  "devices": {
    "LD1": {"i": [[-1.0, 0.5]]},
    "Y1": {"u": [[2.0, -1.0]], "y": [[1.0, -0.5]]}
  }
}
```
