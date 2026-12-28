# Controller Models

All EMT controllers require an Enzyme-enabled build. The
[shared controllers](../../../Controller/README.md) use scalar signals.
Converter controls also use d–q pairs and can measure DC bus voltages
without injecting current.

## Connections

A [Machine](../Source/Machine/README.md) publishes speed deviation (`speed`)
and field current (`ifd`) and reads mechanical power (`pmech`) and field
voltage (`efd`). For example, `"ports": {"speed": 4, "pmech": 5}` on a
`Tgov1` reads signal 4 and supplies signal 5.

Connect the `vrms` output of a [Pmu](../../Operators/Reference/Pmu/README.md)
to the exciter's `ec` input. Its `p` and `q` outputs can supply `Esst4b`,
and `p` can supply `pelec` on `Ggov1`.

Connect the governor's `pmech` (`pmech_hp` for `Ieeeg1`) and the exciter's
`efd`. Other controller outputs are optional. Connect `Ieeest.input` and,
when `Spdmlt` is enabled, `Esdc1a.speed`.

For a renewable plant, connect the `Pmu` measurements as follows.

Measurement | `Repca` | `Reeca` or `Reecb` | [Regca](../Converter/Regca/README.md)
----------- | ------- | ------------------ | -----
`vrms` | `v` | `vt` | `vt`
`theta` | | | `theta`
`p` | `p` | `pe` |
`q` | `q` | `qgen` |
`freq` | `freq` | |

`Repca` requires `v`, `p` and `q`. `Reeca` and `Reecb` require `vt`. `Regca`
requires `theta`. Connect the plant controller's `qext` to the electrical
controller's `qext` and, with `Freqflag` enabled, `pext` to `pref`. Connect
the electrical controller's `ipcmd` and `iqcmd` to `Regca`. Its `i` output
supplies the three phase currents to the `Pmu`.

### Converter controls

[CurrentControl](CurrentControl/README.md#initial-values) sends `mdq` to
[Bridge](../Converter/Bridge/README.md), [Mmc](../Converter/Mmc/README.md)
or [MmcAverage](../Converter/MmcAverage/README.md). Connect `idq` to `idq`.
For `vdq`, use `Bridge.vodq` or the MMC's `vdq`. Each d–q pair uses one
signal number, with the d component first.

[DcLinkControl](DcLinkControl/README.md#initial-values) or
[MmcControl](MmcControl/README.md#initial-values) supplies `ipcmd` and `iqcmd`.
[DcPowerControl](DcPowerControl/README.md#initial-values) sets the duty ratio
of [DcDc](../Converter/DcDc/README.md). [Mppt](Mppt/README.md#initial-values)
can supply its power reference.

## Initial Values

Supply real constants for every input and output, including open ports.
The [shared controllers](../../../Controller/README.md#models) use one
value per signal. `Hygov` also requires the gate position on the turbine
base, `gate`. For converter controls, use the signal widths in the linked
initial value tables.

For a `Tgov1` with an open `pref` input, the state supplies `speed`, `pref`
and `pmech`. The reference stays at its supplied value until a
[signal event](../../../../../application/EMT/README.md#events) changes it.
