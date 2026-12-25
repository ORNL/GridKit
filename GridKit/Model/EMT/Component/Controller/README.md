# Controller Models

Controller models are the [controllers](../../../Controller/README.md) as EMT
components, and the converter controls
[CurrentControl](CurrentControl/README.md),
[DcLinkControl](DcLinkControl/README.md),
[DcPowerControl](DcPowerControl/README.md),
[MmcControl](MmcControl/README.md) and [Mppt](Mppt/README.md). Their internal
variables are scalars, and so are their signal inputs, other than the phase
currents `i` of `Esst4b` and the variables of `CurrentControl` on the d and q
axes. `Esst4b` reads the voltage of a three-phase bus, and the controls of a DC
link those of its rails. No controller adds current to a bus. Each EMT adapter
declares its differential states in `tagDifferentiable()`. These components
require an Enzyme-enabled build.

A port takes a bus or signal number. For example,
`"ports": {"omega": 4, "pm": 5}` on a `Tgov1` reads the speed on signal 4 and
publishes the mechanical power on signal 5. Every internal variable can be
monitored by its name.

Powers and current commands in per unit use the system power base. Field
current `ifd` uses the exciter base and rotor speed uses the system
frequency base.

In the state file supply all signal inputs and outputs. The controller
recovers the remaining variables, and reads the initial voltages of its
buses.

## Models

Model | Bus | Signal inputs | Signal outputs | Ratings
----- | --- | ------------- | -------------- | -------
`CurrentControl` | `vpos`, `vneg` | `vdq` [V], `idq` [A], `omega` [rad/s], `ipcmd`, `iqcmd` | `mdq` | `V` [V]
`DcLinkControl` | `vpos`, `vneg` | `vref` [V], `q` [var], `qref` | `ipcmd`, `iqcmd` |
`DcPowerControl` | `vlow`, `vneg` | `i` [A], `pref` | `duty` |
`Esdc1a` | | `vt` [V], `omega`, `vref`, `vs`, `vuel` | `efd` | `V` [V]
`Esst1a` | | `vt` [V], `ifd`, `vref`, `vs`, `vuel`, `voel` | `efd` | `V` [V]
`Esst4b` | `bus` | `vt` [V], `i` [A], `ifd`, `vref`, `vs`, `vuel`, `voel` | `efd` | `V` [V], `S` [VA]
`Exst1Pti` | | `vt` [V], `ifd`, `vref`, `vs`, `vuel`, `voel` | `efd` | `V` [V]
`GastPti` | | `omega`, `pref` | `pmech` | `Trate` [MW]
`Ggov1` | | `omega`, `p` [W], `pref`, `paux`, `pmwset` | `pmech` | `Trate` [MW]
`Hygov` | | `omega`, `pref`, `paux` | `pmech` | `Trate` [MW]
`Ieeeg1` | | `omega`, `pref`, `paux` | `pmech_hp`, `pmech_lp` | `Trate` [MW]
`Ieeest` | | `u` | `vss` |
`Ieeet1` | | `vt` [V], `omega`, `vref`, `vs`, `vuel`, `voel` | `efd` | `V` [V]
`MmcControl` | | `vt` [V], `omega` [rad/s], `pref`, `qref`, `vref` [V], `support` | `ipcmd`, `iqcmd` | `V` [V]
`Mppt` | `vpos`, `vneg` | `i` [A] | `pref` |
`Reeca` | | `vt` [V], `p` [W], `q` [var], `qext`, `pfaref` [rad], `pref`, `omega` | `ipcmd`, `iqcmd` | `V` [V], `mva` [MVA]
`Reecb` | | `vt` [V], `p` [W], `q` [var], `qext`, `pfaref` [rad], `pref` | `ipcmd`, `iqcmd` | `V` [V], `mva` [MVA]
`Repca` | | `v` [V], `p` [W], `q` [var], `omega` [rad/s], `vref`, `pref`, `qref`, `freqref` | `pext`, `qext` | `V` [V], `mva` [MVA]
`SexsPti` | | `vt` [V], `vref`, `vs`, `vuel`, `voel` | `efd` | `V` [V]
`Tgov1` | | `omega`, `pref` | `pm` | `Trate` [MW]

A signal without units is in per unit. `V` is the rated line-to-line RMS
voltage. Input `qext` of `Reeca` and `Reecb` is a voltage with `QFlag` and
without `VFlag`, and a reactive power otherwise.

The voltage, the powers and the frequency may come from
[Pmu](../../Operators/Reference/Pmu/README.md), and the speed, the field
current and the currents from [Machine](../Source/Machine/README.md).
