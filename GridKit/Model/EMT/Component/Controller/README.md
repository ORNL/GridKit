# Controller Models

Controller models are the [controllers](../../../Controller/README.md) as EMT
components. A controller has no bus. Its inputs and internal variables are
scalars, and an input of another model reads an internal variable by name.
Each EMT adapter declares its differential states in `tagDifferentiable()`.
These components require an Enzyme-enabled build.

A signal is in SI units or in per unit. A power or a current in per unit is on
the system power base, a voltage reference on `V`, and a rotor speed on the
system frequency base.

In the state file supply all inputs and all variables listed under
“Read by other models”. The controller recovers the remaining variables.

## Models

Model | Inputs | Read by other models | Ratings
----- | ------ | -------------------- | -------
`Esdc1a` | `vt` [V], `omega`, `vref`, `vs`, `vuel` | `efd` | `V` [V]
`GastPti` | `omega`, `pref` | `pmech` | `Trate` [MW]
`Hygov` | `omega`, `pref`, `paux` | `pmech` | `Trate` [MW]
`Ieeest` | `u` | `vss` |
`Ieeet1` | `vt` [V], `omega`, `vref`, `vs`, `vuel`, `voel` | `efd` | `V` [V]
`Reecb` | `vt` [V], `p` [W], `q` [var], `qext`, `pfaref` [rad], `pref` | `ipcmd`, `iqcmd` | `V` [V], `mva` [MVA]
`Repca` | `v` [V], `p` [W], `q` [var], `omega` [rad/s], `vref`, `pref`, `qref`, `freqref` | `pext`, `qext` | `V` [V], `mva` [MVA]
`SexsPti` | `vt` [V], `vref`, `vs`, `vuel`, `voel` | `efd` | `V` [V]
`Tgov1` | `omega`, `pref` | `pm` | `Trate` [MW]

A signal without units is in per unit. `V` is the rated line-to-line RMS
voltage. Input `qext` of `Reecb` is a voltage with `QFlag` and without `VFlag`,
and a reactive power otherwise.

The voltage, the powers and the frequency may come from
[Pmu](../../Operators/Reference/Pmu/README.md), and the speed from
[Machine](../Source/Machine/README.md).
