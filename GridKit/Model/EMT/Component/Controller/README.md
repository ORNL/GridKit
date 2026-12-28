# Controller Models

[Controllers](../../../Controller/README.md) connect through scalar signals
and require an Enzyme-enabled build.

## Connections

A [Machine](../Source/Machine/README.md) publishes speed deviation (`speed`)
and field current (`ifd`) and reads mechanical power (`pmech`) and field
voltage (`efd`). For example, `"ports": {"speed": 4, "pmech": 5}` on a
`Tgov1` reads signal 4 and supplies signal 5.

Connect the `vrms` output of a [Pmu](../../Operators/Reference/Pmu/README.md)
to the exciter's `ec` input. Its `p` and `q` outputs can supply `Esst4b`,
and `p` can supply `pelec` on `Ggov1`.

Connect all outputs except the optional `Ieeeg1.pmech_lp` and `Ieeest.output`.
Inputs may stay open except `Ieeest.input` and `Esdc1a.speed` when `Spdmlt`
is enabled.

## Initial Values

Supply one real per-unit value for every [input and output](../../../Controller/README.md#models),
including open ports. `Hygov` also requires `gate`, the gate position on the
turbine base. Each controller initializes its internal states with zero
derivatives. The system checks that the connected values agree and the
equations hold.

For a `Tgov1` with an open `pref` input, the state supplies `speed`, `pref`
and `pmech`. The reference stays at its supplied value until a
[signal event](../../../../../application/EMT/README.md#events) changes it.
