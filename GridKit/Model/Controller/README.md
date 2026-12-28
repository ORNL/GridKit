# Controller Models

Each controller defines its parameters, initial conditions and residual
equations. The [EMT devices](../EMT/Component/Controller/README.md) connect
the signals, restore the saved operating point and provide monitors and
Jacobians.

## Conventions

- Signals are in per unit. Powers are on the system base, and a controller
  converts them to its own base, `Trate` or `mva`. The `efd` and `ifd` of an
  exciter are on the exciter base.
- `speed` is the deviation from synchronous speed.
- `ec` is the magnitude of the terminal voltage.
- Without a limiter, the `voel` of `Esst1a` and `Esst4b` needs a value above the
  range of its gate, such as 99. The `vuel` of `Esst1a` with `UEL` 2 or 3 and of
  `Esdc1a` with `UEL` 0 or 1 needs one below, such as -99.

## Models

Model | Description | Signal inputs | Signal outputs
----- | ----------- | ------------- | --------------
[`Esdc1a`](../PhasorDynamics/Exciter/ESDC1A/README.md) | IEEE type DC1A excitation system | `ec`, `speed`, `vref`, `vs`, `vuel` | `efd`
[`Esst1a`](Esst1a/README.md) | IEEE type ST1A excitation system | `ec`, `ifd`, `vref`, `vs`, `vuel`, `voel` | `efd`
[`Esst4b`](Esst4b/README.md) | IEEE type ST4B excitation system | `ec`, `p`, `q`, `ifd`, `vref`, `vs`, `vuel`, `voel` | `efd`
[`Exst1Pti`](Exst1Pti/README.md) | Static excitation system | `ec`, `ifd`, `vref`, `vs`, `vuel`, `voel` | `efd`
[`GastPti`](../PhasorDynamics/Governor/GASTPTI/README.md) | Gas turbine governor | `speed`, `pref` | `pmech`
[`Ggov1`](Ggov1/README.md) | General purpose turbine governor | `speed`, `pelec`, `pref`, `paux`, `pmwset` | `pmech`
[`Hygov`](../PhasorDynamics/Governor/HYGOV/README.md) | Hydro turbine governor | `speed`, `pref`, `paux` | `pmech`
[`Ieeeg1`](Ieeeg1/README.md) | IEEE type 1 steam turbine governor | `speed`, `pref`, `paux` | `pmech_hp`, `pmech_lp`
[`Ieeest`](../PhasorDynamics/Stabilizer/IEEEST/README.md) | IEEE power system stabilizer | `input` | `output`
[`Ieeet1`](../PhasorDynamics/Exciter/IEEET1/README.md) | IEEE type 1 excitation system | `ec`, `speed`, `vref`, `vs`, `vuel`, `voel` | `efd`
[`SexsPti`](../PhasorDynamics/Exciter/SEXS-PTI/README.md) | Simplified excitation system | `ec`, `vref`, `vs`, `vuel`, `voel` | `efd`
[`Tgov1`](../PhasorDynamics/Governor/Tgov1/README.md) | Steam turbine governor | `speed`, `pref` | `pmech`

The links to PhasorDynamics describe the same equations with the following
controller-specific conventions.

- An exciter reads the terminal voltage magnitude from `ec`.
- The operating point supplies all references.
- With `Ke` zero, `Ieeet1` and `Esdc1a` need a positive initial `efd`.
- `Esdc1a` can start without a terminal voltage, at a negative speed multiplier
  and while `vuel` sets its gate.
- `Tgov1` has the monitor `pmech`.
- `Hygov` uses the supplied `gate` even when `Rperm` is zero. It accepts a
  nonzero speed deviation and requires `db2` to be zero.
- `Ieeest` requires `Vcl`, `Vcu` and `Tdelay` to be zero and `Lsmin` to be at
  most `Lsmax`. The washout residual is $-\dot{x}_7+(v_6-x_7)/T_6$ for
  $T_6\ne0$ and $v_6-x_7$ for $T_6=0$.
