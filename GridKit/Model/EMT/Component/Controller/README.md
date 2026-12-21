# Controller Models

[Mppt](#mppt) supplies the power order for a PV boost stage.
[DcPowerControl](#dcpowercontrol) sets the duty of a DC–DC converter.
[DcLinkControl](#dclinkcontrol) supplies active and reactive current orders to
[CurrentControl](CurrentControl/README.md), which regulates converter current in dq coordinates.

The table includes the shared [controllers](../../../Controller/README.md) as EMT
components. A scalar controller has no bus. Its internal variables are scalars, and
so are its inputs other than the phase voltages `v` and currents `i` of
`Esst4b`. An input of another model reads an internal variable by name.
Each EMT adapter declares its differential states in `tagDifferentiable()`.
These components require an Enzyme-enabled build.

Powers and current commands in per unit use the system power base. Field
current `ifd` uses the exciter base, voltage references use `V`, and rotor
speed uses the system frequency base.

In the state file supply all inputs and all variables listed under
“Read by other models”. The controller recovers the remaining variables.

## Models

Model | Inputs | Read by other models | Ratings
----- | ------ | -------------------- | -------
`DcLinkControl` | `vpos` [V], `vneg` [V], `vref` [V], `q` [var], `qref` | `ipcmd`, `iqcmd` |
`DcPowerControl` | `vlow` [V], `vneg` [V], `i` [A], `pref` | `duty` [-] |
`Esdc1a` | `vt` [V], `omega`, `vref`, `vs`, `vuel` | `efd` | `V` [V]
`Esst1a` | `vt` [V], `ifd`, `vref`, `vs`, `vuel`, `voel` | `efd` | `V` [V]
`Esst4b` | `vt` [V], `v` [V], `i` [A], `ifd`, `vref`, `vs`, `vuel`, `voel` | `efd` | `V` [V], `S` [VA]
`Exst1Pti` | `vt` [V], `ifd`, `vref`, `vs`, `vuel`, `voel` | `efd` | `V` [V]
`GastPti` | `omega`, `pref` | `pmech` | `Trate` [MW]
`Ggov1` | `omega`, `p` [W], `pref`, `paux`, `pmwset` | `pmech` | `Trate` [MW]
`Hygov` | `omega`, `pref`, `paux` | `pmech` | `Trate` [MW]
`Ieeeg1` | `omega`, `pref`, `paux` | `pmech_hp`, `pmech_lp` | `Trate` [MW]
`Ieeest` | `u` | `vss` |
`Ieeet1` | `vt` [V], `omega`, `vref`, `vs`, `vuel`, `voel` | `efd` | `V` [V]
[MmcControl](#mmccontrol) | `vt` [V], `omega` [rad/s], `pref`, `qref`, `vref` [V], `support` | `ipcmd`, `iqcmd` | `V` [V]
`Mppt` | `vpos` [V], `vneg` [V], `i` [A] | `pref` |
`Reeca` | `vt` [V], `p` [W], `q` [var], `qext`, `pfaref` [rad], `pref`, `omega` | `ipcmd`, `iqcmd` | `V` [V], `mva` [MVA]
`Reecb` | `vt` [V], `p` [W], `q` [var], `qext`, `pfaref` [rad], `pref` | `ipcmd`, `iqcmd` | `V` [V], `mva` [MVA]
`Repca` | `v` [V], `p` [W], `q` [var], `omega` [rad/s], `vref`, `pref`, `qref`, `freqref` | `pext`, `qext` | `V` [V], `mva` [MVA]
`SexsPti` | `vt` [V], `vref`, `vs`, `vuel`, `voel` | `efd` | `V` [V]
`Tgov1` | `omega`, `pref` | `pm` | `Trate` [MW]

A signal without units is in per unit. `V` is the rated line-to-line RMS
voltage. Input `qext` of `Reeca` and `Reecb` is a voltage with `QFlag` and
without `VFlag`, and a reactive power otherwise.

The voltage, the powers and the frequency may come from
[Pmu](../../Operators/Reference/Pmu/README.md), and the speed, the field
current and the currents from [Machine](../Source/Machine/README.md).

## MmcControl

[Mmc](../Converter/Mmc/README.md) uses active and reactive current commands
through [CurrentControl](CurrentControl/README.md). Supply the six inputs
in the state file. The controller computes both commands at initialization.
Let $x$ be the frequency deficit in per unit filtered with time constant
`Tf`. The support input $u$ enables frequency and voltage response.

```math
P = P_\mathrm{ref}+u(K_d x+K_i\dot x),\qquad
Q = Q_\mathrm{ref}+uK_v(V_\mathrm{ref}-V_t)/V.
```

The commands divide $P,Q$ by $V_t/V$ with a smooth 0.05 p.u. floor.
A common scale limits the current magnitude to `Imax`. Set `support`
to zero for constant power orders or one to enable the gains `Kd`,
`Ki` [s] and `Kv`.

## Mppt

Connect `vpos`, `vneg` and `i` to the [array](../Source/PvArray/README.md)
terminals and output current. The converter ripple provides the perturbation
for continuous maximum power point tracking. A positive power slope raises
the voltage reference. The voltage PI increases the power drawn by
[DcPowerControl](#dcpowercontrol) when the array voltage exceeds this reference.

With $u=v_+-v_-$, $\Delta v=u-v$ and $\Delta p=ui/S_\mathrm{base}-p$,

```math
\begin{aligned}
0 &= -\dot v + \Delta v/T_p \\
0 &= -\dot p + \Delta p/T_p \\
0 &= -\dot v^\mathrm{ref} + K_m \Delta p\,\Delta v/(\Delta v^2+V_e^2) \\
0 &= -\dot x + K_i (v-v^\mathrm{ref}) \\
0 &= -p^\mathrm{ref} + x + K_p(v-v^\mathrm{ref}).
\end{aligned}
```

Use positive `Tp` [s], `Veps` [V], `Km` [V²/s], `Kp` [p.u./V] and
`Ki` [p.u./(V s)]. The voltage scale `Veps` keeps the slope estimate finite
as ripple vanishes. With constant voltage and power the reference holds.
Initialize `v` and `vref` to $u$, `p` to the array power and `x` to `pref`.

## DcPowerControl

Connect `vlow`, `vneg` and `i` to the low-side terminals and inductor current of
[DcDc](../Converter/DcDc/README.md). Positive power discharges storage.
Increasing the upper switch duty reduces discharge current.

```math
\begin{aligned}
0 &= -\dot p + ((v_\mathrm{low}-v_-)i/S_\mathrm{base}-p)/T_p \\
0 &= -\dot x + (K_i/K_p)(d-x) \\
0 &= -d + \mathrm{clamp}(x+K_p(p-p^\mathrm{ref}),0,1)
\end{aligned}
```

Supply the filter time constant `Tp` [s] and gains `Kp` [p.u.] and
`Ki` [p.u./s]. Initialize `p` from the terminal power and `x` from `duty` ($d$).

## DcLinkControl

Measure the link across `vpos` and `vneg`. Read `q` from the converter's
[Pmu](../../Operators/Reference/Pmu/README.md), positive into the AC grid.
Excess link voltage increases active current into the grid. The current
limit preserves the direction of the two orders.

```math
\begin{aligned}
u_p &= x_v + K_{vp}(v_+-v_--v^\mathrm{ref}) \\
u_q &= x_q + K_{qp}(q^\mathrm{ref}-q/S_\mathrm{base}) \\
a &= \sqrt{\max(1,(u_p^2+u_q^2)/(I^\mathrm{max})^2)} \\
0 &= -\dot x_v + (K_{vi}/K_{vp})(i_p^\mathrm{cmd}-x_v) \\
0 &= -\dot x_q + (K_{qi}/K_{qp})(i_q^\mathrm{cmd}-x_q) \\
0 &= -i_p^\mathrm{cmd} + u_p/a \\
0 &= -i_q^\mathrm{cmd} + u_q/a
\end{aligned}
```

Supply `Kvp` [p.u./V], `Kvi` [p.u./(V s)], `Kqp` [p.u.], `Kqi` [p.u./s]
and `Imax` [p.u.] on the system base. Initialize `xv` and `xq` from
`ipcmd` and `iqcmd`, respectively.

Both models require finite positive parameters and a consistent operating
point. Their PI states track the limited commands for antiwindup. The
limiters use the smooth functions in [CommonMath](../../../../CommonMath.md).
All internal variables in the equations are available as monitors.
