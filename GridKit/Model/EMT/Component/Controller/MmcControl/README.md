# MmcControl Model

`MmcControl` gives the current orders for an active and a reactive power, with
support of the frequency and the voltage of the network. The magnitude of the
current is limited.

## Block Diagram

None.

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$I^{\max}$ | [p.u.] | `Imax` | Current limit on the system base | Required, positive
$T_f$ | [s] | `Tf` | Frequency measurement time constant | Required, positive
$K_D$ | [p.u.] | `Kd` | Damping gain | Nonnegative, defaults to $0$
$K_I$ | [s] | `Ki` | Inertia gain | Nonnegative, defaults to $0$
$K_V$ | [p.u.] | `Kv` | Voltage support gain | Nonnegative, defaults to $0$

### Parameter Validation

```math
\begin{aligned}
I^{\max}, T_f &> 0 \\
K_D, K_I, K_V &\ge 0
\end{aligned}
```

### Model Derived Parameters

With the system frequency $f^\mathrm{sys}$ [Hz],

```math
\omega^\mathrm{sys} = 2\pi f^\mathrm{sys}
```

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$V_t$ | `vt` | Input | [p.u.] | Terminal voltage magnitude | Optional connection
$\omega$ | `omega` | Input | [rad/s] | Angular frequency of the terminal voltage | Optional connection
$p^\mathrm{ref}$ | `pref` | Input | [p.u.] | Active-power order on the system base | Optional connection
$q^\mathrm{ref}$ | `qref` | Input | [p.u.] | Reactive-power order on the system base | Optional connection
$V^\mathrm{ref}$ | `vref` | Input | [p.u.] | Voltage reference | Optional connection
$s$ | `support` | Input | [-] | Share of the frequency and voltage support | Optional connection, $1$ for all of it and $0$ for none
$i_p^\mathrm{cmd}$ | `ipcmd` | Output | [p.u.] | Active-current order on the system base | Optional connection
$i_q^\mathrm{cmd}$ | `iqcmd` | Output | [p.u.] | Reactive-current order on the system base | Optional connection

The voltage and the frequency may come from
[Pmu](../../../Operators/Reference/Pmu/README.md).

## Submodels

None.

### Submodel Validation

None.

### Submodel Wiring

None.

## Model Variables

### Internal Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$\Delta f$ | [p.u.] | Measured frequency below the system frequency |

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$i_p^\mathrm{cmd}$ | [p.u.] | Active-current order on the system base |
$i_q^\mathrm{cmd}$ | [p.u.] | Reactive-current order on the system base |

### External Variables

#### Differential

None.

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$V_t$ | [p.u.] | Terminal voltage magnitude | Signal input
$\omega$ | [rad/s] | Angular frequency of the terminal voltage | Signal input
$p^\mathrm{ref}$ | [p.u.] | Active-power order on the system base | Signal input
$q^\mathrm{ref}$ | [p.u.] | Reactive-power order on the system base | Signal input
$V^\mathrm{ref}$ | [p.u.] | Voltage reference | Signal input
$s$ | [-] | Share of the frequency and voltage support | Signal input

## Model Equations

The powers with their support and the voltage $v$ that divides them, which
keeps the current within its limit, are

```math
\begin{aligned}
r &= \dfrac{1}{T_f}\left(1 - \dfrac{1}{\omega^\mathrm{sys}}\omega - \Delta f\right) \\
p &= p^\mathrm{ref} + s(K_D\,\Delta f + K_I r) \\
q &= q^\mathrm{ref} + s K_V(V^\mathrm{ref} - V_t) \\
v &= \sqrt{\text{max}\left(\text{max}(V_t, 0.05)^2,\;
     \dfrac{1}{(I^{\max})^2}(p^2 + q^2)\right)}
\end{aligned}
```

with the shared [maximum](../../../../../CommonMath.md#maximum).

### Internal Equations

#### Differential

```math
0 = -\dfrac{\mathrm{d}\Delta f}{\mathrm{d}t} + r
```

#### Algebraic

```math
\begin{aligned}
0 &= -i_p^\mathrm{cmd} + \dfrac{1}{v}p \\
0 &= -i_q^\mathrm{cmd} + \dfrac{1}{v}q
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol | Units | JSON | Description | Default
------ | ----- | ---- | ----------- | -------
$V_t$ | [p.u.] | `vt` | Terminal voltage magnitude | Required
$\omega$ | [rad/s] | `omega` | Angular frequency of the terminal voltage | Required
$p^\mathrm{ref}$ | [p.u.] | `pref` | Active-power order on the system base | Required
$q^\mathrm{ref}$ | [p.u.] | `qref` | Reactive-power order on the system base | Required
$V^\mathrm{ref}$ | [p.u.] | `vref` | Voltage reference | Required
$s$ | [-] | `support` | Share of the frequency and voltage support | Required
$i_p^\mathrm{cmd}$ | [p.u.] | `ipcmd` | Active-current order on the system base | Required
$i_q^\mathrm{cmd}$ | [p.u.] | `iqcmd` | Reactive-current order on the system base | Required

### Initialization Validation

Supply all signal inputs, `ipcmd` and `iqcmd` as constants. The orders must
satisfy the internal equations with the measured frequency at rest.

```math
\Delta f \leftarrow 1 - \dfrac{1}{\omega^\mathrm{sys}}\omega
```

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`df` | [p.u.] | Measured frequency below the system frequency |
`ipcmd` | [p.u.] | Active-current order on the system base | Output
`iqcmd` | [p.u.] | Reactive-current order on the system base | Output
