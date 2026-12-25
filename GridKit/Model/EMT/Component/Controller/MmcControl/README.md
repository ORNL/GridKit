# MmcControl Model

`MmcControl` gives the current orders for an active and a reactive power, with
support of the frequency and the voltage of the network. The magnitude of the
current is limited.

## Block Diagram

None.

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$V$ | [V] | `V` | Rated line-to-line RMS voltage | Required, positive
$I^{\max}$ | [p.u.] | `Imax` | Current limit on the system base | Required, positive
$T_f$ | [s] | `Tf` | Frequency measurement time constant | Required, positive
$K_D$ | [p.u.] | `Kd` | Damping gain | Nonnegative
$K_I$ | [s] | `Ki` | Inertia gain | Nonnegative
$K_V$ | [p.u.] | `Kv` | Voltage support gain | Nonnegative

### Parameter Validation

```math
\begin{aligned}
V, I^{\max}, T_f &> 0 \\
K_D, K_I, K_V &\ge 0
\end{aligned}
```

### Model Derived Parameters

None.

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$V_t$ | `vt` | Input | [V] | Line-to-line RMS voltage | Scalar
$\omega$ | `omega` | Input | [rad/s] | Angular frequency | Scalar
$p^\mathrm{ref}$ | `pref` | Input | [p.u.] | Active-power order on the system base | Scalar
$q^\mathrm{ref}$ | `qref` | Input | [p.u.] | Reactive-power order on the system base | Scalar
$V^\mathrm{ref}$ | `vref` | Input | [V] | Voltage reference | Scalar
$s$ | `support` | Input | [-] | Share of the frequency and voltage support | One for full support, zero for none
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
$\Delta f$ | [p.u.] | Measured frequency below the system base |

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$i_p^\mathrm{cmd}$ | [p.u.] | Active-current order |
$i_q^\mathrm{cmd}$ | [p.u.] | Reactive-current order |

### External Variables

#### Differential

None.

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$V_t$ | [V] | Line-to-line RMS voltage | Signal input
$\omega$ | [rad/s] | Angular frequency | Signal input
$p^\mathrm{ref}$ | [p.u.] | Active-power order on the system base | Signal input
$q^\mathrm{ref}$ | [p.u.] | Reactive-power order on the system base | Signal input
$V^\mathrm{ref}$ | [V] | Voltage reference | Signal input
$s$ | [-] | Share of the frequency and voltage support | Signal input

## Model Equations

The limits use the shared [maximum](../../../../../CommonMath.md#maximum).

```math
\begin{aligned}
r &= \dfrac{1}{T_f}\left(1 - \dfrac{\omega}{2\pi f^\mathrm{base}} - \Delta f\right) \\
p &= p^\mathrm{ref} + s(K_D\,\Delta f + K_I r) \\
q &= q^\mathrm{ref} + s\,\dfrac{K_V}{V}(V^\mathrm{ref} - V_t) \\
v &= \sqrt{\max\left(\max\left(\dfrac{1}{V}V_t,\; 0.05\right)^2,\;
     \dfrac{1}{(I^{\max})^2}(p^2 + q^2)\right)}
\end{aligned}
```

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

Supply all signal inputs and outputs as constants that satisfy the equations.

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`df` | [p.u.] | Measured frequency below the system base |
`ipcmd` | [p.u.] | Active-current order on the system base |
`iqcmd` | [p.u.] | Reactive-current order on the system base |
