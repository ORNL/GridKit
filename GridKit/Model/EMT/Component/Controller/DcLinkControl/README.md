# DcLinkControl Model

`DcLinkControl` regulates the voltage of a DC link by the active current of
its converter, and the reactive power by the reactive current. The magnitude
of the current is limited.

## Block Diagram

None.

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$K_\mathrm{vp}$ | [p.u./V] | `Kvp` | Voltage proportional gain | Required, positive
$K_\mathrm{vi}$ | [p.u./(V s)] | `Kvi` | Voltage integral gain | Required, positive
$K_\mathrm{qp}$ | [p.u.] | `Kqp` | Reactive-power proportional gain | Required, positive
$K_\mathrm{qi}$ | [p.u./s] | `Kqi` | Reactive-power integral gain | Required, positive
$I^{\max}$ | [p.u.] | `Imax` | Current limit on the system base | Required, positive

### Parameter Validation

```math
\begin{aligned}
K_\mathrm{vp}, K_\mathrm{vi} &> 0 \\
K_\mathrm{qp}, K_\mathrm{qi} &> 0 \\
I^{\max} &> 0
\end{aligned}
```

### Model Derived Parameters

None.

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$v_+$ | `vpos` | Bus | [V] | Reads the positive rail of the DC link | Adds no current
$v_-$ | `vneg` | Bus | [V] | Reads the negative rail of the DC link | Adds no current
$v^\mathrm{ref}$ | `vref` | Input | [V] | DC-link voltage reference | Optional connection
$q$ | `q` | Input | [p.u.] | Reactive power into the network on the system base | Optional connection
$q^\mathrm{ref}$ | `qref` | Input | [p.u.] | Reactive-power order on the system base | Optional connection
$i_p^\mathrm{cmd}$ | `ipcmd` | Output | [p.u.] | Active-current order on the system base | Optional connection
$i_q^\mathrm{cmd}$ | `iqcmd` | Output | [p.u.] | Reactive-current order on the system base | Optional connection

The reactive power may come from [Pmu](../../../Operators/Reference/Pmu/README.md).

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
$x_v$ | [p.u.] | Integral state of the voltage control |
$x_q$ | [p.u.] | Integral state of the reactive-power control |

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$i_p^\mathrm{cmd}$ | [p.u.] | Active-current order on the system base |
$i_q^\mathrm{cmd}$ | [p.u.] | Reactive-current order on the system base |

### External Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$v_+$ | [V] | Voltage of the positive rail | A residual uses $\mathrm{d}v_+/\mathrm{d}t$
$v_-$ | [V] | Voltage of the negative rail | A residual uses $\mathrm{d}v_-/\mathrm{d}t$

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$v_+$ | [V] | Voltage of the positive rail | No residual uses $\mathrm{d}v_+/\mathrm{d}t$
$v_-$ | [V] | Voltage of the negative rail | No residual uses $\mathrm{d}v_-/\mathrm{d}t$
$v^\mathrm{ref}$ | [V] | DC-link voltage reference | Signal input
$q$ | [p.u.] | Reactive power into the network on the system base | Signal input
$q^\mathrm{ref}$ | [p.u.] | Reactive-power order on the system base | Signal input

## Model Equations

The orders before the limit and the factor $k$ by which their magnitude
exceeds it, with the shared [maximum](../../../../../CommonMath.md#maximum),
are

```math
\begin{aligned}
i_p &= x_v + K_\mathrm{vp}(v_+ - v_- - v^\mathrm{ref}) \\
i_q &= x_q + K_\mathrm{qp}(q^\mathrm{ref} - q) \\
k &= \sqrt{\text{max}\left(1,\; \dfrac{1}{(I^{\max})^2}(i_p^2 + i_q^2)\right)}
\end{aligned}
```

### Internal Equations

#### Differential

The integral states follow the limited orders:

```math
\begin{aligned}
0 &= -\dfrac{\mathrm{d}x_v}{\mathrm{d}t} + \dfrac{K_\mathrm{vi}}{K_\mathrm{vp}}(i_p^\mathrm{cmd} - x_v) \\
0 &= -\dfrac{\mathrm{d}x_q}{\mathrm{d}t} + \dfrac{K_\mathrm{qi}}{K_\mathrm{qp}}(i_q^\mathrm{cmd} - x_q)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
0 &= -i_p^\mathrm{cmd} + \dfrac{1}{k}i_p \\
0 &= -i_q^\mathrm{cmd} + \dfrac{1}{k}i_q
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol | Units | JSON | Description | Default
------ | ----- | ---- | ----------- | -------
$v^\mathrm{ref}$ | [V] | `vref` | DC-link voltage reference | Required
$q$ | [p.u.] | `q` | Reactive power into the network on the system base | Required
$q^\mathrm{ref}$ | [p.u.] | `qref` | Reactive-power order on the system base | Required
$i_p^\mathrm{cmd}$ | [p.u.] | `ipcmd` | Active-current order on the system base | Required
$i_q^\mathrm{cmd}$ | [p.u.] | `iqcmd` | Reactive-current order on the system base | Required

### Initialization Validation

Supply all signal inputs, `ipcmd` and `iqcmd` as constants. The integral
states start at the orders, so the voltage and the reactive power must equal
their references.

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`xv` | [p.u.] | Integral state of the voltage control |
`xq` | [p.u.] | Integral state of the reactive-power control |
`ipcmd` | [p.u.] | Active-current order on the system base | Output
`iqcmd` | [p.u.] | Reactive-current order on the system base | Output
