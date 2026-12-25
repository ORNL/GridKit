# DcLinkControl Model

`DcLinkControl` regulates the voltage of a DC link by the active current of
its converter, and the reactive power by the reactive current. The magnitude
of the current is limited.

## Block Diagram

None.

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$K_{\mathrm{vp}}$ | [p.u./V] | `Kvp` | Voltage proportional gain | Required, positive
$K_{\mathrm{vi}}$ | [p.u./(V s)] | `Kvi` | Voltage integral gain | Required, positive
$K_{\mathrm{qp}}$ | [p.u.] | `Kqp` | Reactive-power proportional gain | Required, positive
$K_{\mathrm{qi}}$ | [p.u./s] | `Kqi` | Reactive-power integral gain | Required, positive
$I^{\max}$ | [p.u.] | `Imax` | Current limit on the system base | Required, positive

### Parameter Validation

```math
K_\mathrm{vp}, K_\mathrm{vi}, K_\mathrm{qp}, K_\mathrm{qi}, I^{\max} > 0
```

### Model Derived Parameters

None.

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$v_+$ | `vpos` | Bus | [V] | Reads the positive rail of the DC link | Adds no current
$v_-$ | `vneg` | Bus | [V] | Reads the negative rail of the DC link | Adds no current
$v^\mathrm{ref}$ | `vref` | Input | [V] | DC-link voltage reference | Scalar
$q$ | `q` | Input | [var] | Reactive power into the network | Scalar
$q^\mathrm{ref}$ | `qref` | Input | [p.u.] | Reactive-power order on the system base | Scalar
$i_p^\mathrm{cmd}$ | `ipcmd` | Output | [p.u.] | Active-current order on the system base | Optional connection
$i_q^\mathrm{cmd}$ | `iqcmd` | Output | [p.u.] | Reactive-current order on the system base | Optional connection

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
$i_p^\mathrm{cmd}$ | [p.u.] | Active-current order |
$i_q^\mathrm{cmd}$ | [p.u.] | Reactive-current order |

### External Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$v_+$ | [V] | Voltage of the positive rail | Bus voltage
$v_-$ | [V] | Voltage of the negative rail | Bus voltage

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$v^\mathrm{ref}$ | [V] | DC-link voltage reference | Signal input
$q$ | [var] | Reactive power into the network | Signal input
$q^\mathrm{ref}$ | [p.u.] | Reactive-power order on the system base | Signal input

## Model Equations

The limit uses the shared [maximum](../../../../../CommonMath.md#maximum).

```math
\begin{aligned}
i_p &= x_v + K_\mathrm{vp}(v_+ - v_- - v^\mathrm{ref}) \\
i_q &= x_q + K_\mathrm{qp}\left(q^\mathrm{ref} - \dfrac{1}{S^\mathrm{base}}q\right) \\
k &= \sqrt{\max\left(1,\; \dfrac{1}{(I^{\max})^2}(i_p^2 + i_q^2)\right)}
\end{aligned}
```

### Internal Equations

#### Differential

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

Supply all signal inputs and outputs, at zero voltage and power error.

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`xv` | [p.u.] | Integral state of the voltage control |
`xq` | [p.u.] | Integral state of the reactive-power control |
`ipcmd` | [p.u.] | Active-current order on the system base |
`iqcmd` | [p.u.] | Reactive-current order on the system base |
