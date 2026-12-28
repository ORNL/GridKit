# CurrentControl Model

`CurrentControl` regulates the inductor currents of a converter on the d and q
axes and limits its modulation signals. The d axis is along the voltage that
the angle of the converter follows, and a positive reactive-current order
delivers reactive power.

## Block Diagram

None.

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$V$ | [V] | `V` | Rated line-to-line RMS voltage | Required, positive
$K_P$ | $[\Omega]$ | `Kp` | Proportional gain | Required, positive
$K_I$ | $[\Omega/\mathrm{s}]$ | `Ki` | Integral gain | Required, positive
$L$ | [H] | `L` | Inductance whose coupling is canceled | Required, positive
$C$ | [F] | `C` | Filter capacitance whose current is added to the orders | Nonnegative, defaults to $0$
$G$ | [S] | `G` | Filter conductance whose current is added to the orders | Nonnegative, defaults to $0$
$T_v$ | [s] | `Tv` | Voltage measurement time constant | Nonnegative, defaults to $0$
$M^{\max}$ | [-] | `Mmax` | Largest modulation signal | Positive, defaults to $1$

### Parameter Validation

```math
\begin{aligned}
V, K_P, K_I, L, M^{\max} &> 0 \\
C, G, T_v &\ge 0
\end{aligned}
```

### Model Derived Parameters

The peak phase current of one per unit on the system power base
$S^\mathrm{sys}$ [VA] is

```math
I_\mathrm{pk} = \sqrt{\dfrac{2}{3}}\,\dfrac{S^\mathrm{sys}}{V}
```

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$v_+$ | `vpos` | Bus | [V] | Reads the positive rail of the DC link | Adds no current
$v_-$ | `vneg` | Bus | [V] | Reads the negative rail of the DC link | Adds no current
$\mathbf{v}_\mathrm{dq}$ | `vdq` | Input | [V] | Voltages beyond the inductor, d then q | Optional connection, $\mathbf{v}_\mathrm{dq} \in \mathbb{R}^2$
$\mathbf{i}_\mathrm{dq}$ | `idq` | Input | [A] | Inductor currents, d then q | Optional connection, $\mathbf{i}_\mathrm{dq} \in \mathbb{R}^2$
$\omega$ | `omega` | Input | [rad/s] | Angular frequency of the axes | Optional connection
$i_p^\mathrm{cmd}$ | `ipcmd` | Input | [p.u.] | Active-current order on the system base | Optional connection
$i_q^\mathrm{cmd}$ | `iqcmd` | Input | [p.u.] | Reactive-current order on the system base | Optional connection
$\mathbf{m}_\mathrm{dq}$ | `mdq` | Output | [-] | Modulation signals, d then q | Optional connection, $\mathbf{m}_\mathrm{dq} \in \mathbb{R}^2$

The orders are those of the current beyond the filter capacitor, whose own
current $C$ and $G$ add.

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
$x_d$, $x_q$ | [V] | Integral states |
$\hat{v}_d$, $\hat{v}_q$ | [V] | Measured voltages | $T_v > 0$

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$\hat{v}_d$, $\hat{v}_q$ | [V] | Measured voltages | $T_v = 0$
$m_d$, $m_q$ | [-] | Modulation signals |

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
$v_d$, $v_q$ | [V] | Voltages beyond the inductor | Signal input
$i_d$, $i_q$ | [A] | Inductor currents | Signal input
$\omega$ | [rad/s] | Angular frequency of the axes | Signal input
$i_p^\mathrm{cmd}$ | [p.u.] | Active-current order on the system base | Signal input
$i_q^\mathrm{cmd}$ | [p.u.] | Reactive-current order on the system base | Signal input

## Model Equations

The current errors $e_d$ and $e_q$ and the converter voltages $u_d$ and $u_q$
that they call for are

```math
\begin{aligned}
e_d &= I_\mathrm{pk}\,i_p^\mathrm{cmd} + G\hat{v}_d - \omega C\hat{v}_q - i_d \\
e_q &= -I_\mathrm{pk}\,i_q^\mathrm{cmd} + G\hat{v}_q + \omega C\hat{v}_d - i_q \\
u_d &= \hat{v}_d - \omega L i_q + K_P e_d + x_d \\
u_q &= \hat{v}_q + \omega L i_d + K_P e_q + x_q
\end{aligned}
```

The modulation signals stay within $M^{\max}$ at a DC-link voltage of at least
$v_\mathrm{mod}$, and $k$ is the share of the voltages that the DC link gives.
The limit uses the shared [maximum](../../../../../CommonMath.md#maximum):

```math
\begin{aligned}
v_\mathrm{mod} &= \sqrt{\text{max}\left((v_+ - v_-)^2,\;
     \dfrac{4}{(M^{\max})^2}(u_d^2 + u_q^2)\right)} \\
k &= \dfrac{1}{v_\mathrm{mod}}(v_+ - v_-)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
0 &= -\dfrac{\mathrm{d}x_d}{\mathrm{d}t} + K_I\left(e_d + \dfrac{1}{K_P}(k - 1)u_d\right) \\
0 &= -\dfrac{\mathrm{d}x_q}{\mathrm{d}t} + K_I\left(e_q + \dfrac{1}{K_P}(k - 1)u_q\right) \\
0 &= -T_v\dfrac{\mathrm{d}\hat{v}_d}{\mathrm{d}t} - \hat{v}_d + v_d \\
0 &= -T_v\dfrac{\mathrm{d}\hat{v}_q}{\mathrm{d}t} - \hat{v}_q + v_q
\end{aligned}
```

The measured voltages are algebraic when $T_v = 0$.

#### Algebraic

```math
\begin{aligned}
0 &= -m_d + \dfrac{2}{v_\mathrm{mod}}u_d \\
0 &= -m_q + \dfrac{2}{v_\mathrm{mod}}u_q
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol | Units | JSON | Description | Default
------ | ----- | ---- | ----------- | -------
$\mathbf{v}_\mathrm{dq}$ | [V] | `vdq` | Voltages beyond the inductor, d then q | Required
$\mathbf{i}_\mathrm{dq}$ | [A] | `idq` | Inductor currents, d then q | Required
$\omega$ | [rad/s] | `omega` | Angular frequency of the axes | Required
$i_p^\mathrm{cmd}$ | [p.u.] | `ipcmd` | Active-current order on the system base | Required
$i_q^\mathrm{cmd}$ | [p.u.] | `iqcmd` | Reactive-current order on the system base | Required
$\mathbf{m}_\mathrm{dq}$ | [-] | `mdq` | Modulation signals, d then q | Required

### Initialization Validation

Supply all signal inputs and `mdq` as constants, at a positive DC-link
voltage. The measured voltages are the inputs, and with zero current errors

```math
\begin{aligned}
x_d &\leftarrow \dfrac{1}{2}(v_+ - v_-)m_d - v_d + \omega L i_q \\
x_q &\leftarrow \dfrac{1}{2}(v_+ - v_-)m_q - v_q - \omega L i_d
\end{aligned}
```

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`xdq` | [V] | Integral states, d then q |
`vf` | [V] | Measured voltages, d then q |
`mdq` | [-] | Modulation signals, d then q | Output, $\mathbf{m}_\mathrm{dq} \in \mathbb{R}^2$
