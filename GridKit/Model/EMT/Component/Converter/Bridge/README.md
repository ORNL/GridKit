# Bridge Model

`Bridge` represents a three-phase two-level converter between a DC link and an
LCL filter. The switching functions $\mathbf{s}$ of its legs follow the
modulation signals at angle $\theta$. The currents of $N_p$ identical
converters are injected into the EMT bus, and each converter has its own DC
link.

## Block Diagram

None.

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$N_p$ | [-] | `Np` | Number of identical converters in parallel at the bus, each with its own DC link | Positive integer, default $1$
$R_s$ | [ohm] | `Rs` | Converter-side resistance | Nonnegative
$L_s$ | [H] | `Ls` | Converter-side inductance | Required, positive
$C$ | [F] | `C` | Filter capacitance | Required, positive
$G$ | [S] | `G` | Conductance in parallel with the filter capacitor | Nonnegative
$R_d$ | [ohm] | `Rd` | Damping resistance in series with the filter capacitor | Nonnegative
$R_g$ | [ohm] | `Rg` | Grid-side resistance | Nonnegative
$L_g$ | [H] | `Lg` | Grid-side inductance | Required, positive

### Parameter Validation

```math
\begin{aligned}
N_p &\in \mathbb{Z}_{>0} \\
L_s, L_g, C &> 0 \\
R_s, R_g, R_d, G &\ge 0
\end{aligned}
```

### Model Derived Parameters

None.

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$\mathbf{v}$, $\mathbf{i}_g$ | `bus` | Bus | [V], [A] | Injects the grid-side currents | $\mathbf{v}, \mathbf{i}_g \in \mathbb{R}^3$
$v_+$, $i_+$ | `vpos` | Bus | [V], [A] | Positive rail of the DC link | Scalar
$v_-$, $i_-$ | `vneg` | Bus | [V], [A] | Negative rail of the DC link | Scalar
$\theta$ | `theta` | Input | [rad] | Angle of the d axis | Scalar
$\mathbf{m}_\mathrm{dq}$ | `mdq` | Input | [-] | Modulation signals, d then q | $\mathbf{m}_\mathrm{dq} \in \mathbb{R}^2$
$\mathbf{i}_g$ | `ig` | Output | [A] | Grid-side currents into the bus, of one converter | Optional connection, $\mathbf{i}_g \in \mathbb{R}^3$
$\mathbf{i}_\mathrm{dq}$ | `idq` | Output | [A] | Converter-side currents, d then q | Optional connection, $\mathbf{i}_\mathrm{dq} \in \mathbb{R}^2$
$\mathbf{v}_\mathrm{o,dq}$ | `vodq` | Output | [V] | Capacitor voltages, d then q | Optional connection, $\mathbf{v}_\mathrm{o,dq} \in \mathbb{R}^2$

The angle may come from [Pmu](../../../Operators/Reference/Pmu/README.md) and
the modulation signals from
[CurrentControl](../../Controller/CurrentControl/README.md).

## Submodels

Symbol | Description | Type | Order | JSON | Inputs | Outputs
------ | ----------- | ---- | ----- | ---- | ------ | -------
$\mathbf{p}$ | Pulse-width modulation | [PWM](../../../Operators/Modulation/PWM/README.md) | $0$ | `pwm` | $\mathbb{R}^3$ | $\mathbb{R}^3$

### Submodel Validation

None.

### Submodel Wiring

```math
\mathbf{s} \leftarrow \mathbf{p}[\mathbf{m}]
```

## Model Variables

### Internal Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$i_n$ | [A] | Converter-side current of phase $n$ |
$v_{\mathrm{o},n}$ | [V] | Capacitor voltage of phase $n$ |
$i_{g,n}$ | [A] | Grid-side current of phase $n$ |

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$s_n$ | [-] | Switching function of the upper switch of leg $n$ |
$i_d$, $i_q$ | [A] | Converter-side currents on the d and q axes |
$v_{\mathrm{o},d}$, $v_{\mathrm{o},q}$ | [V] | Capacitor voltages on the d and q axes |

### External Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$\mathbf{v}$ | [V] | Bus voltages of phases a, b and c | Bus voltage
$v_+$ | [V] | Voltage of the positive rail | Bus voltage
$v_-$ | [V] | Voltage of the negative rail | Bus voltage

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$\theta$ | [rad] | Angle of the d axis | Signal input
$\mathbf{m}_\mathrm{dq}$ | [-] | Modulation signals, d then q | Signal input

## Model Equations

With the phase offsets $\gamma_a = 0$, $\gamma_b = -2\pi/3$ and
$\gamma_c = +2\pi/3$,

```math
\begin{aligned}
m_n &= m_d\cos(\theta + \gamma_n) - m_q\sin(\theta + \gamma_n) \\
v_{f,n} &= v_{\mathrm{o},n} + R_d(i_n - i_{g,n}),
\quad n \in \{a, b, c\}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
0 &= -L_s\dfrac{\mathrm{d}i_n}{\mathrm{d}t} - R_s i_n + v_- + s_n(v_+ - v_-) - v_{f,n} \\
0 &= -C\dfrac{\mathrm{d}v_{\mathrm{o},n}}{\mathrm{d}t} - G v_{\mathrm{o},n} + i_n - i_{g,n} \\
0 &= -L_g\dfrac{\mathrm{d}i_{g,n}}{\mathrm{d}t} - R_g i_{g,n} + v_{f,n} - v_n
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
0 &= -s_n + p_n(\mathbf{m}, t) \\
0 &= -i_d + \dfrac{2}{3}\sum_n i_n\cos(\theta + \gamma_n) \\
0 &= -i_q - \dfrac{2}{3}\sum_n i_n\sin(\theta + \gamma_n) \\
0 &= -v_{\mathrm{o},d} + \dfrac{2}{3}\sum_n v_{\mathrm{o},n}\cos(\theta + \gamma_n) \\
0 &= -v_{\mathrm{o},q} - \dfrac{2}{3}\sum_n v_{\mathrm{o},n}\sin(\theta + \gamma_n)
\end{aligned}
```

### External Equations

The converter is device $d$ of the [bus current balance](../../../Bus/README.md#model-equations):

```math
\begin{aligned}
\mathbf{i}_d &\leftarrow N_p\,\mathbf{i}_g \\
i_+ &\leftarrow -\sum_n s_n i_n \\
i_- &\leftarrow -\sum_n (1 - s_n) i_n
\end{aligned}
```

## Initialization

Supply `theta`, `mdq`, `idq` and `vodq` as constants, and `i`, `vo` and `ig` as
phasors. The switching functions at the initial time set the slope of `i` and
the currents that the rails must balance.

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`i` | [A] | Converter-side currents |
`vo` | [V] | Capacitor voltages |
`ig` | [A] | Grid-side currents into the bus, of one converter |
`s` | [-] | Switching function of the upper switch of each leg |
`idq` | [A] | Converter-side currents, d then q |
`vodq` | [V] | Capacitor voltages, d then q |
