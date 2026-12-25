# MmcAverage Model

`MmcAverage` represents a modular multilevel converter whose cells stay at
their rated voltage. Its arms insert the fractions that the modulation signals
call for, so the model has no circulating currents, cell voltages or switching.
[Mmc](../Mmc/README.md) represents the cells.

## Block Diagram

None.

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$V_{\mathrm{arm}}$ | [V] | `Varm` | Sum of the cell voltages of an arm | Required, positive
$L_s$ | [H] | `Ls` | Inductance between each leg and the bus |
$R_s$ | [ohm] | `Rs` | Resistance between each leg and the bus |
$L_o$ | [H] | `Lo` | Arm inductance |
$R_o$ | [ohm] | `Ro` | Arm resistance |

### Parameter Validation

```math
\begin{aligned}
V_\mathrm{arm}, L &> 0 \\
R &\ge 0
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
L &= L_s + \dfrac{1}{2}L_o \\
R &= R_s + \dfrac{1}{2}R_o
\end{aligned}
```

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$\mathbf{v}$, $\mathbf{i}$ | `bus` | Bus | [V], [A] | Injects the phase currents | $\mathbf{v}, \mathbf{i} \in \mathbb{R}^3$
$v_+$, $i_+$ | `vpos` | Bus | [V], [A] | Positive rail of the DC link | Scalar
$v_-$, $i_-$ | `vneg` | Bus | [V], [A] | Negative rail of the DC link | Scalar
$\theta$ | `theta` | Input | [rad] | Angle of the d axis | Scalar
$\mathbf{m}_\mathrm{dq}$ | `mdq` | Input | [-] | Modulation signals, d then q | $\mathbf{m}_\mathrm{dq} \in \mathbb{R}^2$
$P_\mathrm{pv}$ | `ppv` | Input | [p.u.] | Photovoltaic power into the cells on the system base | Scalar
$P_\mathrm{ess}$ | `pess` | Input | [p.u.] | Storage power into the cells on the system base | Scalar
$\mathbf{i}$ | `i` | Output | [A] | Phase currents into the bus | Optional connection, $\mathbf{i} \in \mathbb{R}^3$
$\mathbf{i}_\mathrm{dq}$ | `idq` | Output | [A] | Phase currents, d then q | Optional connection, $\mathbf{i}_\mathrm{dq} \in \mathbb{R}^2$
$\mathbf{v}_\mathrm{dq}$ | `vdq` | Output | [V] | Bus voltages, d then q | Optional connection, $\mathbf{v}_\mathrm{dq} \in \mathbb{R}^2$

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
$i_n$ | [A] | Current into the bus of phase $n$ |

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$i_\mathrm{dc}$ | [A] | Current that the positive rail supplies |
$i_d$, $i_q$ | [A] | Phase currents on the d and q axes |
$v_d$, $v_q$ | [V] | Bus voltages on the d and q axes |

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
$P_\mathrm{pv}$ | [p.u.] | Photovoltaic power into the cells on the system base | Signal input
$P_\mathrm{ess}$ | [p.u.] | Storage power into the cells on the system base | Signal input

## Model Equations

With the phase offsets $\gamma_a = 0$, $\gamma_b = -2\pi/3$ and
$\gamma_c = +2\pi/3$, and the system power base $S^\mathrm{base}$ [VA],

```math
\begin{aligned}
e_n &= \dfrac{1}{2}V_\mathrm{arm}\left(m_d\cos(\theta + \gamma_n) - m_q\sin(\theta + \gamma_n)\right),
\quad n \in \{a, b, c\} \\
v_\mathrm{dc} &= v_+ - v_-
\end{aligned}
```

### Internal Equations

#### Differential

```math
0 = -L\dfrac{\mathrm{d}i_n}{\mathrm{d}t} - R i_n + \dfrac{1}{2}(v_+ + v_-) + e_n - v_n
```

#### Algebraic

```math
\begin{aligned}
0 &= \dfrac{1}{V_\mathrm{arm}}\left(-v_\mathrm{dc}\,i_\mathrm{dc}
     + \sum_n\left(\dfrac{1}{2}v_\mathrm{dc} + e_n\right)i_n
     - S^\mathrm{base}(P_\mathrm{pv} + P_\mathrm{ess})\right) \\
0 &= -i_d + \dfrac{2}{3}\sum_n i_n\cos(\theta + \gamma_n) \\
0 &= -i_q - \dfrac{2}{3}\sum_n i_n\sin(\theta + \gamma_n) \\
0 &= -v_d + \dfrac{2}{3}\sum_n v_n\cos(\theta + \gamma_n) \\
0 &= -v_q - \dfrac{2}{3}\sum_n v_n\sin(\theta + \gamma_n)
\end{aligned}
```

### External Equations

```math
\begin{aligned}
\mathbf{i}_d &\leftarrow \mathbf{i} \\
i_+ &\leftarrow -i_\mathrm{dc} \\
i_- &\leftarrow i_\mathrm{dc} - \sum_n i_n
\end{aligned}
```

## Initialization

Supply `theta`, `mdq`, `ppv`, `pess`, `idq` and `vdq` as constants and `i` as
phasors. The DC link must have a positive voltage.

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`i` | [A] | Phase currents into the bus |
`idc` | [A] | Current that the positive rail supplies |
`idq` | [A] | Phase currents, d then q |
`vdq` | [V] | Bus voltages, d then q |
