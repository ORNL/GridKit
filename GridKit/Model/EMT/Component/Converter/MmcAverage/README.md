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
$V_\mathrm{arm}$ | [V] | `Varm` | Sum of the cell voltages of an arm | Required, positive
$L_s$ | [H] | `Ls` | Inductance between each leg and the bus | Defaults to $0$
$R_s$ | $[\Omega]$ | `Rs` | Resistance between each leg and the bus | Defaults to $0$
$L_o$ | [H] | `Lo` | Arm inductance | Defaults to $0$
$R_o$ | $[\Omega]$ | `Ro` | Arm resistance | Defaults to $0$

### Parameter Validation

```math
\begin{aligned}
V_\mathrm{arm} &> 0 \\
L &> 0 \\
R &\ge 0
\end{aligned}
```

### Model Derived Parameters

The two arms of a leg are in parallel for the phase current:

```math
\begin{aligned}
L &= L_s + \dfrac{1}{2}L_o \\
R &= R_s + \dfrac{1}{2}R_o
\end{aligned}
```

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$\mathbf{v}$, $\mathbf{i}$ | `bus` | Bus | [V], [A] | Injects the converter current, phases a, b and c | $\mathbf{v}, \mathbf{i} \in \mathbb{R}^3$
$v_+$, $i_+$ | `vpos` | Bus | [V], [A] | Positive rail of the DC link | Scalar
$v_-$, $i_-$ | `vneg` | Bus | [V], [A] | Negative rail of the DC link | Scalar
$\theta$ | `theta` | Input | [rad] | Angle of the d axis | Optional connection
$\mathbf{m}_\mathrm{dq}$ | `mdq` | Input | [-] | Modulation signals, d then q | Optional connection, $\mathbf{m}_\mathrm{dq} \in \mathbb{R}^2$
$P_\mathrm{pv}$ | `ppv` | Input | [p.u.] | Photovoltaic power into the cells on the system base | Optional connection
$P_\mathrm{ess}$ | `pess` | Input | [p.u.] | Storage power into the cells on the system base | Optional connection
$\mathbf{i}$ | `i` | Output | [A] | Current injection into the bus | Optional connection, $\mathbf{i} \in \mathbb{R}^3$
$\mathbf{i}_\mathrm{dq}$ | `idq` | Output | [A] | Phase currents, d then q | Optional connection, $\mathbf{i}_\mathrm{dq} \in \mathbb{R}^2$
$\mathbf{v}_\mathrm{dq}$ | `vdq` | Output | [V] | Bus voltages, d then q | Optional connection, $\mathbf{v}_\mathrm{dq} \in \mathbb{R}^2$

The angle may come from [Pmu](../../../Operators/Reference/Pmu/README.md) and
the modulation signals from
[CurrentControl](../../Controller/CurrentControl/README.md).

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
$i_n$ | [A] | Current injection into the bus |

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
$v_n$ | [V] | Bus phase voltage | A residual uses $\mathrm{d}v_n/\mathrm{d}t$
$v_+$ | [V] | Voltage of the positive rail | A residual uses $\mathrm{d}v_+/\mathrm{d}t$
$v_-$ | [V] | Voltage of the negative rail | A residual uses $\mathrm{d}v_-/\mathrm{d}t$

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$v_n$ | [V] | Bus phase voltage | No residual uses $\mathrm{d}v_n/\mathrm{d}t$
$v_+$ | [V] | Voltage of the positive rail | No residual uses $\mathrm{d}v_+/\mathrm{d}t$
$v_-$ | [V] | Voltage of the negative rail | No residual uses $\mathrm{d}v_-/\mathrm{d}t$
$\theta$ | [rad] | Angle of the d axis | Signal input
$m_d$, $m_q$ | [-] | Modulation signals on the d and q axes | Signal input
$P_\mathrm{pv}$ | [p.u.] | Photovoltaic power into the cells on the system base | Signal input
$P_\mathrm{ess}$ | [p.u.] | Storage power into the cells on the system base | Signal input

## Model Equations

With the phase offsets $\gamma_a = 0$, $\gamma_b = -2\pi/3$ and
$\gamma_c = +2\pi/3$, the voltage of the DC link and the voltage of each leg
from the midpoint of the rails are

```math
\begin{aligned}
v_\mathrm{dc} &= v_+ - v_- \\
e_n &= \dfrac{1}{2}V_\mathrm{arm}\left(m_d\cos(\theta + \gamma_n) - m_q\sin(\theta + \gamma_n)\right),
\quad n \in \{a, b, c\}
\end{aligned}
```

### Internal Equations

#### Differential

```math
0 = -\dfrac{\mathrm{d}i_n}{\mathrm{d}t}
    + \dfrac{1}{L}\left(\dfrac{1}{2}(v_+ + v_-) + e_n - v_n - R i_n\right)
```

#### Algebraic

With the system power base $S^\mathrm{sys}$ [VA],

```math
\begin{aligned}
0 &= \dfrac{1}{V_\mathrm{arm}}\left(-v_\mathrm{dc}\,i_\mathrm{dc}
     + \sum_n\left(\dfrac{1}{2}v_\mathrm{dc} + e_n\right)i_n
     - S^\mathrm{sys}(P_\mathrm{pv} + P_\mathrm{ess})\right) \\
0 &= -i_d + \dfrac{2}{3}\sum_n i_n\cos(\theta + \gamma_n) \\
0 &= -i_q - \dfrac{2}{3}\sum_n i_n\sin(\theta + \gamma_n) \\
0 &= -v_d + \dfrac{2}{3}\sum_n v_n\cos(\theta + \gamma_n) \\
0 &= -v_q - \dfrac{2}{3}\sum_n v_n\sin(\theta + \gamma_n)
\end{aligned}
```

### External Equations

The converter is a device of the [bus current balance](../../../Bus/README.md#model-equations)
at the EMT bus, where it injects $\mathbf{i}$, and at each rail:

```math
\begin{aligned}
i_+ &\leftarrow -i_\mathrm{dc} \\
i_- &\leftarrow i_\mathrm{dc} - \sum_n i_n
\end{aligned}
```

## Initialization

### Initial Values

Symbol | Units | JSON | Description | Default
------ | ----- | ---- | ----------- | -------
$\theta$ | [rad] | `theta` | Angle of the d axis | Required
$\mathbf{m}_\mathrm{dq}$ | [-] | `mdq` | Modulation signals, d then q | Required
$P_\mathrm{pv}$ | [p.u.] | `ppv` | Photovoltaic power into the cells on the system base | Required
$P_\mathrm{ess}$ | [p.u.] | `pess` | Storage power into the cells on the system base | Required
$\mathbf{i}$ | [A] | `i` | Phase currents into the bus | Required
$\mathbf{i}_\mathrm{dq}$ | [A] | `idq` | Phase currents, d then q | Required
$\mathbf{v}_\mathrm{dq}$ | [V] | `vdq` | Bus voltages, d then q | Required

### Initialization Validation

Supply real constants for the d–q signals, angle and power orders.
The DC link requires a positive voltage, which sets $i_\mathrm{dc}$.

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`i` | [A] | Current injection into the bus | Output, $\mathbf{i} \in \mathbb{R}^3$
`idc` | [A] | Current that the positive rail supplies |
`idq` | [A] | Phase currents, d then q | Output, $\mathbf{i}_\mathrm{dq} \in \mathbb{R}^2$
`vdq` | [V] | Bus voltages, d then q | Output, $\mathbf{v}_\mathrm{dq} \in \mathbb{R}^2$
