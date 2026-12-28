# Regca Model

`Regca` represents a converter as a three-phase current source that follows
an active-current order and a reactive-current order. A ceiling that recovers
after low voltage limits the active current, and high voltage reduces the
reactive current. Current $\mathbf{i}$ is injected from the converter into
the EMT bus, and positive $i_q$ delivers reactive power to the bus.

> [!NOTE]
> The current orders and the monitored currents are on the system power base
> $S^\mathrm{sys}$ [VA], and the other per-unit currents on the component power
> base. Voltages are per unit of the base voltage $V^\mathrm{base}$ [V] of the
> bus.

## Block Diagram

None.

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$S^\mathrm{base}$ | [MVA] | `mva` | Component power base | Required, positive
$T_g$ | [s] | `Tg` | Time constant of the currents | Required, positive
$T_M$ | [s] | `TM` | Time constant of the current ceiling | Required, positive
$R_q^{\max}$ | [p.u./s] | `Rqmax` | Upper rate limit of the reactive current | Nonnegative, defaults to $0$ for no limit
$R_q^{\min}$ | [p.u./s] | `Rqmin` | Lower rate limit of the reactive current | Nonpositive, defaults to $0$ for no limit
$R_p^{\max}$ | [p.u./s] | `Rpmax` | Maximum recovery rate of the ceiling | Required, positive
$I_{L1}$ | [p.u.] | `IL1` | Full ceiling target | Required, positive
$V_{L0}$ | [p.u.] | `VL0` | Voltage at which the ceiling target is zero | Nonnegative, defaults to $0$
$V_{L1}$ | [p.u.] | `VL1` | Voltage at which the ceiling target is full | Required, above $V_{L0}$
$V_{A0}$ | [p.u.] | `VA0` | Voltage at which no current is available | Nonnegative, defaults to $0$
$V_{A1}$ | [p.u.] | `VA1` | Voltage at which the whole ceiling is available | Required, above $V_{A0}$
$V_\mathrm{hv}^{\max}$ | [p.u.] | `Vhvmax` | Voltage above which reactive current is absorbed | Required, positive
$K_\mathrm{hv}$ | [p.u.] | `Khv` | Gain of the voltage response | Nonnegative, defaults to $0$
$Q^{\min}$ | [p.u.] | `Qmin` | Lower bound of the reduced order | Nonpositive, defaults to $0$

### Parameter Validation

```math
\begin{aligned}
S^\mathrm{base} &> 0 \\
T_g, T_M &> 0 \\
R_q^{\min} &\le 0 \le R_q^{\max} \\
R_p^{\max}, I_{L1} &> 0 \\
0 \le V_{L0} &< V_{L1} \\
0 \le V_{A0} &< V_{A1} \\
V_\mathrm{hv}^{\max} &> 0 \\
K_\mathrm{hv} &\ge 0 \\
Q^{\min} &\le 0
\end{aligned}
```

### Model Derived Parameters

The factor $k_\mathrm{base}$ converts a current from the system power base to
the component power base, on which $I_\mathrm{pk}$ is the peak phase current of
one per unit:

```math
\begin{aligned}
k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{10^6\,S^\mathrm{base}} \\
I_\mathrm{pk} &= \sqrt{\dfrac{2}{3}}\,\dfrac{10^6\,S^\mathrm{base}}{V^\mathrm{base}}
\end{aligned}
```

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$\mathbf{i}$ | `bus` | Bus | [A] | Injects the converter current, phases a, b and c | $\mathbf{i} \in \mathbb{R}^3$
$V_t$ | `vt` | Input | [p.u.] | Terminal voltage magnitude | Optional connection
$\theta$ | `theta` | Input | [rad] | Angle of the terminal voltage | Required connection
$i_p^\mathrm{cmd}$ | `ipcmd` | Input | [p.u.] | Active-current order on the system base | Optional connection
$i_q^\mathrm{cmd}$ | `iqcmd` | Input | [p.u.] | Reactive-current order on the system base | Optional connection
$\mathbf{i}$ | `i` | Output | [A] | Current injection into the bus | Optional connection, $\mathbf{i} \in \mathbb{R}^3$

The voltage may come from [Pmu](../../../Operators/Reference/Pmu/README.md)
and the angle from [Pll](../../../Operators/Reference/Pll/README.md).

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
$i_l$ | [p.u.] | Recovering active-current ceiling |
$i_p$ | [p.u.] | Active current |
$i_q$ | [p.u.] | Reactive current |

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$i_n$ | [A] | Current injection into the bus |

### External Variables

#### Differential

None.

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$V_t$ | [p.u.] | Terminal voltage magnitude | Signal input
$\theta$ | [rad] | Angle of the terminal voltage | Signal input
$i_p^\mathrm{cmd}$ | [p.u.] | Active-current order on the system base | Signal input
$i_q^\mathrm{cmd}$ | [p.u.] | Reactive-current order on the system base | Signal input

## Model Equations

The ceiling target and the available share of the ceiling use the shared
[linear segment](../../../../../CommonMath.md#linear-segment), the absorbed
reactive current the shared [ramp](../../../../../CommonMath.md#ramp) $\rho$,
and the limits the shared [clamp](../../../../../CommonMath.md#clamp),
[maximum](../../../../../CommonMath.md#maximum) and
[minimum](../../../../../CommonMath.md#minimum).

```math
\begin{aligned}
i_l^\mathrm{target} &= \text{linseg}(V_t; V_{L0}, V_{L1}, I_{L1}) \\
i_p^\mathrm{order} &= \text{min}\left(k_\mathrm{base}\,i_p^\mathrm{cmd},\;
     i_l\,\text{linseg}(V_t; V_{A0}, V_{A1}, 1)\right) \\
i_q^\mathrm{order} &= \text{max}\left(k_\mathrm{base}\,i_q^\mathrm{cmd}
     - K_\mathrm{hv}\,\rho(V_t - V_\mathrm{hv}^{\max}),\;
     \text{min}(k_\mathrm{base}\,i_q^\mathrm{cmd},\; Q^{\min})\right)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
0 &= -\dfrac{\mathrm{d}i_l}{\mathrm{d}t}
     + \text{min}\left(\dfrac{1}{T_M}(i_l^\mathrm{target} - i_l),\; R_p^{\max}\right) \\
0 &= -\dfrac{\mathrm{d}i_p}{\mathrm{d}t} + \dfrac{1}{T_g}(i_p^\mathrm{order} - i_p) \\
0 &= -\dfrac{\mathrm{d}i_q}{\mathrm{d}t}
     + \text{clamp}\left(\dfrac{1}{T_g}(i_q^\mathrm{order} - i_q);\; R_q^{\min}, R_q^{\max}\right)
\end{aligned}
```

A rate limit of zero is left out.

#### Algebraic

With the phase offsets $\gamma_a = 0$, $\gamma_b = -2\pi/3$ and
$\gamma_c = +2\pi/3$,

```math
0 = -i_n + I_\mathrm{pk}\left(i_p\cos(\theta + \gamma_n) + i_q\sin(\theta + \gamma_n)\right),
\quad n \in \{a, b, c\}
```

### External Equations

The converter is device $d$ of the [bus current balance](../../../Bus/README.md#model-equations):

```math
\mathbf{i}_d \leftarrow \mathbf{i}
```

## Initialization

### Initial Values

Symbol | Units | JSON | Description | Default
------ | ----- | ---- | ----------- | -------
$V_t$ | [p.u.] | `vt` | Terminal voltage magnitude | Required
$\theta$ | [rad] | `theta` | Terminal voltage angle | Required
$i_p^\mathrm{cmd}$ | [p.u.] | `ipcmd` | Active-current order on the system base | Required
$i_q^\mathrm{cmd}$ | [p.u.] | `iqcmd` | Reactive-current order on the system base | Required
$\mathbf{i}$ | [A] | `i` | Phase current injections in terminal order | Required

### Initialization Validation

Supply the four control signals as real scalars. The phase currents must
agree with the limited orders at the supplied angle. Current phasors must
form a balanced positive sequence. The three control states start with zero
derivatives.

```math
\begin{aligned}
i_l &\leftarrow \text{linseg}(V_t; V_{L0}, V_{L1}, I_{L1}) \\
i_p &\leftarrow \dfrac{2}{3 I_\mathrm{pk}}\sum_n i_n \cos(\theta + \gamma_n) \\
i_q &\leftarrow \dfrac{2}{3 I_\mathrm{pk}}\sum_n i_n \sin(\theta + \gamma_n)
\end{aligned}
```

## Monitors

The per-unit currents are on the system base, as
$\dfrac{1}{k_\mathrm{base}} i_l$.

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`il` | [p.u.] | Recovering active-current ceiling |
`ip` | [p.u.] | Active current |
`iq` | [p.u.] | Reactive current |
`i` | [A] | Current injection into the bus | Output, $\mathbf{i} \in \mathbb{R}^3$
