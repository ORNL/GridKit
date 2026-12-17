# Regca Model

`Regca` represents a converter as a three-phase current source that follows
an active-current order and a reactive-current order. A ceiling that recovers
after low voltage limits the active current, and high voltage reduces the
reactive current. Current $\mathbf{i}$ is injected from the converter into
the EMT bus, and positive $i_q$ delivers reactive power to the bus.

> [!NOTE]
> The per-unit currents are on the system base. The limits of the data are in
> per unit of the rating $S$, and its voltages in per unit of $V$.

## Block Diagram

None.

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$V$ | [V] | `V` | Rated line-to-line RMS voltage | Required, positive
$S$ | [MVA] | `mva` | Three-phase rating | Required, positive
$T_g$ | [s] | `Tg` | Time constant of the currents | Required, positive
$T_M$ | [s] | `TM` | Time constant of the current ceiling | Required, positive
$R_q^{\max}$ | [p.u./s] | `Rqmax` | Upper rate limit of the reactive current | Nonnegative, none when zero
$R_q^{\min}$ | [p.u./s] | `Rqmin` | Lower rate limit of the reactive current | Nonpositive, none when zero
$R_p^{\max}$ | [p.u./s] | `Rpmax` | Maximum recovery rate of the ceiling | Required, positive
$I_{L1}$ | [p.u.] | `IL1` | Full ceiling target | Required, positive
$V_{L0}$ | [p.u.] | `VL0` | Voltage at which the ceiling target is zero | Nonnegative
$V_{L1}$ | [p.u.] | `VL1` | Voltage at which the ceiling target is full | Required, above $V_{L0}$
$V_{A0}$ | [p.u.] | `VA0` | Voltage at which no current is available | Nonnegative
$V_{A1}$ | [p.u.] | `VA1` | Voltage at which the whole ceiling is available | Required, above $V_{A0}$
$V_\mathrm{hv}^{\max}$ | [p.u.] | `Vhvmax` | Voltage above which reactive current is absorbed | Required, positive
$K_\mathrm{hv}$ | [p.u.] | `Khv` | Gain of the voltage response | Nonnegative
$Q^{\min}$ | [p.u.] | `Qmin` | Lower bound of the reduced order | Nonpositive

### Parameter Validation

```math
\begin{aligned}
V, S &> 0 \\
T_g, T_M &> 0 \\
R_q^{\min} &\le 0 \le R_q^{\max} \\
0 \le V_{L0} &< V_{L1} \\
0 \le V_{A0} &< V_{A1} \\
I_{L1}, R_p^{\max} &> 0 \\
V_\mathrm{hv}^{\max} &> 0 \\
K_\mathrm{hv} &\ge 0 \\
Q^{\min} &\le 0
\end{aligned}
```

### Model Derived Parameters

With the system power base $S^\mathrm{base}$ [VA], the rating in per unit of
the system base and the peak phase current of one per unit are

```math
\begin{aligned}
k &= \dfrac{10^6\,S}{S^\mathrm{base}} \\
I_\mathrm{pk} &= \dfrac{\sqrt{2}\,S^\mathrm{base}}{\sqrt{3}\,V}
\end{aligned}
```

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$\mathbf{i}$ | `bus` | Bus | [A] | Injects the converter current | $\mathbf{i} \in \mathbb{R}^3$
$V_t$ | `vt` | Input | [V] | Line-to-line RMS terminal voltage | Scalar
$\theta$ | `theta` | Input | [rad] | Angle of the terminal voltage | Scalar
$i_p^\mathrm{cmd}$ | `ipcmd` | Input | [p.u.] | Active-current order | Scalar
$i_q^\mathrm{cmd}$ | `iqcmd` | Input | [p.u.] | Reactive-current order | Scalar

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
$i_n$ | [A] | Current injection into the bus | A residual uses $\mathrm{d}i_n/\mathrm{d}t$

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$i_n$ | [A] | Current injection into the bus | No residual uses $\mathrm{d}i_n/\mathrm{d}t$

### External Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$V_t$ | [V] | Line-to-line RMS terminal voltage | A residual uses $\mathrm{d}V_t/\mathrm{d}t$
$\theta$ | [rad] | Angle of the terminal voltage | A residual uses $\mathrm{d}\theta/\mathrm{d}t$
$i_p^\mathrm{cmd}$ | [p.u.] | Active-current order | A residual uses $\mathrm{d}i_p^\mathrm{cmd}/\mathrm{d}t$
$i_q^\mathrm{cmd}$ | [p.u.] | Reactive-current order | A residual uses $\mathrm{d}i_q^\mathrm{cmd}/\mathrm{d}t$

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$V_t$ | [V] | Line-to-line RMS terminal voltage | No residual uses $\mathrm{d}V_t/\mathrm{d}t$
$\theta$ | [rad] | Angle of the terminal voltage | No residual uses $\mathrm{d}\theta/\mathrm{d}t$
$i_p^\mathrm{cmd}$ | [p.u.] | Active-current order | No residual uses $\mathrm{d}i_p^\mathrm{cmd}/\mathrm{d}t$
$i_q^\mathrm{cmd}$ | [p.u.] | Reactive-current order | No residual uses $\mathrm{d}i_q^\mathrm{cmd}/\mathrm{d}t$

## Model Equations

The voltage is in per unit of $V$. The ceiling target and the available
share of the ceiling use the shared
[linear segment](../../../../../CommonMath.md#linear-segment), and the
absorbed reactive current the shared
[ramp](../../../../../CommonMath.md#ramp) $\rho$.

```math
\begin{aligned}
v &= \dfrac{1}{V}V_t \\
i_l^\mathrm{target} &= k\,\text{linseg}(v; V_{L0}, V_{L1}, I_{L1}) \\
i_p^\mathrm{order} &= \min\left(i_p^\mathrm{cmd},\;
     i_l\,\text{linseg}(v; V_{A0}, V_{A1}, 1)\right) \\
i_q^\mathrm{order} &= \max\left(i_q^\mathrm{cmd}
     - k\,K_\mathrm{hv}\,\rho(v - V_\mathrm{hv}^{\max}),\;
     \min\left(i_q^\mathrm{cmd},\; k\,Q^{\min}\right)\right) \\
r_q &= \dfrac{1}{T_g}(i_q^\mathrm{order} - i_q)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
0 &= -\dfrac{\mathrm{d}i_l}{\mathrm{d}t}
     + \min\left(\dfrac{1}{T_M}(i_l^\mathrm{target} - i_l),\; k\,R_p^{\max}\right) \\
0 &= -\dfrac{\mathrm{d}i_p}{\mathrm{d}t} + \dfrac{1}{T_g}(i_p^\mathrm{order} - i_p) \\
0 &= -\dfrac{\mathrm{d}i_q}{\mathrm{d}t}
     + \min\left(\max\left(r_q,\; k\,R_q^{\min}\right),\; k\,R_q^{\max}\right)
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

Initial values are `vt` (terminal rms voltage), `theta` (angle), `ipcmd` (active current command), `iqcmd` (reactive current command), `i` (phase current injections).

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`il` | [p.u.] | Recovering active-current ceiling |
`ip` | [p.u.] | Active current |
`iq` | [p.u.] | Reactive current |
`i` | [A] | Converter current injection | $\mathbf{i} \in \mathbb{R}^3$
