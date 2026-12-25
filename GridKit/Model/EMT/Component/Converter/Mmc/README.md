# Mmc Model

`Mmc` represents a three-phase modular multilevel converter of six half-bridge
arms, with the voltage of every cell. Some cells of each arm have a
photovoltaic or a storage supply. The controls inside the converter regulate
the circulating currents and balance the cell voltages.

> [!NOTE]
> Equal cells of an arm share one set of variables with `grouped`, which
> requires that they start equal.

## Block Diagram

None.

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$N_{\mathrm{normal}}$ | [-] | `Nnormal` | Number of cells without a supply in each arm | Required, positive integer
$N_{\mathrm{pv}}$ | [-] | `Npv` | Number of photovoltaic cells in each arm | Required, positive integer
$N_{\mathrm{ess}}$ | [-] | `Ness` | Number of storage cells in each arm | Required, positive integer
- | [-] | `grouped` | Whether the equal cells of an arm share one set of variables | Default `true`
$V_{\mathrm{sm}}$ | [V] | `Vsm` | Rated cell voltage | Required, positive
$C_{\mathrm{sm}}$ | [F] | `Csm` | Cell capacitance | Required, positive
$L_s$ | [H] | `Ls` | Inductance between each leg and the bus | Nonnegative
$R_s$ | [ohm] | `Rs` | Resistance between each leg and the bus | Nonnegative
$L_o$ | [H] | `Lo` | Arm inductance | Required, positive
$R_o$ | [ohm] | `Ro` | Arm resistance | Nonnegative
$K_{\mathrm{circ}}$ | [ohm] | `Kcirc` | Circulating current gain | Required, positive
$K_e$ | [A/V] | `Ke` | Arm voltage gain | Required, positive
$K_b$ | [-] | `Kb` | Insertion gain that balances the cells of an arm | Required, positive
$K_{\mathrm{bal}}$ | [A/V] | `Kbal` | Gain of the circulating current that balances the cells of an arm | Nonnegative
$V_{\mathrm{pv}}$ | [V] | `Vpv` | Voltage reference of a photovoltaic cell supply | Required, below $V_{\mathrm{sm}}$
$V_{\mathrm{ess}}$ | [V] | `Vess` | Open-circuit voltage of a storage cell supply | Required, below $V_{\mathrm{sm}}$
$R_{\mathrm{ess}}$ | [ohm] | `Ress` | Resistance of a storage cell supply | Required, positive
$L_{\mathrm{dc}}$ | [H] | `Ldc` | Inductance of a cell supply | Required, positive
$C_{\mathrm{dc}}$ | [F] | `Cdc` | Input capacitance of a cell supply | Required, positive
$K_{\mathrm{dc}}$ | [ohm] | `Kdc` | Current gain of a cell supply | Required, positive
$K_{\mathrm{pv}}$ | [S] | `Kpv` | Voltage gain of a photovoltaic cell supply | Required, positive
$T_i$ | [s] | `Ti` | Reset time of the current control of a cell supply | Required, positive
$T_v$ | [s] | `Tv` | Reset time of the voltage or power control of a cell supply | Required, positive

### Parameter Validation

```math
\begin{aligned}
N_\mathrm{normal}, N_\mathrm{pv}, N_\mathrm{ess} &\in \mathbb{Z}_{>0} \\
V_\mathrm{sm}, C_\mathrm{sm}, L_o &> 0 \\
L_s, R_s, R_o, K_\mathrm{bal} &\ge 0 \\
0 < V_\mathrm{pv}, V_\mathrm{ess} &< V_\mathrm{sm} \\
R_\mathrm{ess}, L_\mathrm{dc}, C_\mathrm{dc} &> 0 \\
K_\mathrm{circ}, K_e, K_b, K_\mathrm{dc}, K_\mathrm{pv}, T_i, T_v &> 0
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
N &= N_\mathrm{normal} + N_\mathrm{pv} + N_\mathrm{ess} \\
V_\mathrm{arm} &= N V_\mathrm{sm} \\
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

Symbol | Description | Type | Order | JSON | Inputs | Outputs
------ | ----------- | ---- | ----- | ---- | ------ | -------
$\mathbf{p}$ | Pulse-width modulation | [PWM](../../../Operators/Modulation/PWM/README.md) | $0$ | `pwm` | $\mathbb{R}$ | $\mathbb{R}$

### Submodel Validation

None.

### Submodel Wiring

```math
s \leftarrow \mathbf{p}\left[2\dfrac{v_p}{v_{aj}} - 1\right]
```

## Model Variables

### Internal Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$i_n$ | [A] | Current into the bus of phase $n$ |
$i_{c,n}$ | [A] | Circulating current of leg $n$ |
$i_\mathrm{bal}$ | [A] | Amplitude of the circulating current that balances the cells of an arm |
$v_{aj}$ | [V] | Voltage of cell $j$ of arm $a$ |
$v_\mathrm{low}$ | [V] | Input voltage of a cell supply | One per supply
$i_L$ | [A] | Inductor current of a cell supply | One per supply
$x_o$ | [A] | Integral state of the voltage or power control | One per supply
$x_i$ | [V] | Integral state of the current control | One per supply

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$i_\mathrm{dc}$ | [A] | Current that the positive rail supplies |
$i_d$, $i_q$ | [A] | Phase currents on the d and q axes |
$v_d$, $v_q$ | [V] | Bus voltages on the d and q axes |
$n_a$ | [-] | Insertion fraction of arm $a$ |
$\bar{v}_a$ | [V] | Mean cell voltage of arm $a$ |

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
$\gamma_c = +2\pi/3$, the system power base $S^\mathrm{base}$ [VA] and frequency base
$f^\mathrm{base}$ [Hz], the upper and lower arm currents of leg $n$, its
modulation signal and its quadrature are

```math
\begin{aligned}
i_{u,n} &= i_{c,n} + \dfrac{1}{2}i_n, \qquad i_{l,n} = i_{c,n} - \dfrac{1}{2}i_n \\
m_n &= m_d\cos(\theta + \gamma_n) - m_q\sin(\theta + \gamma_n) \\
m_n^\perp &= m_d\sin(\theta + \gamma_n) + m_q\cos(\theta + \gamma_n)
\end{aligned}
```

The circulating current order supplies the power of the legs less that of the
cells, and corrects the cell voltages of the leg. The common voltage of the
arms follows the order:

```math
\begin{aligned}
\bar{i}_c &= \dfrac{1}{3V_\mathrm{arm}}\left(\dfrac{3}{4}V_\mathrm{arm}(m_d i_d + m_q i_q)
     - S^\mathrm{base}(P_\mathrm{pv} + P_\mathrm{ess})\right) \\
i_{c,n}^\mathrm{order} &= \bar{i}_c + i_\mathrm{bal}m_n^\perp
     + K_e\left(V_\mathrm{sm} - \dfrac{1}{2}(\bar{v}_{u,n} + \bar{v}_{l,n}) + m_n(\bar{v}_{u,n} - \bar{v}_{l,n})\right) \\
v_{\mathrm{com},n} &= \dfrac{1}{2}(v_+ - v_-) - R_o i_{c,n}^\mathrm{order}
     - 2\pi f^\mathrm{base}L_o i_\mathrm{bal}m_n + K_\mathrm{circ}(i_{c,n} - i_{c,n}^\mathrm{order})
\end{aligned}
```

### Cells

Arm $a$ inserts a share $\sigma_{aj}$ of each cell $j$. It starts at $n_a$, and
the map $x \mapsto x + x(1 - x)\tanh(b_a(\bar{v}_a - v_{aj}))$, applied twice,
moves it toward the low cells while the arm current charges them and toward
the high cells while it discharges them:

```math
\begin{aligned}
b_a &= \dfrac{K_b}{V_\mathrm{sm}}\tanh\left(\dfrac{20\,V_\mathrm{arm}}{S^\mathrm{base}}i_a\right) \\
v_a &= \sum_j \sigma_{aj}v_{aj}
\end{aligned}
```

A photovoltaic cell has a source of constant power and a voltage control, and
a storage cell a voltage behind a resistance and a power control. With
$P_j$ the share of the cell in the power order of its type, its source current and control error are

```math
(i_\mathrm{src}, e) =
\begin{cases}
\left(\dfrac{1}{V_\mathrm{pv}}P_j,\; K_\mathrm{pv}(v_\mathrm{low} - V_\mathrm{pv})\right), & \text{photovoltaic} \\
\left(\dfrac{1}{R_\mathrm{ess}}(V_\mathrm{ess} - v_\mathrm{low}),\; \dfrac{1}{V_\mathrm{ess}}(P_j - v_\mathrm{low}i_L)\right), & \text{storage}
\end{cases}
```

Both feed the cell through a converter with switching function $s$, whose
pole voltage $v_p$ is limited to the cell voltage:

```math
v_p = \min\left(\max\left(v_\mathrm{low} - K_\mathrm{dc}(x_o + e - i_L) - x_i,\; 0\right),\; v_{aj}\right)
```

The limits use the shared [clamp](../../../../../CommonMath.md#clamp).

### Internal Equations

#### Differential

```math
\begin{aligned}
0 &= -\dfrac{\mathrm{d}i_n}{\mathrm{d}t}
     + \dfrac{1}{L}\left(\dfrac{1}{2}(v_+ + v_- + v_{l,n} - v_{u,n}) - v_n - R i_n\right) \\
0 &= -\dfrac{\mathrm{d}i_{c,n}}{\mathrm{d}t}
     + \dfrac{1}{L_o}\left(\dfrac{1}{2}(v_+ - v_- - v_{u,n} - v_{l,n}) - R_o i_{c,n}\right) \\
0 &= -\dfrac{\mathrm{d}i_\mathrm{bal}}{\mathrm{d}t}
     + f^\mathrm{base}\left(I\tanh\left(\dfrac{1}{I}K_\mathrm{bal}\Delta v\right) - i_\mathrm{bal}\right),
     \quad I = \dfrac{S^\mathrm{base}}{V_\mathrm{arm}} \\
0 &= -\dfrac{\mathrm{d}v_{aj}}{\mathrm{d}t} + \dfrac{1}{C_\mathrm{sm}}(\sigma_{aj}i_a + s\,i_L) \\
0 &= -\dfrac{\mathrm{d}v_\mathrm{low}}{\mathrm{d}t} + \dfrac{1}{C_\mathrm{dc}}(i_\mathrm{src} - i_L) \\
0 &= -\dfrac{\mathrm{d}i_L}{\mathrm{d}t} + \dfrac{1}{L_\mathrm{dc}}(v_\mathrm{low} - s\,v_{aj}) \\
0 &= -\dfrac{\mathrm{d}x_o}{\mathrm{d}t} + \dfrac{1}{T_v}e \\
0 &= -\dfrac{\mathrm{d}x_i}{\mathrm{d}t} + \dfrac{1}{T_i}(v_\mathrm{low} - v_p - x_i)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
0 &= -i_\mathrm{dc} + \sum_n i_{u,n} \\
0 &= -\dfrac{1}{V_\mathrm{arm}}v_a + \dfrac{1}{V_\mathrm{arm}}
     \min\left(\max\left(v_{\mathrm{com},n} \mp \dfrac{1}{2}V_\mathrm{arm}m_n,\; 0\right),\; N\bar{v}_a\right) \\
0 &= -\bar{v}_a + \dfrac{1}{N}\sum_j v_{aj} \\
0 &= -i_d + \dfrac{2}{3}\sum_n i_n\cos(\theta + \gamma_n) \\
0 &= -i_q - \dfrac{2}{3}\sum_n i_n\sin(\theta + \gamma_n) \\
0 &= -v_d + \dfrac{2}{3}\sum_n v_n\cos(\theta + \gamma_n) \\
0 &= -v_q - \dfrac{2}{3}\sum_n v_n\sin(\theta + \gamma_n)
\end{aligned}
```

The upper arm takes the minus sign. The spread $\Delta v$ is the root mean
square of $\bar{v}_a - v_{aj}$ over all cells, rounded at zero over
$10^{-3}V_\mathrm{sm}$.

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
balanced phasors. Each cell starts at its rated voltage, each supply at its
power, and the circulating currents at the mean power of the legs. The DC link
must have a positive voltage, and the storage must be able to supply `pess`.

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`i` | [A] | Phase currents into the bus |
`idc` | [A] | Current that the positive rail supplies |
`idq` | [A] | Phase currents, d then q |
`vdq` | [V] | Bus voltages, d then q |
`n` | [-] | Insertion fraction of each arm | Upper then lower arm of each phase
`ic` | [A] | Circulating current of each leg |
`vavg` | [V] | Mean cell voltage of each arm | Upper then lower arm of each phase
`ibal` | [A] | Amplitude of the circulating current that balances the cells of an arm |
`vc` | [V] | Cell voltages of each arm, photovoltaic, storage, then the others |
`vlow` | [V] | Input voltage of each cell supply |
`il` | [A] | Inductor current of each cell supply |
