# Mmc Model

`Mmc` represents a three-phase modular multilevel converter of six half-bridge
arms, with the voltage of every cell. Some cells of each arm have a
photovoltaic or a storage supply. The controls inside the converter regulate
the circulating currents and balance the cell voltages.
[MmcAverage](../MmcAverage/README.md) keeps the cells at their rated voltage.

> [!NOTE]
> With `grouped`, the equal cells of an arm share one set of variables, which
> gives the same solution because all cells start at their rated voltage.

## Block Diagram

None.

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$N_\mathrm{normal}$ | [-] | `Nnormal` | Number of cells without a supply in each arm | Required, positive integer
$N_\mathrm{pv}$ | [-] | `Npv` | Number of photovoltaic cells in each arm | Required, positive integer
$N_\mathrm{ess}$ | [-] | `Ness` | Number of storage cells in each arm | Required, positive integer
$\mathrm{grouped}$ | [-] | `grouped` | Whether the equal cells of an arm share one set of variables | Defaults to `true`
$V_\mathrm{sm}$ | [V] | `Vsm` | Rated cell voltage | Required, positive
$C_\mathrm{sm}$ | [F] | `Csm` | Cell capacitance | Required, positive
$L_s$ | [H] | `Ls` | Inductance between each leg and the bus | Nonnegative, defaults to $0$
$R_s$ | $[\Omega]$ | `Rs` | Resistance between each leg and the bus | Nonnegative, defaults to $0$
$L_o$ | [H] | `Lo` | Arm inductance | Required, positive
$R_o$ | $[\Omega]$ | `Ro` | Arm resistance | Nonnegative, defaults to $0$
$K_\mathrm{circ}$ | $[\Omega]$ | `Kcirc` | Circulating current gain | Required, positive
$K_e$ | [A/V] | `Ke` | Arm voltage gain | Required, positive
$K_b$ | [-] | `Kb` | Insertion gain that balances the cells of an arm | Required, positive
$K_\mathrm{bal}$ | [A/V] | `Kbal` | Gain of the circulating current that balances the cells of an arm | Nonnegative, defaults to $0$
$V_\mathrm{pv}$ | [V] | `Vpv` | Voltage reference of a photovoltaic cell supply | Required, positive and below $V_\mathrm{sm}$
$V_\mathrm{ess}$ | [V] | `Vess` | Open-circuit voltage of a storage cell supply | Required, positive and below $V_\mathrm{sm}$
$R_\mathrm{ess}$ | $[\Omega]$ | `Ress` | Resistance of a storage cell supply | Required, positive
$L_\mathrm{dc}$ | [H] | `Ldc` | Inductance of a cell supply | Required, positive
$C_\mathrm{dc}$ | [F] | `Cdc` | Input capacitance of a cell supply | Required, positive
$K_\mathrm{dc}$ | $[\Omega]$ | `Kdc` | Current gain of a cell supply | Required, positive
$K_\mathrm{pv}$ | [S] | `Kpv` | Voltage gain of a photovoltaic cell supply | Required, positive
$T_i$ | [s] | `Ti` | Reset time of the current control of a cell supply | Required, positive
$T_v$ | [s] | `Tv` | Reset time of the voltage or power control of a cell supply | Required, positive
$f_\mathrm{c}$ | [Hz] | `fc` | Carrier frequency | Required, positive
$\alpha$ | [-] | `alignment` | Position of the pulse in the carrier period | From $0$ to $1$, defaults to $0.5$
$\mu$ | $[\mathrm{s}^{-1}]$ | `mu` | Smoothing scale of the switching edges | Positive, defaults to $240$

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

The two arms of a leg are in parallel for the phase current:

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

Symbol | Description | Type | Order | JSON | Inputs | Outputs
------ | ----------- | ---- | ----- | ---- | ------ | -------
$\mathbf{p}$ | Switching function of each cell supply | [PWM](../../../Operators/Modulation/PWM/README.md) | $0$ | `fc`, `alignment`, `mu` | $\mathbb{R}$ | $\mathbb{R}$

### Submodel Validation

None beyond that of [PWM](../../../Operators/Modulation/PWM/README.md#parameter-validation).

### Submodel Wiring

The modulation signal of $\mathbf{p}$ is the pole voltage of the supply over
the limited voltage of its cell, scaled from $-1$ to $1$, and its output is the
switching function $s$ of the supply.

## Model Variables

### Internal Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$i_n$ | [A] | Current injection into the bus |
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
$\gamma_c = +2\pi/3$, the upper and lower arm currents of leg $n$, its
modulation signal and its quadrature are

```math
\begin{aligned}
i_{u,n} &= i_{c,n} + \dfrac{1}{2}i_n \\
i_{l,n} &= i_{c,n} - \dfrac{1}{2}i_n \\
m_n &= m_d\cos(\theta + \gamma_n) - m_q\sin(\theta + \gamma_n) \\
m_n^\perp &= m_d\sin(\theta + \gamma_n) + m_q\cos(\theta + \gamma_n),
\quad n \in \{a, b, c\}
\end{aligned}
```

The circulating current order supplies the power of the legs less that of the
cells, and corrects the cell voltages of the leg. The common voltage of the
arms follows the order. With the system power base $S^\mathrm{sys}$ [VA] and
frequency $f^\mathrm{sys}$ [Hz],

```math
\begin{aligned}
\bar{i}_c &= \dfrac{1}{3V_\mathrm{arm}}\left(\dfrac{3}{4}V_\mathrm{arm}(m_d i_d + m_q i_q)
     - S^\mathrm{sys}(P_\mathrm{pv} + P_\mathrm{ess})\right) \\
i_{c,n}^\mathrm{order} &= \bar{i}_c + i_\mathrm{bal}m_n^\perp
     + K_e\left(V_\mathrm{sm} - \dfrac{1}{2}(\bar{v}_{u,n} + \bar{v}_{l,n}) + m_n(\bar{v}_{u,n} - \bar{v}_{l,n})\right) \\
v_{\mathrm{com},n} &= \dfrac{1}{2}(v_+ - v_-) - R_o i_{c,n}^\mathrm{order}
     - 2\pi f^\mathrm{sys}L_o i_\mathrm{bal}m_n + K_\mathrm{circ}(i_{c,n} - i_{c,n}^\mathrm{order})
\end{aligned}
```

The limits use the shared [clamp](../../../../../CommonMath.md#clamp) and
[maximum](../../../../../CommonMath.md#maximum).

### Cells

Arm $a$ inserts a share $\sigma_{aj}$ of each cell $j$. The share starts at
$n_a$, and the map

```math
x \mapsto x + x(1 - x)\tanh(b_a(\bar{v}_a - v_{aj})),
```

applied twice, moves it toward the low cells while the arm current charges
them and toward the high cells while it discharges them. The slope and the
voltage of the arm are

```math
\begin{aligned}
b_a &= \dfrac{K_b}{V_\mathrm{sm}}\tanh\left(\dfrac{20\,V_\mathrm{arm}}{S^\mathrm{sys}}i_a\right) \\
v_a &= \sum_j \sigma_{aj}v_{aj}
\end{aligned}
```

### Cell Supplies

A photovoltaic cell has a source of constant power and a voltage control, and
a storage cell a voltage behind a resistance and a power control. The cells of
a type share its power equally:

```math
\begin{aligned}
P_j &= \begin{cases}
\dfrac{S^\mathrm{sys}}{6N_\mathrm{pv}}P_\mathrm{pv}, & \text{photovoltaic} \\
\dfrac{S^\mathrm{sys}}{6N_\mathrm{ess}}P_\mathrm{ess}, & \text{storage}
\end{cases} \\
i_\mathrm{src} &= \begin{cases}
\dfrac{1}{V_\mathrm{pv}}P_j, & \text{photovoltaic} \\
\dfrac{1}{R_\mathrm{ess}}(V_\mathrm{ess} - v_\mathrm{low}), & \text{storage}
\end{cases} \\
e &= \begin{cases}
K_\mathrm{pv}(v_\mathrm{low} - V_\mathrm{pv}), & \text{photovoltaic} \\
\dfrac{1}{V_\mathrm{ess}}(P_j - v_\mathrm{low}i_L), & \text{storage}
\end{cases}
\end{aligned}
```

Both feed the cell through a converter whose pole voltage $v_p$ is limited to
that of the cell, which counts as at least 1 V:

```math
\begin{aligned}
v_{aj}^{+} &= \text{max}(v_{aj}, 1) \\
v_p &= \text{clamp}\left(v_\mathrm{low} - K_\mathrm{dc}(x_o + e - i_L) - x_i;\; 0, v_{aj}^{+}\right) \\
s &= \mathbf{p}\left[\dfrac{2}{v_{aj}^{+}}v_p - 1\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
0 &= -\dfrac{\mathrm{d}i_n}{\mathrm{d}t}
     + \dfrac{1}{L}\left(\dfrac{1}{2}(v_+ + v_- + v_{l,n} - v_{u,n}) - v_n - R i_n\right) \\
0 &= -\dfrac{\mathrm{d}i_{c,n}}{\mathrm{d}t}
     + \dfrac{1}{L_o}\left(\dfrac{1}{2}(v_+ - v_- - v_{u,n} - v_{l,n}) - R_o i_{c,n}\right) \\
0 &= -\dfrac{\mathrm{d}i_\mathrm{bal}}{\mathrm{d}t}
     + f^\mathrm{sys}\left(I\tanh\left(\dfrac{K_\mathrm{bal}}{I}\Delta v\right) - i_\mathrm{bal}\right),
     \quad I = \dfrac{S^\mathrm{sys}}{V_\mathrm{arm}} \\
0 &= -\dfrac{\mathrm{d}v_{aj}}{\mathrm{d}t} + \dfrac{1}{C_\mathrm{sm}}(\sigma_{aj}i_a + s\,i_L) \\
0 &= -\dfrac{\mathrm{d}v_\mathrm{low}}{\mathrm{d}t} + \dfrac{1}{C_\mathrm{dc}}(i_\mathrm{src} - i_L) \\
0 &= -\dfrac{\mathrm{d}i_L}{\mathrm{d}t} + \dfrac{1}{L_\mathrm{dc}}(v_\mathrm{low} - s\,v_{aj}) \\
0 &= -\dfrac{\mathrm{d}x_o}{\mathrm{d}t} + \dfrac{1}{T_v}e \\
0 &= -\dfrac{\mathrm{d}x_i}{\mathrm{d}t} + \dfrac{1}{T_i}(v_\mathrm{low} - v_p - x_i)
\end{aligned}
```

The spread $\Delta v$ is the root mean square of $\bar{v}_a - v_{aj}$ over all
cells, rounded at zero over $10^{-3}V_\mathrm{sm}$. A cell without a supply has
no term $s\,i_L$.

#### Algebraic

```math
\begin{aligned}
0 &= -i_\mathrm{dc} + \sum_n i_{u,n} \\
0 &= \dfrac{1}{V_\mathrm{arm}}\left(-v_a
     + \bar{v}_a^{+}\,\text{clamp}\left(\dfrac{1}{\bar{v}_a^{+}}\left(v_{\mathrm{com},n} \mp \dfrac{1}{2}V_\mathrm{arm}m_n\right);\; 0, N\right)\right) \\
0 &= -\bar{v}_a + \dfrac{1}{N}\sum_j v_{aj} \\
0 &= -i_d + \dfrac{2}{3}\sum_n i_n\cos(\theta + \gamma_n) \\
0 &= -i_q - \dfrac{2}{3}\sum_n i_n\sin(\theta + \gamma_n) \\
0 &= -v_d + \dfrac{2}{3}\sum_n v_n\cos(\theta + \gamma_n) \\
0 &= -v_q - \dfrac{2}{3}\sum_n v_n\sin(\theta + \gamma_n)
\end{aligned}
```

The upper arm takes the minus sign, and $\bar{v}_a^{+} = \text{max}(\bar{v}_a, 1)$.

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
The DC link requires a positive voltage. Each cell starts at its rated voltage, each supply at its power and
the balancing current at zero. The circulating currents start at $\bar{i}_c$. The
insertion fractions follow from the internal equations, and so do the initial
slopes of the cell voltages, the supplies and the circulating currents. A
storage cell supplies at most

```math
P_j \le \dfrac{1}{4R_\mathrm{ess}}V_\mathrm{ess}^2
```

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`i` | [A] | Current injection into the bus | Output, $\mathbf{i} \in \mathbb{R}^3$
`idc` | [A] | Current that the positive rail supplies |
`idq` | [A] | Phase currents, d then q | Output, $\mathbf{i}_\mathrm{dq} \in \mathbb{R}^2$
`vdq` | [V] | Bus voltages, d then q | Output, $\mathbf{v}_\mathrm{dq} \in \mathbb{R}^2$
`n` | [-] | Insertion fraction of each arm | Upper then lower arm of each phase
`ic` | [A] | Circulating current of each leg |
`vavg` | [V] | Mean cell voltage of each arm | Upper then lower arm of each phase
`ibal` | [A] | Amplitude of the circulating current that balances the cells of an arm |
`vc` | [V] | Cell voltages of each arm | Photovoltaic, storage, then the others
`vlow` | [V] | Input voltage of each cell supply | Photovoltaic, then storage
`il` | [A] | Inductor current of each cell supply | Photovoltaic, then storage
