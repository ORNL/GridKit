# DISTRELAY

DISTRELAY is a distance relay with four zones, four blinders, load
encroachment, transfer trip schemes, and one reclosure.

## Notes

- The current into the line is the negative of `ir` and `ii`, which are
  positive into the bus as published by a [Branch](../../Branch/README.md).
- `za1` to `za3` of each relay connect to `zb1` to `zb3` of the relay at the far
  end. This replaces `FarRelayEnd`.
- `trip` opens the direct trip branches and `transfer` the transfer trip
  branches. This replaces `NumDirect`.
- Zone 1 trips in every transfer trip scheme.
- A circle, lens, or rectangle without reverse reach picks up only for current
  in the zone direction.
- Shape 2 picks up for every load on its side of the line. It needs a fault
  detector, load encroachment, or blinders.
- `Rf` to `NLAR` are the parameters of the PowerWorld model RELODEN. The
  angles are counterclockwise from the positive resistance axis.

## Block Diagram

![DISTRELAY relay block diagram](../../../../../docs/Figures/PhasorDynamics/DISTRELAY/diagram.png)

Figure 1: DISTRELAY relay model. Figure courtesy of the
[PowerWorld DISTRELAY model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Line%20Relays%20DISTRELAY.htm) and the
[WECC DISTRELAY model specification](https://www.wecc.org/sites/default/files/documents/meeting/2024/Distance-Relay-Model-Spec-2013-10-04.pdf).

## Model Parameters

Symbol                 | Units     | JSON               | Description                             | Typical Value | Note
-----------------------|-----------|--------------------|-----------------------------------------|---------------|-------------------------------------------------------------------------
$V_\mathrm{base}$      | [kV]      | `kv`               | Nominal bus voltage                     | 230.0         |
$n_\mathrm{mon}$       | [integer] | `Notrip`           | No-trip flag                            | 0             | 0: relay trips, 1: alarm only
$n_\mathrm{TT}$        | [integer] | `TransferType`     | Transfer trip scheme                    | 0             | 0: none, 1: DUTT, 2: POTT, 3: PUTT, 4: DCB
$n_\mathrm{le}$        | [integer] | `UseLoadEncroach`  | Load encroachment flag                  | 0             | 1: used
$n_\mathrm{rf}$        | [integer] | `RecloseWithFault` | Flag to reclose with an uncleared fault | 1             | Must be 1
$N_{\mathrm{B}1}$      | [cycles]  | `DirectTrip`       | Breaker time of the direct trip         | 4.0           |
$N_{\mathrm{C}1}$      | [cycles]  | `DirectReclose`    | Reclosing time of the direct trip       | 0.0           | 0: no reclosure
$N_{\mathrm{B}2}$      | [cycles]  | `TransferTrip`     | Breaker time of the transfer trip       | 5.0           |
$N_{\mathrm{C}2}$      | [cycles]  | `TransferReclose`  | Reclosing time of the transfer trip     | 0.0           | 0: no reclosure
$n_{\mathrm{S}1}$      | [integer] | `Shape1`           | Shape of zone 1                         | 0             | 0: circle, lens, or tomato, 1: rectangle, 2: reactance, 3: impedance
$n_{\mathrm{D}1}$      | [integer] | `ZoneDir1`         | Direction of zone 1                     | 0             | 0: forward, 1: reverse; shape 2: above, below the line
$\theta_1$             | [deg]     | `Angle1`           | Angle of zone 1                         | 80.0          |
$Z_{\mathrm{w}1}$      | [Ohm]     | `Wt1`              | Total width of zone 1                   | 32.0          | Primary value; shape 2: X intercept, shape 3: diameter
$Z_{\mathrm{r}1}$      | [Ohm]     | `Rr1`              | Reverse reach of zone 1                 | 0.0           | Primary value; positive moves the shape against the zone direction
$\beta_1$              | [deg]     | `InternalAng1`     | Internal angle of zone 1                | 90.0          | Above 90: lens, 90: circle, below 90: tomato
$Z_{\mathrm{b}1}$      | [Ohm]     | `Rb1`              | Resistive reach of zone 1               | 20.0          | Primary value; shape 1
$T_1$                  | [s]       | `T1`               | Pickup time of zone 1                   | 0.0           | Negative: zone not used
$I_{\mathrm{th}1}$     | [A]       | `IThres1`          | Fault detector current of zone 1        | -1.0          | 0 or less: not used
$n_{\mathrm{S}2}$      | [integer] | `Shape2`           | Shape of zone 2                         | 0             | 0: circle, lens, or tomato, 1: rectangle, 2: reactance, 3: impedance
$n_{\mathrm{D}2}$      | [integer] | `ZoneDir2`         | Direction of zone 2                     | 0             | 0: forward, 1: reverse; shape 2: above, below the line
$\theta_2$             | [deg]     | `Angle2`           | Angle of zone 2                         | 80.0          |
$Z_{\mathrm{w}2}$      | [Ohm]     | `Wt2`              | Total width of zone 2                   | 50.0          | Primary value; shape 2: X intercept, shape 3: diameter
$Z_{\mathrm{r}2}$      | [Ohm]     | `Rr2`              | Reverse reach of zone 2                 | 0.0           | Primary value; positive moves the shape against the zone direction
$\beta_2$              | [deg]     | `InternalAng2`     | Internal angle of zone 2                | 90.0          | Above 90: lens, 90: circle, below 90: tomato
$Z_{\mathrm{b}2}$      | [Ohm]     | `Rb2`              | Resistive reach of zone 2               | 20.0          | Primary value; shape 1
$T_2$                  | [s]       | `T2`               | Pickup time of zone 2                   | 0.35          | Negative: zone not used
$I_{\mathrm{th}2}$     | [A]       | `IThres2`          | Fault detector current of zone 2        | -1.0          | 0 or less: not used
$n_{\mathrm{S}3}$      | [integer] | `Shape3`           | Shape of zone 3                         | 0             | 0: circle, lens, or tomato, 1: rectangle, 2: reactance, 3: impedance
$n_{\mathrm{D}3}$      | [integer] | `ZoneDir3`         | Direction of zone 3                     | 0             | 0: forward, 1: reverse; shape 2: above, below the line
$\theta_3$             | [deg]     | `Angle3`           | Angle of zone 3                         | 80.0          |
$Z_{\mathrm{w}3}$      | [Ohm]     | `Wt3`              | Total width of zone 3                   | 80.0          | Primary value; shape 2: X intercept, shape 3: diameter
$Z_{\mathrm{r}3}$      | [Ohm]     | `Rr3`              | Reverse reach of zone 3                 | 0.0           | Primary value; positive moves the shape against the zone direction
$\beta_3$              | [deg]     | `InternalAng3`     | Internal angle of zone 3                | 90.0          | Above 90: lens, 90: circle, below 90: tomato
$Z_{\mathrm{b}3}$      | [Ohm]     | `Rb3`              | Resistive reach of zone 3               | 20.0          | Primary value; shape 1
$T_3$                  | [s]       | `T3`               | Pickup time of zone 3                   | 1.0           | Negative: zone not used
$I_{\mathrm{th}3}$     | [A]       | `IThres3`          | Fault detector current of zone 3        | -1.0          | 0 or less: not used
$n_{\mathrm{S}4}$      | [integer] | `Shape4`           | Shape of zone 4                         | 0             | 0: circle, lens, or tomato, 1: rectangle, 2: reactance, 3: impedance
$n_{\mathrm{D}4}$      | [integer] | `ZoneDir4`         | Direction of zone 4                     | 0             | 0: forward, 1: reverse; shape 2: above, below the line
$\theta_4$             | [deg]     | `Angle4`           | Angle of zone 4                         | 80.0          |
$Z_{\mathrm{w}4}$      | [Ohm]     | `Wt4`              | Total width of zone 4                   | 80.0          | Primary value; shape 2: X intercept, shape 3: diameter
$Z_{\mathrm{r}4}$      | [Ohm]     | `Rr4`              | Reverse reach of zone 4                 | 0.0           | Primary value; positive moves the shape against the zone direction
$\beta_4$              | [deg]     | `InternalAng4`     | Internal angle of zone 4                | 90.0          | Above 90: lens, 90: circle, below 90: tomato
$Z_{\mathrm{b}4}$      | [Ohm]     | `Rb4`              | Resistive reach of zone 4               | 20.0          | Primary value; shape 1
$T_4$                  | [s]       | `T4`               | Pickup time of zone 4                   | -1.0          | Negative: zone not used
$I_{\mathrm{th}4}$     | [A]       | `IThres4`          | Fault detector current of zone 4        | -1.0          | 0 or less: not used
$n_{\mathrm{B}0}$      | [integer] | `BlindType0`       | Type of blinder 0                       | 0             | 0: not used, 1: above, -1: below, 2: right, -2: left
$Z_{\mathrm{B}0}$      | [Ohm]     | `BlindInt0`        | Intercept of blinder 0                  | 0.0           | Primary value; on the X axis for types 1 and -1, otherwise on the R axis
$\theta_{\mathrm{B}0}$ | [deg]     | `BlindRot0`        | Rotation of blinder 0                   | 0.0           |
$n_{\mathrm{B}1}$      | [integer] | `BlindType1`       | Type of blinder 1                       | 0             | 0: not used, 1: above, -1: below, 2: right, -2: left
$Z_{\mathrm{B}1}$      | [Ohm]     | `BlindInt1`        | Intercept of blinder 1                  | 0.0           | Primary value; on the X axis for types 1 and -1, otherwise on the R axis
$\theta_{\mathrm{B}1}$ | [deg]     | `BlindRot1`        | Rotation of blinder 1                   | 0.0           |
$n_{\mathrm{B}2}$      | [integer] | `BlindType2`       | Type of blinder 2                       | 0             | 0: not used, 1: above, -1: below, 2: right, -2: left
$Z_{\mathrm{B}2}$      | [Ohm]     | `BlindInt2`        | Intercept of blinder 2                  | 0.0           | Primary value; on the X axis for types 1 and -1, otherwise on the R axis
$\theta_{\mathrm{B}2}$ | [deg]     | `BlindRot2`        | Rotation of blinder 2                   | 0.0           |
$n_{\mathrm{B}3}$      | [integer] | `BlindType3`       | Type of blinder 3                       | 0             | 0: not used, 1: above, -1: below, 2: right, -2: left
$Z_{\mathrm{B}3}$      | [Ohm]     | `BlindInt3`        | Intercept of blinder 3                  | 0.0           | Primary value; on the X axis for types 1 and -1, otherwise on the R axis
$\theta_{\mathrm{B}3}$ | [deg]     | `BlindRot3`        | Rotation of blinder 3                   | 0.0           |
$Z_\mathrm{F}$         | [Ohm]     | `Rf`               | Forward load impedance                  | 100.0         | Primary value
$Z_\mathrm{R}$         | [Ohm]     | `Rr`               | Reverse load impedance                  | 100.0         | Primary value
$\theta_\mathrm{PF}$   | [deg]     | `PLAF`             | Positive forward load angle             | 30.0          |
$\theta_\mathrm{NF}$   | [deg]     | `NLAF`             | Negative forward load angle             | -30.0         |
$\theta_\mathrm{PR}$   | [deg]     | `PLAR`             | Positive reverse load angle             | 150.0         |
$\theta_\mathrm{NR}$   | [deg]     | `NLAR`             | Negative reverse load angle             | 210.0         |

Omitted parameters default to the typical value.

### Parameter Validation

The conditions on zone $k$ apply if $T_k \ge 0$.
[Model Derived Parameters](#model-derived-parameters) converts the breaker
times to seconds.

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_{\mathrm{B}j}\} \cup \{T_k \mid T_k \ge 0\} \\
  V_\mathrm{base} &> 0 \\
  n_\mathrm{mon}, n_\mathrm{le} &\in \{0, 1\} \\
  n_\mathrm{TT} &\in \{0, 1, 2, 3, 4\} \\
  n_\mathrm{rf} &= 1 \\
  N_{\mathrm{C}j} &\ge 0 \\
  n_{\mathrm{S}k} &\in \{0, 1, 2, 3\} \\
  n_{\mathrm{D}k} &\in \{0, 1\} \\
  Z_{\mathrm{w}k} &> 0 \\
  0 &< \beta_k < 180 \\
  Z_{\mathrm{b}k} &> 0 \quad \text{if } n_{\mathrm{S}k} = 1 \\
  \sin\left(\dfrac{\pi}{180}\theta_k\right) &\ne 0 \quad \text{if } n_{\mathrm{S}k} = 1 \\
  n_{\mathrm{B}i} &\in \{0, 1, -1, 2, -2\} \\
  Z_\mathrm{F}, Z_\mathrm{R} &> 0 \\
  0 &\le \theta_\mathrm{PF} - \theta_\mathrm{NF} \le 180 \\
  0 &\le \theta_\mathrm{NR} - \theta_\mathrm{PR} \le 180
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

The indices are zone $k = 1, \dots, 4$, trip $j = 1$ (direct), 2 (transfer),
and blinder $i = 0, \dots, 3$.

```math
\begin{aligned}
  s_A &= \begin{cases} 1 & n_\mathrm{mon} = 0 \\
  0 & \text{otherwise} \end{cases} \\
  s_{\mathrm{T}n} &= \begin{cases} 1 & n_\mathrm{TT} = n \\
  0 & \text{otherwise} \end{cases} \\
  I_\mathrm{base} &= \dfrac{10^3 S^\mathrm{sys}}{\sqrt{3}\,V_\mathrm{base}} \\
  Z_\mathrm{base} &= \dfrac{V_\mathrm{base}^2}{S^\mathrm{sys}} \\
  m_k &= \begin{cases} 1 & T_k \ge 0 \\
  0 & \text{otherwise} \end{cases} \\
  m_{Ik} &= \begin{cases} 1 & I_{\mathrm{th}k} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  m_{Dk} &= \begin{cases} 1 & Z_{\mathrm{r}k} \le 0 \text{ and } (n_{\mathrm{S}k} = 1 \text{ or } n_{\mathrm{S}k} = 0, \beta_k \ge 90) \\
  0 & \text{otherwise} \end{cases} \\
  m_{\mathrm{B}i} &= \begin{cases} 1 & n_{\mathrm{B}i} \ne 0 \\
  0 & \text{otherwise} \end{cases} \\
  m_{\mathrm{C}j} &= \begin{cases} 1 & N_{\mathrm{C}j} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  i_{\mathrm{p}k} &= \begin{cases} \dfrac{I_{\mathrm{th}k}}{I_\mathrm{base}} & I_{\mathrm{th}k} > 0 \\
  1 & \text{otherwise} \end{cases} \\
  \zeta_k &= 1 - 2n_{\mathrm{D}k} \\
  \phi_k &= \dfrac{\pi}{180}(\theta_k + 180n_{\mathrm{D}k}) \\
  w_k &= \dfrac{Z_{\mathrm{w}k}}{Z_\mathrm{base}} \\
  r_k &= \dfrac{w_k}{2} \\
  c_k &= \begin{cases} 0 & n_{\mathrm{S}k} = 3 \\
  \dfrac{w_k}{2} - \dfrac{Z_{\mathrm{r}k}}{Z_\mathrm{base}} & \text{otherwise} \end{cases} \\
  \kappa_k &= \begin{cases} w_k\cot\left(\dfrac{\pi}{180}\beta_k\right) & n_{\mathrm{S}k} = 0, T_k \ge 0 \\
  0 & \text{otherwise} \end{cases} \\
  b_k &= \dfrac{Z_{\mathrm{b}k}}{Z_\mathrm{base}}\left\lvert\sin\left(\dfrac{\pi}{180}\theta_k\right)\right\rvert \\
  \phi_{\mathrm{B}i} &= \dfrac{\pi}{180}\theta_{\mathrm{B}i} \\
  \zeta_{\mathrm{B}i} &= \begin{cases} 1 & n_{\mathrm{B}i} > 0 \\
  -1 & \text{otherwise} \end{cases} \\
  \nu_{Ri} &= \begin{cases} -\zeta_{\mathrm{B}i}\sin\phi_{\mathrm{B}i} & \lvert n_{\mathrm{B}i}\rvert = 1 \\
  \zeta_{\mathrm{B}i}\sin\phi_{\mathrm{B}i} & \text{otherwise} \end{cases} \\
  \nu_{Xi} &= \begin{cases} \zeta_{\mathrm{B}i}\cos\phi_{\mathrm{B}i} & \lvert n_{\mathrm{B}i}\rvert = 1 \\
  -\zeta_{\mathrm{B}i}\cos\phi_{\mathrm{B}i} & \text{otherwise} \end{cases} \\
  \nu_{0i} &= \begin{cases} \dfrac{Z_{\mathrm{B}i}}{Z_\mathrm{base}}\nu_{Xi} & \lvert n_{\mathrm{B}i}\rvert = 1 \\
  \dfrac{Z_{\mathrm{B}i}}{Z_\mathrm{base}}\nu_{Ri} & \text{otherwise} \end{cases} \\
  z_l &= \dfrac{Z_l}{Z_\mathrm{base}} \quad l \in \{\mathrm{F}, \mathrm{R}\} \\
  \phi_l &= \dfrac{\pi}{180}\theta_l \quad l \in \{\mathrm{PF}, \mathrm{NF}, \mathrm{PR}, \mathrm{NR}\} \\
  T_{\mathrm{B}j} &= \dfrac{N_{\mathrm{B}j}}{f^\mathrm{sys}} \\
  T_{\mathrm{C}j} &= \max\left(\dfrac{N_{\mathrm{C}j}}{f^\mathrm{sys}}, \epsilon_T\right) \\
  T_w &= 5 \times 10^{-2} \\
  T_{\mathrm{C}j}^{\max} &= T_{\mathrm{C}j} + 2T_w \\
  \epsilon_S &= 10^{-6} \\
  T_r &= 5 \times 10^{-3} \\
  T_s &= 5 \times 10^{-3}
\end{aligned}
```

## Model Ports

Name       | Port   | Init  | Description
-----------|--------|-------|------------------------------------------------
`bus`      | Bus    | Known | Terminal bus voltage
`ir`       | Input  | Known | Measured current, real component; required
`ii`       | Input  | Known | Measured current, imaginary component; required
`zb1`      | Input  | Known | Zone 1 of the far relay
`zb2`      | Input  | Known | Zone 2 of the far relay
`zb3`      | Input  | Known | Zone 3 of the far relay
`trip`     | Output | Known | Trip command of the direct trip; required
`transfer` | Output | Known | Trip command of the transfer trip
`za1`      | Output | Known | Zone 1 after its pickup time
`za2`      | Output | Known | Zone 2 after its pickup time
`za3`      | Output | Known | Zone 3 after its pickup time

## Model Variables

### Internal Variables

#### Differential

Symbol            | Units | Description                       | Note
------------------|-------|-----------------------------------|-----------------------------
$x_k$             | [-]   | Normalized timer k                | k = 1, ..., 4
$x_{\mathrm{B}j}$ | [-]   | Normalized breaker timer j        | j = 1, 2
$x_{\mathrm{C}j}$ | [s]   | Reclosing clock j                 | j = 1, 2
$s_1$             | [-]   | Trip command of the direct trip   | Published through `trip`
$s_2$             | [-]   | Trip command of the transfer trip | Published through `transfer`

#### Algebraic

Symbol            | Units | Description                  | Note
------------------|-------|------------------------------|------------------------
$z_{\mathrm{A}1}$ | [-]   | Zone 1 after its pickup time | Published through `za1`
$z_{\mathrm{A}2}$ | [-]   | Zone 2 after its pickup time | Published through `za2`
$z_{\mathrm{A}3}$ | [-]   | Zone 3 after its pickup time | Published through `za3`

### External Variables

#### Differential

None.

#### Algebraic

Symbol            | Units  | Description                           | Note
------------------|--------|---------------------------------------|----------------------------------------
$V_r$             | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$             | [p.u.] | Terminal voltage, imaginary component | Bus input
$I_r$             | [p.u.] | Measured current, real component      | Signal port `ir`; positive into the bus
$I_i$             | [p.u.] | Measured current, imaginary component | Signal port `ii`; positive into the bus
$z_{\mathrm{B}1}$ | [-]    | Zone 1 of the far relay               | Signal port `zb1`
$z_{\mathrm{B}2}$ | [-]    | Zone 2 of the far relay               | Signal port `zb2`
$z_{\mathrm{B}3}$ | [-]    | Zone 3 of the far relay               | Signal port `zb3`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`below`](../../../../CommonMath.md#below), [`inside`](../../../../CommonMath.md#inside), [`latch`](../../../../CommonMath.md#latch), [`sigmoid`](../../../../CommonMath.md#logistic-function).

$P$ and $Q$ are the power from the bus into the line. $A_k$ and $N_k$ are the
components of the apparent impedance along and normal to the angle of the zone,
multiplied by the squared current.

```math
\begin{aligned}
  P &= -(V_r I_r + V_i I_i) \\
  Q &= -(V_i I_r - V_r I_i) \\
  S &= \sqrt{P^2 + Q^2 + \epsilon_S^2} \\
  E_C^2 &= V_r^2 + V_i^2 \\
  I_m^2 &= I_r^2 + I_i^2 \\
  d_l &= \dfrac{1}{E_C^2 + z_l^2 I_m^2 + \epsilon_S}(E_C^2 - z_l^2 I_m^2) \quad l \in \{\mathrm{F}, \mathrm{R}\} \\
  p_\mathrm{F} &= \sigma(d_\mathrm{F})\,\sigma\left(\dfrac{1}{S}(P\sin\phi_\mathrm{PF} - Q\cos\phi_\mathrm{PF})\right)\sigma\left(\dfrac{1}{S}(Q\cos\phi_\mathrm{NF} - P\sin\phi_\mathrm{NF})\right) \\
  p_\mathrm{R} &= \sigma(d_\mathrm{R})\,\sigma\left(\dfrac{1}{S}(Q\cos\phi_\mathrm{PR} - P\sin\phi_\mathrm{PR})\right)\sigma\left(\dfrac{1}{S}(P\sin\phi_\mathrm{NR} - Q\cos\phi_\mathrm{NR})\right) \\
  p_L &= n_\mathrm{le}\left[1 - (1 - p_\mathrm{F})(1 - p_\mathrm{R})\right] \\
  A_k &= P\cos\phi_k + Q\sin\phi_k \\
  N_k &= Q\cos\phi_k - P\sin\phi_k \\
  D_k &= E_C^2 + c_k^2 I_m^2 - 2c_k A_k \\
  d_{Mk} &= \dfrac{1}{D_k + r_k^2 I_m^2 + \epsilon_S}\left[r_k^2 I_m^2 - D_k + \kappa_k\left(\sqrt{N_k^2 + \epsilon_S^2} - \epsilon_S\right) - \epsilon_S\right] \\
  D_{Ak} &= (A_k - c_k I_m^2)^2 + \epsilon_S^2 \\
  D_{Nk} &= N_k^2 + \epsilon_S^2 \\
  d_{Ak} &= \dfrac{1}{D_{Ak} + r_k^2 I_m^4}(r_k^2 I_m^4 - D_{Ak}) \\
  d_{Nk} &= \dfrac{1}{D_{Nk} + b_k^2 I_m^4}(b_k^2 I_m^4 - D_{Nk}) \\
  d_{Xk} &= \dfrac{1}{S}\left[\zeta_k(Q - w_k I_m^2) - \epsilon_S\right] \\
  p_{Sk} &= \begin{cases} \sigma(d_{Mk}) & n_{\mathrm{S}k} \in \{0, 3\} \\
  \sigma(d_{Ak})\,\sigma(d_{Nk}) & n_{\mathrm{S}k} = 1 \\
  \sigma(d_{Xk}) & n_{\mathrm{S}k} = 2 \end{cases} \\
  p_{Dk} &= 1 - m_{Dk}\left[1 - \sigma\left(\dfrac{A_k}{S}\right)\right] \\
  p_{Ik} &= 1 - m_{Ik}\left[1 - \sigma\left(\dfrac{I_m^2}{i_{\mathrm{p}k}^2} - 1\right)\right] \\
  p_k &= m_k p_{Sk} p_{Dk} p_{Ik}(1 - p_L) \\
  f_k &= \dfrac{p_k}{T_k} - \dfrac{1}{T_r}(1 - p_k)x_k \\
  p_\mathrm{B} &= \prod_{i=0}^{3}\left\{1 - m_{\mathrm{B}i}\left[1 - \sigma\left(\dfrac{1}{S}(\nu_{Ri}P + \nu_{Xi}Q - \nu_{0i}I_m^2)\right)\right]\right\} \\
  z_k &= p_\mathrm{B}\,\sigma(x_k - 1) \\
  g &= s_{\mathrm{T}0} + s_{\mathrm{T}2}z_{\mathrm{B}2} + s_{\mathrm{T}3}z_{\mathrm{B}1} + s_{\mathrm{T}4}(1 - z_{\mathrm{B}3}) \\
  a &= 1 - (1 - z_1)(1 - g z_2)(1 - s_{\mathrm{T}0}z_3)(1 - s_{\mathrm{T}0}z_4) \\
  b_j &= m_{\mathrm{C}j}\,\text{inside}(x_{\mathrm{C}j};\, T_{\mathrm{C}j}, T_{\mathrm{C}j} + T_w) \\
  z_{\mathrm{B}j} &= \sigma(x_{\mathrm{B}j} - 1) \\
  a_j &= \sigma(x_{\mathrm{B}j} - 2) \\
  f_{\mathrm{B}j} &= (1 - b_j)\left\{(1 - z_{\mathrm{B}j})\left[\dfrac{a}{T_s} - \dfrac{1}{T_r}(1 - a)x_{\mathrm{B}j}\right] + \dfrac{z_{\mathrm{B}j}}{T_{\mathrm{B}j}}\right\} - \dfrac{b_j}{T_r}x_{\mathrm{B}j} \\
  f_{\mathrm{C}j} &= m_{\mathrm{C}j}\left[1 - (1 - a_j)\,\text{below}\left(\dfrac{x_{\mathrm{C}j}}{T_{\mathrm{C}j}};\, \dfrac{1}{2}\right)\right]
\end{aligned}
```

The timer $x_{\mathrm{B}j}$ seals the trip in at 1 and covers the breaker time
from 1 to 2. The clock $x_{\mathrm{C}j}$ starts with the opening of the breaker,
resets the trip at $T_{\mathrm{C}j}$, and then stays at its limit, so a second
trip is permanent. The relay does not trip for $T_w$ after the reclosure.

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_k + \text{antiwindup}(x_k, f_k;\, 0, 1) \quad k = 1, \dots, 4 \\
  0 &= -\dot{x}_{\mathrm{B}j} + \text{antiwindup}(x_{\mathrm{B}j}, f_{\mathrm{B}j};\, 0, 2) \quad j = 1, 2 \\
  0 &= -\dot{x}_{\mathrm{C}j} + \text{antiwindup}(x_{\mathrm{C}j}, f_{\mathrm{C}j};\, 0, T_{\mathrm{C}j}^{\max}) \quad j = 1, 2 \\
  0 &= -\dot{s}_1 + \dfrac{1}{T_s}\text{latch}(s_1, s_A a_1, b_1) \\
  0 &= -\dot{s}_2 + \dfrac{1}{T_s}\text{latch}(s_2, s_A a_2, b_2)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -z_{\mathrm{A}1} + z_1 \\
  0 &= -z_{\mathrm{A}2} + z_2 \\
  0 &= -z_{\mathrm{A}3} + z_3
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol            | Units  | JSON       | Description                           | Default
------------------|--------|------------|---------------------------------------|--------
$s_1$             | [-]    | `trip`     | Trip command of the direct trip       | 0.0
$s_2$             | [-]    | `transfer` | Trip command of the transfer trip     | 0.0
$z_{\mathrm{A}1}$ | [-]    | `za1`      | Zone 1 after its pickup time          | 0.0
$z_{\mathrm{A}2}$ | [-]    | `za2`      | Zone 2 after its pickup time          | 0.0
$z_{\mathrm{A}3}$ | [-]    | `za3`      | Zone 3 after its pickup time          | 0.0
$I_r$             | [p.u.] | `ir`       | Measured current, real component      | 0.0
$I_i$             | [p.u.] | `ii`       | Measured current, imaginary component | 0.0
$z_{\mathrm{B}1}$ | [-]    | `zb1`      | Zone 1 of the far relay               | 0.0
$z_{\mathrm{B}2}$ | [-]    | `zb2`      | Zone 2 of the far relay               | 0.0
$z_{\mathrm{B}3}$ | [-]    | `zb3`      | Zone 3 of the far relay               | 0.0

### Input Initialization

```math
\begin{aligned}
  V_r, V_i &\leftarrow \text{terminal bus voltage}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  x_k &\leftarrow 0 \\
  x_{\mathrm{B}j} &\leftarrow 0 \\
  x_{\mathrm{C}j} &\leftarrow 0
\end{aligned}
```

### Initialization Validation

```math
\begin{aligned}
  m_{\mathrm{C}1}s_1 &= 0 \\
  m_{\mathrm{C}2}s_2 &= 0 \\
  z_{\mathrm{A}k} &= 0
\end{aligned}
```

## Monitors

Monitor      | Units | Description                          | Note
-------------|-------|--------------------------------------|------
`trip`       | [-]   | Trip command of the direct trip      | $s_1$
`transfer`   | [-]   | Trip command of the transfer trip    | $s_2$
`alarm`      | [-]   | Trip command before the no-trip flag | $a_1$
`x1` to `x4` | [-]   | Normalized timer k                   | $x_k$
