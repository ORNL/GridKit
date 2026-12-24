# LDEV1

LDEV1 is an aggregate load of electric vehicle chargers, computers, or other
power electronic devices, with voltage washouts, a frequency droop, and four
parallel current-limited paths of different voltage dependence. No path ceases
or reconnects, so the model does not show the loss and recovery of load after a
voltage dip.

## Notes

- `FcA`, `FcB`, and `FcC` must be 0. The cease and reconnect logic of paths A,
  B, and C (`Vc`, `Tc`, `Tdelay`, `Vr`, `Tr`, and `Tramp`) needs timers and is
  not modeled, so every path behaves as path D.
- The initial active power divided by `Lfm` is the power base.
- The model is a stand-alone load, for which the text of the page takes the
  whole initial reactive power as $Q_\mathrm{init}$. `QPratio` applies inside a
  component-based load only and is omitted. Fig. 1 shows the constant current
  $I_{qvextra}$ for the part of the reactive power beyond `QPratio`; it is not
  modeled.
- PowerWorld replaces the load by a constant impedance for an initial voltage
  below its option `MinVoltILoad` and for an initial active power of 0. The
  model rejects an initial active power that is not positive and keeps its
  constant current down to zero voltage.
- The smooth deadband is evaluated on the system frequency base
  $f^\mathrm{sys}$.
- `ndelt` is not used by PowerWorld and is omitted.

## Block Diagram

![LDEV1 load block diagram](../../../../../docs/Figures/PhasorDynamics/LDEV1/diagram.png)

Figure 1: LDEV1 load model. Figure courtesy of the
[PowerWorld LDEV1 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Load%20Characteristic%20LDEV1.htm).

## Model Parameters

Symbol             | Units  | JSON     | Description                                     | Typical Value | Note
-------------------|--------|----------|-------------------------------------------------|---------------|----------------------------
$L_\mathrm{fm}$    | [-]    | `Lfm`    | Ratio of initial active power to power base     | 0.8           | Values below 0.001 select 1
$T_\mathrm{fltr}$  | [s]    | `Tfltr`  | Voltage and frequency measurement time constant | 0.02          |
$d_\mathrm{bd}$    | [p.u.] | `Dbd`    | Frequency deadband half-width                   | 0.0           |
$K_\mathrm{droop}$ | [p.u.] | `Kdroop` | Frequency droop gain                            | 0.0           |
$K_{vp}$           | [s]    | `Kvp`    | Active-power washout gain                       | 0.0           |
$T_{vp}$           | [s]    | `Tvp`    | Active-power washout time constant              | 0.1           | 0 removes the washout
$K_{vq}$           | [s]    | `Kvq`    | Reactive-power washout gain                     | 0.0           |
$T_{vq}$           | [s]    | `Tvq`    | Reactive-power washout time constant            | 0.1           | 0 removes the washout
$T_a$              | [s]    | `Ta`     | Lead time constant                              | 0.0           | Not used when $T_b = 0$
$T_b$              | [s]    | `Tb`     | Lag time constant                               | 0.02          |
$F_{rA}$           | [-]    | `FrA`    | Fraction of path A                              | 0.25          |
$F_{rB}$           | [-]    | `FrB`    | Fraction of path B                              | 0.25          |
$F_{rC}$           | [-]    | `FrC`    | Fraction of path C                              | 0.25          |
$n_{PA}$           | [-]    | `nPA`    | Active-power voltage exponent of path A         | 0.0           |
$n_{QA}$           | [-]    | `nQA`    | Reactive-power voltage exponent of path A       | 0.0           |
$n_{PB}$           | [-]    | `nPB`    | Active-power voltage exponent of path B         | 1.0           |
$n_{QB}$           | [-]    | `nQB`    | Reactive-power voltage exponent of path B       | 1.0           |
$n_{PC}$           | [-]    | `nPC`    | Active-power voltage exponent of path C         | 2.0           |
$n_{QC}$           | [-]    | `nQC`    | Reactive-power voltage exponent of path C       | 2.0           |
$n_{PD}$           | [-]    | `nPD`    | Active-power voltage exponent of path D         | 0.0           |
$n_{QD}$           | [-]    | `nQD`    | Reactive-power voltage exponent of path D       | 1.0           |
$F_{cA}$           | [-]    | `FcA`    | Fraction of path A that ceases                  | 0.0           | Must be 0
$F_{cB}$           | [-]    | `FcB`    | Fraction of path B that ceases                  | 0.0           | Must be 0
$F_{cC}$           | [-]    | `FcC`    | Fraction of path C that ceases                  | 0.0           | Must be 0
$I_p^{\max}$       | [p.u.] | `Ipmax`  | Maximum active current                          | 1.0           |
$I_p^{\min}$       | [p.u.] | `Ipmin`  | Minimum active current                          | 0.0           |
$I_q^{\max}$       | [p.u.] | `Iqmax`  | Maximum reactive current                        | 0.66          |
$I_q^{\min}$       | [p.u.] | `Iqmin`  | Minimum reactive current                        | -0.66         |
$T_\mathrm{num}$   | [s]    | `Tnum`   | Output current time constant                    | 0.02          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{fltr}, T_{vp}, T_{vq}, T_b, T_\mathrm{num}\} \\
  L_\mathrm{fm}, d_\mathrm{bd}, T_a, F_{rA}, F_{rB}, F_{rC} &\ge 0 \\
  F_{rA} + F_{rB} + F_{rC} &\le 1 \\
  F_{cA}, F_{cB}, F_{cC} &= 0 \\
  I_p^{\min} < I_p^{\max},\; I_q^{\min} &< I_q^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  L_\mathrm{fm}^\ast &= \begin{cases} L_\mathrm{fm} & L_\mathrm{fm} \ge 10^{-3} \\
  1 & L_\mathrm{fm} < 10^{-3} \end{cases} \\
  G_{vp} &= \begin{cases} K_{vp} / T_{vp} & T_{vp} > \epsilon_T \\
  0 & T_{vp} \le \epsilon_T \end{cases} \\
  G_{vq} &= \begin{cases} K_{vq} / T_{vq} & T_{vq} > \epsilon_T \\
  0 & T_{vq} \le \epsilon_T \end{cases} \\
  T_a^\ast &= \begin{cases} T_a & T_b > \epsilon_T \\
  0 & T_b \le \epsilon_T \end{cases} \\
  F_{rD} &= 1 - F_{rA} - F_{rB} - F_{rC} \\
  V^{\min} &= 10^{-3}
\end{aligned}
```

## Model Ports

Name   | Port  | Init  | Description
-------|-------|-------|---------------------------------
`bus`  | Bus   | Known | Terminal bus voltage
`freq` | Input | Known | Bus frequency, absolute per unit

## Model Variables

### Internal Variables

#### Differential

Symbol              | Units  | Description                                    | Note
--------------------|--------|------------------------------------------------|------------------------------------------------------
$x_1$               | [p.u.] | Active-power lead-lag state                    | State 1 in Fig. 1
$x_2$               | [p.u.] | Reactive-power lead-lag state                  | State 2 in Fig. 1
$x_P$               | [p.u.] | Active-power washout state                     | State 3 in Fig. 1
$x_Q$               | [p.u.] | Reactive-power washout state                   | State 4 in Fig. 1
$\omega_\mathrm{f}$ | [p.u.] | Filtered frequency deviation                   | State 5 in Fig. 1
$V_\mathrm{f}$      | [p.u.] | Filtered terminal voltage                      | State 6 in Fig. 1
$I_{pA}$            | [p.u.] | Active current of path A before its fraction   | State 7 in Fig. 1 is $F_{rA} I_{pA}$; component base
$I_{qA}$            | [p.u.] | Reactive current of path A before its fraction | State 8 in Fig. 1 is $F_{rA} I_{qA}$; component base
$I_{pB}$            | [p.u.] | Active current of path B before its fraction   | State 9 in Fig. 1 is $F_{rB} I_{pB}$; component base
$I_{qB}$            | [p.u.] | Reactive current of path B before its fraction | State 10 in Fig. 1 is $F_{rB} I_{qB}$; component base
$I_{pC}$            | [p.u.] | Active current of path C before its fraction   | State 11 in Fig. 1 is $F_{rC} I_{pC}$; component base
$I_{qC}$            | [p.u.] | Reactive current of path C before its fraction | State 12 in Fig. 1 is $F_{rC} I_{qC}$; component base
$I_{pD}$            | [p.u.] | Active current of path D before its fraction   | State 13 in Fig. 1 is $F_{rD} I_{pD}$; component base
$I_{qD}$            | [p.u.] | Reactive current of path D before its fraction | State 14 in Fig. 1 is $F_{rD} I_{qD}$; component base

#### Algebraic

Symbol | Units  | Description                           | Note
-------|--------|---------------------------------------|------------
$I_r$  | [p.u.] | Terminal current, real component      | System base
$I_i$  | [p.u.] | Terminal current, imaginary component | System base

### External Variables

#### Differential

None.

#### Algebraic

Symbol | Units  | Description                           | Note
-------|--------|---------------------------------------|-------------------
$V_r$  | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$  | [p.u.] | Terminal voltage, imaginary component | Bus input
$f$    | [p.u.] | Bus frequency, absolute per unit      | Signal port `freq`

## Model Equations

Functions: [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`leadlag`](../../../../CommonMath.md#lead-lag), [`max`](../../../../CommonMath.md#maximum).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  \omega_\mathrm{db} &= \dfrac{1}{f^\mathrm{sys}}\text{deadband2}(f^\mathrm{sys}\omega_\mathrm{f};\, -f^\mathrm{sys}d_\mathrm{bd}, f^\mathrm{sys}d_\mathrm{bd}) \\
  P_\mathrm{in} &= P_\mathrm{init} + K_\mathrm{droop}\omega_\mathrm{db} + G_{vp}(E_C - x_P) \\
  Q_\mathrm{in} &= Q_\mathrm{init} + G_{vq}(E_C - x_Q) \\
  P_\mathrm{ctrl} &= \text{leadlag}(P_\mathrm{in}, x_1;\, T_a^\ast, T_b) \\
  Q_\mathrm{ctrl} &= \text{leadlag}(Q_\mathrm{in}, x_2;\, T_a^\ast, T_b) \\
  V_D &= \text{max}(V_\mathrm{f}, V^{\min}) \\
  I_{pvA} &= \text{clamp}\left(\dfrac{P_\mathrm{ctrl}}{V_D}\left(\dfrac{V_D}{V_\mathrm{init}}\right)^{n_{PA}};\, I_p^{\min}, I_p^{\max}\right) \\
  I_{qvA} &= \text{clamp}\left(\dfrac{Q_\mathrm{ctrl}}{V_D}\left(\dfrac{V_D}{V_\mathrm{init}}\right)^{n_{QA}};\, I_q^{\min}, I_q^{\max}\right) \\
  I_{pvB} &= \text{clamp}\left(\dfrac{P_\mathrm{ctrl}}{V_D}\left(\dfrac{V_D}{V_\mathrm{init}}\right)^{n_{PB}};\, I_p^{\min}, I_p^{\max}\right) \\
  I_{qvB} &= \text{clamp}\left(\dfrac{Q_\mathrm{ctrl}}{V_D}\left(\dfrac{V_D}{V_\mathrm{init}}\right)^{n_{QB}};\, I_q^{\min}, I_q^{\max}\right) \\
  I_{pvC} &= \text{clamp}\left(\dfrac{P_\mathrm{ctrl}}{V_D}\left(\dfrac{V_D}{V_\mathrm{init}}\right)^{n_{PC}};\, I_p^{\min}, I_p^{\max}\right) \\
  I_{qvC} &= \text{clamp}\left(\dfrac{Q_\mathrm{ctrl}}{V_D}\left(\dfrac{V_D}{V_\mathrm{init}}\right)^{n_{QC}};\, I_q^{\min}, I_q^{\max}\right) \\
  I_{pvD} &= \text{clamp}\left(\dfrac{P_\mathrm{ctrl}}{V_D}\left(\dfrac{V_D}{V_\mathrm{init}}\right)^{n_{PD}};\, I_p^{\min}, I_p^{\max}\right) \\
  I_{qvD} &= \text{clamp}\left(\dfrac{Q_\mathrm{ctrl}}{V_D}\left(\dfrac{V_D}{V_\mathrm{init}}\right)^{n_{QD}};\, I_q^{\min}, I_q^{\max}\right) \\
  I_p &= F_{rA} I_{pA} + F_{rB} I_{pB} + F_{rC} I_{pC} + F_{rD} I_{pD} \\
  I_q &= F_{rA} I_{qA} + F_{rB} I_{qB} + F_{rC} I_{qC} + F_{rD} I_{qD}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_1 + \dfrac{1}{T_b}(P_\mathrm{in} - x_1) \\
  0 &= -\dot{x}_2 + \dfrac{1}{T_b}(Q_\mathrm{in} - x_2) \\
  0 &= -\dot{x}_P + \dfrac{1}{T_{vp}}(E_C - x_P) \\
  0 &= -\dot{x}_Q + \dfrac{1}{T_{vq}}(E_C - x_Q) \\
  0 &= -\dot{\omega}_\mathrm{f} + \dfrac{1}{T_\mathrm{fltr}}\left[f - 1 - \omega_\mathrm{f}\right] \\
  0 &= -\dot{V}_\mathrm{f} + \dfrac{1}{T_\mathrm{fltr}}(E_C - V_\mathrm{f}) \\
  0 &= -\dot{I}_{pA} + \dfrac{1}{T_\mathrm{num}}(I_{pvA} - I_{pA}) \\
  0 &= -\dot{I}_{qA} + \dfrac{1}{T_\mathrm{num}}(I_{qvA} - I_{qA}) \\
  0 &= -\dot{I}_{pB} + \dfrac{1}{T_\mathrm{num}}(I_{pvB} - I_{pB}) \\
  0 &= -\dot{I}_{qB} + \dfrac{1}{T_\mathrm{num}}(I_{qvB} - I_{qB}) \\
  0 &= -\dot{I}_{pC} + \dfrac{1}{T_\mathrm{num}}(I_{pvC} - I_{pC}) \\
  0 &= -\dot{I}_{qC} + \dfrac{1}{T_\mathrm{num}}(I_{qvC} - I_{qC}) \\
  0 &= -\dot{I}_{pD} + \dfrac{1}{T_\mathrm{num}}(I_{pvD} - I_{pD}) \\
  0 &= -\dot{I}_{qD} + \dfrac{1}{T_\mathrm{num}}(I_{qvD} - I_{qD})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{base} I_r - \dfrac{1}{E_C}(V_r I_p + V_i I_q) \\
  0 &= -k_\mathrm{base} I_i - \dfrac{1}{E_C}(V_i I_p - V_r I_q)
\end{aligned}
```

### External Equations

```math
\begin{aligned}
  \Delta I_r^\mathrm{bus} &+= I_r \\
  \Delta I_i^\mathrm{bus} &+= I_i
\end{aligned}
```

## Initialization

### Initial Values

Symbol | Units  | JSON         | Description                                                    | Default
-------|--------|--------------|----------------------------------------------------------------|--------
$I_r$  | [p.u.] | `ir`         | Initial real terminal current into the bus on system base      |
$I_i$  | [p.u.] | `ii`         | Initial imaginary terminal current into the bus on system base |
       | -      | `in_service` | Initial service status                                         | `true`
$f$    | [p.u.] | `freq`       | Bus frequency, absolute per unit                               | 1.0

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
  P_\mathrm{tot} &\leftarrow -(V_r I_r + V_i I_i) \\
  k_\mathrm{base} &\leftarrow \dfrac{L_\mathrm{fm}^\ast}{P_\mathrm{tot}} \\
  V_\mathrm{init} &\leftarrow E_C \\
  \omega_\mathrm{f} &\leftarrow f - 1 \\
  V_\mathrm{f} &\leftarrow E_C \\
  x_P &\leftarrow E_C \\
  x_Q &\leftarrow E_C \\
  V_D &\leftarrow \text{max}(V_\mathrm{f}, V^{\min}) \\
  x_1 &\leftarrow \dfrac{L_\mathrm{fm}^\ast}{V_\mathrm{init}}V_D \\
  Q_\mathrm{tot} &\leftarrow -(V_i I_r - V_r I_i) \\
  x_2 &\leftarrow \dfrac{k_\mathrm{base}Q_\mathrm{tot}}{V_\mathrm{init}}V_D \\
  \omega_\mathrm{db} &\leftarrow \dfrac{1}{f^\mathrm{sys}}\text{deadband2}(f^\mathrm{sys}\omega_\mathrm{f};\, -f^\mathrm{sys}d_\mathrm{bd}, f^\mathrm{sys}d_\mathrm{bd}) \\
  P_\mathrm{in} &\leftarrow P_\mathrm{init} + K_\mathrm{droop}\omega_\mathrm{db} + G_{vp}(E_C - x_P) \\
  P_\mathrm{ctrl} &\leftarrow \text{leadlag}(P_\mathrm{in}, x_1;\, T_a^\ast, T_b) \\
  I_{pvA} &\leftarrow \text{clamp}\left(\dfrac{P_\mathrm{ctrl}}{V_D}\left(\dfrac{V_D}{V_\mathrm{init}}\right)^{n_{PA}};\, I_p^{\min}, I_p^{\max}\right) \\
  I_{pA} &\leftarrow I_{pvA} \\
  I_{pvB} &\leftarrow \text{clamp}\left(\dfrac{P_\mathrm{ctrl}}{V_D}\left(\dfrac{V_D}{V_\mathrm{init}}\right)^{n_{PB}};\, I_p^{\min}, I_p^{\max}\right) \\
  I_{pB} &\leftarrow I_{pvB} \\
  I_{pvC} &\leftarrow \text{clamp}\left(\dfrac{P_\mathrm{ctrl}}{V_D}\left(\dfrac{V_D}{V_\mathrm{init}}\right)^{n_{PC}};\, I_p^{\min}, I_p^{\max}\right) \\
  I_{pC} &\leftarrow I_{pvC} \\
  I_{pvD} &\leftarrow \text{clamp}\left(\dfrac{P_\mathrm{ctrl}}{V_D}\left(\dfrac{V_D}{V_\mathrm{init}}\right)^{n_{PD}};\, I_p^{\min}, I_p^{\max}\right) \\
  I_{pD} &\leftarrow I_{pvD} \\
  P_\mathrm{init} &\leftarrow x_1 - K_\mathrm{droop}\omega_\mathrm{db} \\
  Q_\mathrm{init} &\leftarrow x_2 \\
  Q_\mathrm{in} &\leftarrow Q_\mathrm{init} + G_{vq}(E_C - x_Q) \\
  Q_\mathrm{ctrl} &\leftarrow \text{leadlag}(Q_\mathrm{in}, x_2;\, T_a^\ast, T_b) \\
  I_{qvA} &\leftarrow \text{clamp}\left(\dfrac{Q_\mathrm{ctrl}}{V_D}\left(\dfrac{V_D}{V_\mathrm{init}}\right)^{n_{QA}};\, I_q^{\min}, I_q^{\max}\right) \\
  I_{qA} &\leftarrow I_{qvA} \\
  I_{qvB} &\leftarrow \text{clamp}\left(\dfrac{Q_\mathrm{ctrl}}{V_D}\left(\dfrac{V_D}{V_\mathrm{init}}\right)^{n_{QB}};\, I_q^{\min}, I_q^{\max}\right) \\
  I_{qB} &\leftarrow I_{qvB} \\
  I_{qvC} &\leftarrow \text{clamp}\left(\dfrac{Q_\mathrm{ctrl}}{V_D}\left(\dfrac{V_D}{V_\mathrm{init}}\right)^{n_{QC}};\, I_q^{\min}, I_q^{\max}\right) \\
  I_{qC} &\leftarrow I_{qvC} \\
  I_{qvD} &\leftarrow \text{clamp}\left(\dfrac{Q_\mathrm{ctrl}}{V_D}\left(\dfrac{V_D}{V_\mathrm{init}}\right)^{n_{QD}};\, I_q^{\min}, I_q^{\max}\right) \\
  I_{qD} &\leftarrow I_{qvD}
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|--------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | System base
`q`     | [p.u.] | Reactive power into the bus           | System base
`vfilt` | [p.u.] | Filtered terminal voltage             | $V_\mathrm{f}$
