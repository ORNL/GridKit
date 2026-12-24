# UCCPSS

UCCPSS is the single-shaft combined-cycle plant of CIGRE Technical Brochure
238. It joins the UCBGT gas turbine-governor with one UHRSG heat recovery steam
turbine on one generator.

## Notes

- `pref` is LSet and `pmwset` is MWSet in Fig. 1.
- The initial `pmech` is split so that the steam turbine is in equilibrium with
  the exhaust heat of the gas turbine.
- The three controllers use the non-windup form of IEEE 421.5-2016 Fig. E.8(b).
  Each integral state follows the selected fuel demand $F_\mathrm{v}$ through a
  lag of proportional over integral gain, so an idle controller rests at
  $F_\mathrm{v}$ plus its proportional term. The proportional gains must be
  positive.
- A zero integral gain gives a proportional controller with a zero integral
  state.
- The limits `Fmax` and `FMin` of the three controllers are applied once, after
  the low-value select.
- `Dbd` and `Err` apply to the speed error. The smooth deadband and the limits
  in speed units are evaluated on the system frequency base $f^\mathrm{sys}$.
- The speed points `x1`, `x2` and `x3` are absolute speeds. The curve $F$ is
  constant beyond its end points.
- `Fm` is a constant. The option of a fuel flow proportional to speed is not
  modeled.
- The pressure controller uses the non-windup form of IEEE 421.5-2016 Fig.
  E.8(b). Its integral state follows the limited output through a lag of
  proportional over integral gain, so both gains must be positive. The limits 0
  and 1 then also confine the valve.
- `Pref` is the minimum steam pressure. The valve is fully open above it and
  regulates the pressure at it. `paux` adds to the pressure error.

## Block Diagram

![UCCPSS governor block diagram](../../../../../docs/Figures/PhasorDynamics/UCCPSS/diagram.png)

Figure 1: UCCPSS governor model. Figure courtesy of the
[PowerWorld UCCPSS model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20UCCPSS.htm).

## Model Parameters

Symbol                | Units    | JSON      | Description                                    | Typical Value | Note
----------------------|----------|-----------|------------------------------------------------|---------------|-------------------------------------------------------------
$R_P$                 | [p.u.]   | `Rp`      | Electrical power feedback droop                | 0.0           |
$T_P$                 | [s]      | `Tp`      | Electrical power feedback time constant        | 0.1           |
$R_V$                 | [p.u.]   | `Rv`      | Governor feedback droop                        | 0.06          |
$K_\mathrm{MWP}$      | [p.u.]   | `Kmwp`    | Outer power loop proportional gain             | 0.0           |
$K_\mathrm{MWI}$      | [p.u./s] | `Kmwi`    | Outer power loop integral gain                 | 0.0           |
$r_f^{\max}$          | [p.u.]   | `rfmax`   | Maximum outer power loop output                | 0.05          |
$r_f^{\min}$          | [p.u.]   | `rfmin`   | Minimum outer power loop output                | -0.05         |
$D$                   | [p.u.]   | `Dbd`     | Speed error deadband half-width                | 0.0           | Magnitude is used
$E$                   | [p.u.]   | `Err`     | Speed error limit                              | 0.05          | Magnitude is used
$T_A$                 | [s]      | `Ta`      | Acceleration differentiator time constant      | 0.1           |
$a_\mathrm{set}$      | [p.u./s] | `aset`    | Acceleration limit set-point                   | 0.01          |
$K_\mathrm{PG}$       | [p.u.]   | `Kpg`     | Speed governor proportional gain               | 10.0          |
$K_\mathrm{IG}$       | [p.u./s] | `Kig`     | Speed governor integral gain                   | 2.0           |
$K_\mathrm{DG}$       | [s]      | `Kdg`     | Speed governor derivative gain                 | 0.0           |
$T_\mathrm{DG}$       | [s]      | `Tdg`     | Speed governor derivative time constant        | 0.1           |
$K_\mathrm{PA}$       | [s]      | `Kpa`     | Acceleration control proportional gain         | 10.0          |
$K_\mathrm{IA}$       | [p.u.]   | `Kia`     | Acceleration control integral gain             | 10.0          |
$K_\mathrm{PT}$       | [p.u.]   | `Kpt`     | Temperature control proportional gain          | 1.0           |
$K_\mathrm{IT}$       | [p.u./s] | `Kit`     | Temperature control integral gain              | 0.2           |
$F^{\max}$            | [p.u.]   | `Fmax`    | Maximum fuel flow demand                       | 1.0           |
$F^{\min}$            | [p.u.]   | `FMin`    | Minimum fuel flow demand                       | 0.1           |
$T_\mathrm{lim}$      | [p.u.]   | `Tlimit`  | Temperature limit                              | 0.8667        | Fuel flow at rated power, $1 / K_\mathrm{T} + W_\mathrm{fo}$
$T_\mathrm{thcp}$     | [s]      | `Tthcp`   | Thermocouple time constant                     | 2.5           |
$T_N$                 | [s]      | `TnGT`    | Heat transfer lead time constant               | 10.0          |
$T_D$                 | [s]      | `TdGT`    | Heat transfer lag time constant                | 15.0          |
$T_V$                 | [s]      | `TvGT`    | Fuel system time constant                      | 0.5           |
$V^{\max}$            | [p.u.]   | `Vmax`    | Maximum valve opening                          | 1.0           |
$V^{\min}$            | [p.u.]   | `Vmin`    | Minimum valve opening                          | 0.1           |
$F_\mathrm{m}$        | [p.u.]   | `Fm`      | Fuel flow multiplier                           | 1.0           |
$W_\mathrm{fo}$       | [p.u.]   | `Wfo`     | Full-speed no-load fuel flow                   | 0.2           |
$K_\mathrm{T}$        | [p.u.]   | `Kt`      | Turbine gain                                   | 1.5           |
$T_\mathrm{n1}$       | [s]      | `Ttn1`    | First turbine numerator coefficient            | 0.0           |
$T_\mathrm{n2}$       | [s^2]    | `Ttn2`    | Second turbine numerator coefficient           | 0.0           |
$T_\mathrm{d1}$       | [s]      | `Ttd1`    | First turbine denominator coefficient          | 0.5           |
$T_\mathrm{d2}$       | [s^2]    | `Ttd2`    | Second turbine denominator coefficient         | 0.0           |
$X^{(1)}$             | [p.u.]   | `x1`      | Speed point 1 of the temperature curve         | 0.0           | All points zero: unit curve
$F_X^{(1)}$           | [p.u.]   | `Fx1`     | Output point 1 of the temperature curve        | 0.0           |
$X^{(2)}$             | [p.u.]   | `x2`      | Speed point 2 of the temperature curve         | 0.0           |
$F_X^{(2)}$           | [p.u.]   | `Fx2`     | Output point 2 of the temperature curve        | 0.0           |
$X^{(3)}$             | [p.u.]   | `x3`      | Speed point 3 of the temperature curve         | 0.0           |
$F_X^{(3)}$           | [p.u.]   | `Fx3`     | Output point 3 of the temperature curve        | 0.0           |
$T^\mathrm{rate}$     | [MW]     | `TrateGT` | Gas turbine-rating power base                  | 100.0         | Required
$P_\mathrm{gt}^{(1)}$ | [p.u.]   | `Pgt1`    | Gas turbine power at point 1 of the heat curve | 0.0           | All points zero: identity curve
$Q_\mathrm{gt}^{(1)}$ | [p.u.]   | `Qgt1`    | Heat at point 1 of the heat curve              | 0.0           |
$P_\mathrm{gt}^{(2)}$ | [p.u.]   | `Pgt2`    | Gas turbine power at point 2 of the heat curve | 0.0           |
$Q_\mathrm{gt}^{(2)}$ | [p.u.]   | `Qgt2`    | Heat at point 2 of the heat curve              | 0.0           |
$P_\mathrm{gt}^{(3)}$ | [p.u.]   | `Pgt3`    | Gas turbine power at point 3 of the heat curve | 0.0           |
$Q_\mathrm{gt}^{(3)}$ | [p.u.]   | `Qgt3`    | Heat at point 3 of the heat curve              | 0.0           |
$P_\mathrm{gt}^{(4)}$ | [p.u.]   | `Pgt4`    | Gas turbine power at point 4 of the heat curve | 0.0           |
$Q_\mathrm{gt}^{(4)}$ | [p.u.]   | `Qgt4`    | Heat at point 4 of the heat curve              | 0.0           |
$P_\mathrm{gt}^{(5)}$ | [p.u.]   | `Pgt5`    | Gas turbine power at point 5 of the heat curve | 0.0           |
$Q_\mathrm{gt}^{(5)}$ | [p.u.]   | `Qgt5`    | Heat at point 5 of the heat curve              | 0.0           |
$P_\mathrm{gt}^{(6)}$ | [p.u.]   | `Pgt6`    | Gas turbine power at point 6 of the heat curve | 0.0           |
$Q_\mathrm{gt}^{(6)}$ | [p.u.]   | `Qgt6`    | Heat at point 6 of the heat curve              | 0.0           |
$P_\mathrm{gt}^{(7)}$ | [p.u.]   | `Pgt7`    | Gas turbine power at point 7 of the heat curve | 0.0           |
$Q_\mathrm{gt}^{(7)}$ | [p.u.]   | `Qgt7`    | Heat at point 7 of the heat curve              | 0.0           |
$T_\mathrm{drum}$     | [s]      | `Tdrum`   | Drum time constant                             | 300.0         |
$K_m$                 | [p.u.]   | `Km`      | Pressure loss coefficient of the boiler tubes  | 0.15          |
$T_v^\mathrm{ST}$     | [s]      | `TvST`    | Steam valve time constant                      | 0.5           |
$K_p$                 | [p.u.]   | `Kp`      | Pressure controller proportional gain          | 10.0          |
$K_i$                 | [p.u./s] | `Ki`      | Pressure controller integral gain              | 2.0           |
$T_n^\mathrm{ST}$     | [s]      | `TnST`    | Steam turbine lead time constant               | 3.0           |
$T_d^\mathrm{ST}$     | [s]      | `TdST`    | Steam turbine lag time constant                | 10.0          |
$Q_s$                 | [p.u.]   | `Qs`      | Supplemental firing                            | 0.0           |
$B_v$                 | [p.u.]   | `Bv`      | Bypass valve position                          | 0.0           |
$P^{\min}$            | [p.u.]   | `Pref`    | Minimum steam pressure reference               | 0.5           |
$T^\mathrm{rate,ST}$  | [MW]     | `TrateST` | Steam turbine-rating power base                | 50.0          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_P, T_A, T_\mathrm{DG}, T_\mathrm{thcp}, T_D, T_V, T_\mathrm{d1}, T_\mathrm{drum}, T_v^\mathrm{ST}, T_d^\mathrm{ST}\} \\
  T^\mathrm{rate} &> 0 \\
  K_\mathrm{IG}, K_\mathrm{IA}, K_\mathrm{IT}, T_N, T_\mathrm{d2}, K_m, T_n^\mathrm{ST}, Q_s, B_v &\ge 0 \\
  r_f^{\min} &< 0 < r_f^{\max} \\
  E &\ne 0 \\
  K_\mathrm{PG}, K_\mathrm{PA}, K_\mathrm{PT} &> 0 \\
  F^{\min} &< F^{\max} \\
  V^{\min} &< V^{\max} \\
  F_\mathrm{m}, K_\mathrm{T} &> 0 \\
  T_\mathrm{d2} &> 0 \quad \text{when } T_\mathrm{n2} \ne 0 \\
  X^{(1)} &< X^{(2)} < X^{(3)} \quad \text{curve supplied} \\
  F_X^{(k)} &> 0 \quad \text{curve supplied} \\
  P_\mathrm{gt}^{(k)} &< P_\mathrm{gt}^{(k+1)} \quad k \in \{1, \ldots, 6\},\ \text{curve supplied} \\
  Q_\mathrm{gt}^{(k)} &\le Q_\mathrm{gt}^{(k+1)} \quad k \in \{1, \ldots, 6\} \\
  K_p, K_i &> 0 \\
  P^{\min} &> 0 \\
  T^\mathrm{rate,ST} &> 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{T^\mathrm{rate}} \\
  D_1 &= |D| \\
  E^{\max} &= |E| \\
  T_2 &= \max(T_\mathrm{d2}, \epsilon_T T_\mathrm{d1}) \\
  F(x) &= \begin{cases} 1 & \text{all curve points zero} \\
  F_X^{(1)} + \displaystyle\sum_{k=1}^{2} \text{linseg}\left(x;\, X^{(k)}, X^{(k+1)}, F_X^{(k+1)} - F_X^{(k)}\right) & \text{otherwise} \end{cases} \\
  Q_g(x) &= \begin{cases} x & \text{all curve points zero} \\
  Q_\mathrm{gt}^{(1)} + \displaystyle\sum_{k=1}^{6} \text{linseg}\left(x;\, P_\mathrm{gt}^{(k)}, P_\mathrm{gt}^{(k+1)}, Q_\mathrm{gt}^{(k+1)} - Q_\mathrm{gt}^{(k)}\right) & \text{otherwise} \end{cases} \\
  k_\mathrm{ST} &= \dfrac{T^\mathrm{rate,ST}}{T^\mathrm{rate,GT}}
\end{aligned}
```

## Model Ports

Name     | Port   | Init    | Description
---------|--------|---------|----------------------------------
`speed`  | Input  | Known   | Machine speed deviation
`pelec`  | Input  | Known   | Machine electrical power
`pref`   | Input  | Unknown | Active-power reference
`pmwset` | Input  | Unknown | Outer loop power setpoint
`paux`   | Input  | Known   | Auxiliary pressure signal
`pmech`  | Output | Known   | Mechanical power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units    | Description                         | Note
----------------|----------|-------------------------------------|---------------------------------------
$z_1$           | [p.u.]   | First turbine state                 | State 1 in Fig. 1; component base
$z_2$           | [p.u./s] | Second turbine state                | State 2 in Fig. 1; component base
$V$             | [p.u.]   | Fuel valve position                 | State 3 in Fig. 1; component base
$x_D$           | [p.u.]   | Speed governor derivative state     | State 4 in Fig. 1
$T_\mathrm{ex}$ | [p.u.]   | Measured exhaust temperature        | State 5 in Fig. 1; component base
$x_\omega$      | [p.u.]   | Acceleration washout state          | State 6 in Fig. 1
$x_\mathrm{e}$  | [p.u.]   | Filtered electrical power           | State 7 in Fig. 1; component base
$x_G$           | [p.u.]   | Speed governor integral state       | State 8 in Fig. 1; component base
$x_A$           | [p.u.]   | Acceleration control integral state | State 9 in Fig. 1; component base
$x_T$           | [p.u.]   | Temperature control integral state  | State 10 in Fig. 1; component base
$x_H$           | [p.u.]   | Heat transfer state                 | State 11 in Fig. 1; component base
$x_\mathrm{MW}$ | [p.u.]   | Outer power loop integral state     | State 12 in Fig. 1
$x_\mathrm{ST}$ | [p.u.]   | Steam turbine lead-lag state        | State 13 in Fig. 1; steam turbine base
$v$             | [p.u.]   | Steam valve position                | State 14 in Fig. 1
$P_\mathrm{d}$  | [p.u.]   | Drum pressure                       | State 15 in Fig. 1
$x_\mathrm{I}$  | [p.u.]   | Pressure controller integral        | State 16 in Fig. 1

#### Algebraic

Symbol         | Units  | Description               | Note
---------------|--------|---------------------------|---------------------------------------
$e_G$          | [p.u.] | Limited speed error       |
$F_\mathrm{v}$ | [p.u.] | Selected fuel flow demand | Component base
$P_\mathrm{t}$ | [p.u.] | Throttle pressure         |
$P_\mathrm{m}$ | [p.u.] | Mechanical power          | System base; published through `pmech`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description               | Note
-----------------|--------|---------------------------|----------------------------------------------------------------------------------
$\omega$         | [p.u.] | Machine speed deviation   | Signal port `speed`
$P_\mathrm{e}$   | [p.u.] | Machine electrical power  | Signal port `pelec`; system base; Required when `Rp`, `Kmwp` or `Kmwi` is nonzero
$P^\mathrm{ref}$ | [p.u.] | Active-power reference    | Signal port `pref`; system base
$P^\mathrm{mw}$  | [p.u.] | Outer loop power setpoint | Signal port `pmwset`; system base
$P^\mathrm{aux}$ | [p.u.] | Auxiliary pressure signal | Signal port `paux`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag), [`min`](../../../../CommonMath.md#minimum), [`ramp`](../../../../CommonMath.md#ramp).

```math
\begin{aligned}
  u_\mathrm{MW} &= K_\mathrm{MWP}(k_\mathrm{base}P^\mathrm{mw} - x_\mathrm{e}) + x_\mathrm{MW} \\
  r_f &= \dfrac{1}{f^\mathrm{sys}}\text{clamp}(f^\mathrm{sys}u_\mathrm{MW};\, f^\mathrm{sys}r_f^{\min}, f^\mathrm{sys}r_f^{\max}) \\
  d_G &= \dfrac{K_\mathrm{DG}}{T_\mathrm{DG}}(e_G - x_D) \\
  u_G &= x_G + K_\mathrm{PG}e_G + d_G \\
  a &= \dfrac{1}{T_A}(\omega - x_\omega) \\
  u_A &= x_A + K_\mathrm{PA}(a_\mathrm{set} - a) \\
  u_T &= x_T + K_\mathrm{PT}(T_\mathrm{lim} - T_\mathrm{ex}) \\
  W_\mathrm{f} &= F_\mathrm{m}V \\
  h &= \dfrac{W_\mathrm{f}}{F(1 + \omega)} \\
  a_2 &= \dfrac{1}{T_2}\left[K_\mathrm{T}(W_\mathrm{f} - W_\mathrm{fo}) - z_1 - T_\mathrm{d1}z_2\right] \\
  P_\mathrm{gt} &= z_1 + T_\mathrm{n1}z_2 + T_\mathrm{n2}a_2 \\
  q_t &= v P_\mathrm{t} \\
  q &= q_t + B_v\sqrt{\text{ramp}(P_\mathrm{t})} \\
  u_v &= \text{clamp}\left(K_p\left[P_\mathrm{t} - P^{\min} + \dfrac{k_\mathrm{base}}{k_\mathrm{ST}}P^\mathrm{aux}\right] + x_\mathrm{I};\, 0, 1\right)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{z}_1 + z_2 \\
  0 &= -\dot{z}_2 + a_2 \\
  0 &= -\dot{V} + \text{antiwindup}\left(V, \dfrac{1}{T_V}(F_\mathrm{v} - V);\, V^{\min}, V^{\max}\right) \\
  0 &= -\dot{x}_D + \dfrac{1}{T_\mathrm{DG}}(e_G - x_D) \\
  0 &= -\dot{T}_\mathrm{ex} + \dfrac{1}{T_\mathrm{thcp}}\left[\text{leadlag}(h, x_H; T_N, T_D) - T_\mathrm{ex}\right] \\
  0 &= -\dot{x}_\omega + a \\
  0 &= -\dot{x}_\mathrm{e} + \dfrac{1}{T_P}(k_\mathrm{base}P_\mathrm{e} - x_\mathrm{e}) \\
  0 &= -\dot{x}_G + \dfrac{K_\mathrm{IG}}{K_\mathrm{PG}}(F_\mathrm{v} - d_G - x_G) \\
  0 &= -\dot{x}_A + \dfrac{K_\mathrm{IA}}{K_\mathrm{PA}}(F_\mathrm{v} - x_A) \\
  0 &= -\dot{x}_T + \dfrac{K_\mathrm{IT}}{K_\mathrm{PT}}(F_\mathrm{v} - x_T) \\
  0 &= -\dot{x}_H + \dfrac{1}{T_D}(h - x_H) \\
  0 &= -\dot{x}_\mathrm{MW} + \dfrac{1}{f^\mathrm{sys}}\text{antiwindup}\left(f^\mathrm{sys}u_\mathrm{MW}, f^\mathrm{sys}K_\mathrm{MWI}(k_\mathrm{base}P^\mathrm{mw} - x_\mathrm{e});\, f^\mathrm{sys}r_f^{\min}, f^\mathrm{sys}r_f^{\max}\right) \\
  0 &= -\dot{x}_\mathrm{ST} + \dfrac{1}{T_d^\mathrm{ST}}(q_t - x_\mathrm{ST}) \\
  0 &= -\dot{v} + \dfrac{1}{T_v^\mathrm{ST}}(u_v - v) \\
  0 &= -\dot{P}_\mathrm{d} + \dfrac{1}{T_\mathrm{drum}}\left[Q_g(P_\mathrm{gt}) + Q_s - q\right] \\
  0 &= -\dot{x}_\mathrm{I} + \dfrac{K_i}{K_p}(u_v - x_\mathrm{I})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_G + N_E\left(k_\mathrm{base}P^\mathrm{ref} + r_f - R_P x_\mathrm{e} - R_V F_\mathrm{v} - \omega\right) \\
  0 &= -F_\mathrm{v} + \text{clamp}\left(\text{min}\left(u_G, \text{min}(u_A, u_T)\right);\, F^{\min}, F^{\max}\right) \\
  0 &= -P_\mathrm{t} + P_\mathrm{d} - K_m q^2 \\
  0 &= -k_\mathrm{base} P_\mathrm{m} + P_\mathrm{gt} + k_\mathrm{ST}\,\text{leadlag}(q_t, x_\mathrm{ST}; T_n^\mathrm{ST}, T_d^\mathrm{ST})
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  P_\mathrm{m} &\leftarrow \text{mechanical power} \\
  \omega &\leftarrow \text{machine speed deviation or 0} \\
  P_\mathrm{e} &\leftarrow \text{machine electrical power or 0} \\
  P^\mathrm{aux} &\leftarrow \text{auxiliary pressure signal or 0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  P_\Sigma &\leftarrow k_\mathrm{base}P_\mathrm{m} \\
  p_\mathrm{a} &\leftarrow \dfrac{k_\mathrm{base}}{k_\mathrm{ST}}P^\mathrm{aux} \\
  z_1 &\leftarrow z_1 \text{ with } z_1 + k_\mathrm{ST}q_t(z_1) = P_\Sigma \\
  q &\leftarrow Q_g(z_1) + Q_s \\
  v &\leftarrow 1 - d \text{ with } P_\mathrm{t} = P^{\min} - p_\mathrm{a} + e(d) \\
  P_\mathrm{t} &\leftarrow P_\mathrm{t} \text{ with } v P_\mathrm{t} + B_v\sqrt{P_\mathrm{t}} = q \\
  x_\mathrm{I} &\leftarrow v \\
  x_\mathrm{ST} &\leftarrow v P_\mathrm{t} \\
  P_\mathrm{d} &\leftarrow P_\mathrm{t} + K_m q^2 \\
  z_2 &\leftarrow 0 \\
  W_\mathrm{f} &\leftarrow \dfrac{z_1}{K_\mathrm{T}} + W_\mathrm{fo} \\
  V &\leftarrow \dfrac{W_\mathrm{f}}{F_\mathrm{m}} \\
  F_\mathrm{v} &\leftarrow V \\
  x_H &\leftarrow \dfrac{W_\mathrm{f}}{F(1 + \omega)} \\
  T_\mathrm{ex} &\leftarrow x_H \\
  x_\omega &\leftarrow \omega \\
  x_G &\leftarrow \begin{cases} F_\mathrm{v} & K_\mathrm{IG} > 0 \\ 0 & \text{otherwise} \end{cases} \\
  x_A &\leftarrow \begin{cases} F_\mathrm{v} & K_\mathrm{IA} > 0 \\ 0 & \text{otherwise} \end{cases} \\
  x_T &\leftarrow \begin{cases} F_\mathrm{v} & K_\mathrm{IT} > 0 \\ 0 & \text{otherwise} \end{cases} \\
  u_\mathrm{AT} &\leftarrow \text{min}\left(x_A + K_\mathrm{PA}a_\mathrm{set}, x_T + K_\mathrm{PT}(T_\mathrm{lim} - T_\mathrm{ex})\right) \\
  e_G &\leftarrow \dfrac{1}{K_\mathrm{PG}}\left[\text{min}^{-1}\left(\text{clamp}^{-1}(F_\mathrm{v};\, F^{\min}, F^{\max});\, u_\mathrm{AT}\right) - x_G\right] \\
  x_D &\leftarrow e_G \\
  x_\mathrm{e} &\leftarrow k_\mathrm{base}P_\mathrm{e} \\
  x_\mathrm{MW} &\leftarrow \dfrac{1}{f^\mathrm{sys}}\text{clamp}^{-1}(0;\, f^\mathrm{sys}r_f^{\min}, f^\mathrm{sys}r_f^{\max})
\end{aligned}
```

Here $e(d) = \dfrac{1}{K_p}\left[\text{clamp}^{-1}(1 - d;\, 0, 1) - (1 -
d)\right]$ is the pressure error at which the limited controller rests at $1 -
d$. It is 0 while the valve regulates and positive at full opening.

Initialization rejects $V$ or $F_\mathrm{v}$ outside its limits, an active
acceleration or temperature control, and $|e_G| \ge E^{\max}$, and a power for
which no steady split exists.

### Output Initialization

```math
\begin{aligned}
  P^\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}\left[N_E^{-1}(e_G) + R_P x_\mathrm{e} + R_V F_\mathrm{v} + \omega\right] \\
  P^\mathrm{mw} &\leftarrow \dfrac{x_\mathrm{e}}{k_\mathrm{base}}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor       | Units  | Description                  | Note
--------------|--------|------------------------------|---------------------------------
`pmech`       | [p.u.] | Mechanical power output      | $P_\mathrm{m}$ (system base)
`fueldemand`  | [p.u.] | Selected fuel flow demand    | $F_\mathrm{v}$ (component base)
`valve`       | [p.u.] | Fuel valve position          | $V$ (component base)
`temperature` | [p.u.] | Measured exhaust temperature | $T_\mathrm{ex}$ (component base)
`gaspower`    | [p.u.] | Gas turbine power            | $z_1$ (component base)
`drum`        | [p.u.] | Drum pressure                | $P_\mathrm{d}$
`steamvalve`  | [p.u.] | Steam valve position         | $v$

## Appendix A: Speed Error Limit

The deadband and the limit of the speed error use the smooth
[`deadband2`](../../../../CommonMath.md#type-ii-deadband) and
[`clamp`](../../../../CommonMath.md#clamp).

```math
\begin{aligned}
  N_E(e) &=
    \dfrac{1}{f^\mathrm{sys}}
    \text{clamp}\left(\text{deadband2}(f^\mathrm{sys}e;\, -f^\mathrm{sys}D_1, f^\mathrm{sys}D_1);\, -f^\mathrm{sys}E^{\max}, f^\mathrm{sys}E^{\max}\right)
\end{aligned}
```
