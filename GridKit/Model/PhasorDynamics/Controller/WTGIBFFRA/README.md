# WTGIBFFRA

WTGIBFFRA is the WECC inertial-based fast-frequency response WTGIBFFR_A of wind
turbines. A drop of the frequency starts a fixed power profile that takes energy
from the rotor and then returns it.

## Notes

- The output drives a `paux` input of an electrical control.
- $P_0$ is the initial value of `pelec` and stays constant. It selects one of
  the six parameter sets. Below `p1` there is no response.
- The profile follows the time $x_T$ since the start of the event, instead of
  the integrators s0 to s2 of Fig. 1.
- `Trec`$j$ acts only if it is longer than the time that returns the energy
  taken from the rotor.
- The response is available again `Tlapse` after the end of the profile, once
  the frequency is above the deadband. With `Tlapse` not positive it occurs
  once.
- The rating `mvab` is not inherited from the converter.

## Block Diagram

![WTGIBFFRA auxiliary power controller block diagram](../../../../../docs/Figures/PhasorDynamics/WTGIBFFRA/diagram.png)

Figure 1: WTGIBFFRA auxiliary power controller model. Figure courtesy of the
[WECC WTGIBFFR_A model specification](https://www.wecc.org/sites/default/files/documents/meeting/2024/Memo_RES_Modeling_Updates_021623_Rev27b.pdf).

## Model Parameters

Symbol                | Units  | JSON     | Description                                           | Typical Value | Note
----------------------|--------|----------|-------------------------------------------------------|---------------|-----------------------------
$S^\mathrm{base}$     | [MVA]  | `mvab`   | Component power base                                  | 100.0         |
$D$                   | [p.u.] | `db`     | Underfrequency deadband                               | 0.0017        |
$P_1$                 | [p.u.] | `p1`     | Power threshold of set 1                              | 0.3           | Component base
$P_2$                 | [p.u.] | `p2`     | Power threshold of set 2                              | 0.5           | Component base
$P_3$                 | [p.u.] | `p3`     | Power threshold of set 3                              | 0.6           | Component base
$P_4$                 | [p.u.] | `p4`     | Power threshold of set 4                              | 0.7           | Component base
$P_5$                 | [p.u.] | `p5`     | Power threshold of set 5                              | 0.8           | Component base
$P_6$                 | [p.u.] | `p6`     | Power threshold of set 6                              | 0.9           | Component base
$\Delta P_1$          | [p.u.] | `dP1`    | Power increase of set 1                               | 0.06          | Per unit of $P_0$
$\Delta P_1^{\min}$   | [p.u.] | `dPmin1` | Power decrease of set 1                               | 0.05          | Per unit of $P_0$
$T_{\mathrm{rise},1}$ | [s]    | `Trise1` | Rise time of set 1                                    | 0.2           |
$T_{\mathrm{peak},1}$ | [s]    | `Tpeak1` | Duration of the power increase of set 1               | 2.0           |
$T_{\mathrm{fall},1}$ | [s]    | `Tfall1` | Fall time of set 1                                    | 0.5           |
$T_{\mathrm{rec},1}$  | [s]    | `Trec1`  | Recovery time of set 1                                | 0.0           | 0 selects the energy balance
$\Delta P_2$          | [p.u.] | `dP2`    | Power increase of set 2                               | 0.06          | Per unit of $P_0$
$\Delta P_2^{\min}$   | [p.u.] | `dPmin2` | Power decrease of set 2                               | 0.05          | Per unit of $P_0$
$T_{\mathrm{rise},2}$ | [s]    | `Trise2` | Rise time of set 2                                    | 0.2           |
$T_{\mathrm{peak},2}$ | [s]    | `Tpeak2` | Duration of the power increase of set 2               | 2.0           |
$T_{\mathrm{fall},2}$ | [s]    | `Tfall2` | Fall time of set 2                                    | 0.5           |
$T_{\mathrm{rec},2}$  | [s]    | `Trec2`  | Recovery time of set 2                                | 0.0           | 0 selects the energy balance
$\Delta P_3$          | [p.u.] | `dP3`    | Power increase of set 3                               | 0.06          | Per unit of $P_0$
$\Delta P_3^{\min}$   | [p.u.] | `dPmin3` | Power decrease of set 3                               | 0.04          | Per unit of $P_0$
$T_{\mathrm{rise},3}$ | [s]    | `Trise3` | Rise time of set 3                                    | 0.2           |
$T_{\mathrm{peak},3}$ | [s]    | `Tpeak3` | Duration of the power increase of set 3               | 2.0           |
$T_{\mathrm{fall},3}$ | [s]    | `Tfall3` | Fall time of set 3                                    | 0.5           |
$T_{\mathrm{rec},3}$  | [s]    | `Trec3`  | Recovery time of set 3                                | 0.0           | 0 selects the energy balance
$\Delta P_4$          | [p.u.] | `dP4`    | Power increase of set 4                               | 0.06          | Per unit of $P_0$
$\Delta P_4^{\min}$   | [p.u.] | `dPmin4` | Power decrease of set 4                               | 0.02          | Per unit of $P_0$
$T_{\mathrm{rise},4}$ | [s]    | `Trise4` | Rise time of set 4                                    | 0.2           |
$T_{\mathrm{peak},4}$ | [s]    | `Tpeak4` | Duration of the power increase of set 4               | 2.0           |
$T_{\mathrm{fall},4}$ | [s]    | `Tfall4` | Fall time of set 4                                    | 0.5           |
$T_{\mathrm{rec},4}$  | [s]    | `Trec4`  | Recovery time of set 4                                | 0.0           | 0 selects the energy balance
$\Delta P_5$          | [p.u.] | `dP5`    | Power increase of set 5                               | 0.06          | Per unit of $P_0$
$\Delta P_5^{\min}$   | [p.u.] | `dPmin5` | Power decrease of set 5                               | 0.02          | Per unit of $P_0$
$T_{\mathrm{rise},5}$ | [s]    | `Trise5` | Rise time of set 5                                    | 0.2           |
$T_{\mathrm{peak},5}$ | [s]    | `Tpeak5` | Duration of the power increase of set 5               | 2.0           |
$T_{\mathrm{fall},5}$ | [s]    | `Tfall5` | Fall time of set 5                                    | 0.5           |
$T_{\mathrm{rec},5}$  | [s]    | `Trec5`  | Recovery time of set 5                                | 0.0           | 0 selects the energy balance
$\Delta P_6$          | [p.u.] | `dP6`    | Power increase of set 6                               | 0.06          | Per unit of $P_0$
$\Delta P_6^{\min}$   | [p.u.] | `dPmin6` | Power decrease of set 6                               | 0.02          | Per unit of $P_0$
$T_{\mathrm{rise},6}$ | [s]    | `Trise6` | Rise time of set 6                                    | 0.2           |
$T_{\mathrm{peak},6}$ | [s]    | `Tpeak6` | Duration of the power increase of set 6               | 2.0           |
$T_{\mathrm{fall},6}$ | [s]    | `Tfall6` | Fall time of set 6                                    | 0.5           |
$T_{\mathrm{rec},6}$  | [s]    | `Trec6`  | Recovery time of set 6                                | 0.0           | 0 selects the energy balance
$T_\mathrm{flt}$      | [s]    | `Tflt`   | Frequency filter time constant                        | 0.05          |
$T_\mathrm{lapse}$    | [s]    | `Tlapse` | Time from the end of the profile to the next response | 120.0         |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{flt}, T_{\mathrm{rise},j}, T_{\mathrm{fall},j}\} \quad \text{for all } j \\
  S^\mathrm{base} &> 0 \\
  D &> 0 \\
  P_1 &< P_2 < P_3 < P_4 < P_5 < P_6 \\
  \Delta P_j, \Delta P_j^{\min}, T_{\mathrm{peak},j}, T_{\mathrm{rec},j} &\ge 0 \quad \text{for all } j
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  T_{\mathrm{bal},j} &= \begin{cases} \dfrac{1}{\Delta P_j^{\min}}\left[\Delta P_j(T_{\mathrm{rise},j} + 2T_{\mathrm{peak},j}) + (\Delta P_j - \Delta P_j^{\min})T_{\mathrm{fall},j}\right] & \Delta P_j^{\min} > 0 \\
  0 & \Delta P_j^{\min} = 0 \end{cases} \\
  t_{1,j} &= T_{\mathrm{rise},j} \\
  t_{2,j} &= t_{1,j} + T_{\mathrm{peak},j} \\
  t_{3,j} &= t_{2,j} + T_{\mathrm{fall},j} \\
  t_{4,j} &= t_{3,j} + \max(T_{\mathrm{rec},j}, T_{\mathrm{bal},j}, \epsilon_T) \\
  s_\mathrm{lapse} &= \begin{cases} 1 & T_\mathrm{lapse} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  T_r &= 5 \times 10^{-3} \\
  T_s &= 5 \times 10^{-3}
\end{aligned}
```

## Model Ports

Name    | Port   | Init  | Description
--------|--------|-------|-------------------------------------
`freq`  | Input  | Known | Bus frequency, absolute per unit
`pelec` | Input  | Known | Generator electrical power; required
`paux`  | Output | Known | Auxiliary power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol         | Units  | Description                       | Note
---------------|--------|-----------------------------------|-------------------
$f_\mathrm{f}$ | [p.u.] | Filtered frequency                | State s3 in Fig. 1
$x_T$          | [s]    | Time since the start of the event |
$s$            | [-]    | Event flag                        |

#### Algebraic

Symbol           | Units  | Description     | Note
-----------------|--------|-----------------|--------------------------------------
$P^\mathrm{aux}$ | [p.u.] | Auxiliary power | System base; published through `paux`

### External Variables

#### Differential

None.

#### Algebraic

Symbol         | Units  | Description                      | Note
---------------|--------|----------------------------------|---------------------------------------------
$f$            | [p.u.] | Bus frequency, absolute per unit | Signal port `freq`
$P_\mathrm{e}$ | [p.u.] | Generator electrical power       | Signal port `pelec`; system base; sets $P_0$

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`below`](../../../../CommonMath.md#below), [`latch`](../../../../CommonMath.md#latch), [`linseg`](../../../../CommonMath.md#linear-segment), [`sigmoid`](../../../../CommonMath.md#logistic-function).

The set $k$ is the last one with $P_0 \ge P_k$, or the first one if there is
none.

```math
\begin{aligned}
  s_P &= \begin{cases} 1 & P_0 \ge P_1 \\
  0 & \text{otherwise} \end{cases} \\
  p &= \sigma\left(\dfrac{1}{D}(1 - f_\mathrm{f}) - 1\right) \\
  r &= s_\mathrm{lapse}(1 - p)\,\sigma\left(\dfrac{x_T}{t_{4,k} + T_\mathrm{lapse}} - 1\right) \\
  s_\mathrm{on} &= \text{above}\left(s;\, \tfrac{1}{2}\right) \\
  s_\mathrm{rst} &= \text{below}\left(s;\, \tfrac{1}{4}\right) \\
  y &= \text{linseg}(x_T;\, 0, t_{1,k}, \Delta P_k) - \text{linseg}(x_T;\, t_{2,k}, t_{3,k}, \Delta P_k + \Delta P_k^{\min}) + \text{linseg}(x_T;\, t_{3,k}, t_{4,k}, \Delta P_k^{\min})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{f}_\mathrm{f} + \dfrac{1}{T_\mathrm{flt}}(f - f_\mathrm{f}) \\
  0 &= -\dot{x}_T + s_\mathrm{on} - \dfrac{s_\mathrm{rst}}{T_r}x_T \\
  0 &= -\dot{s} + \dfrac{1}{T_s}\text{latch}(s, p, r)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{base} P^\mathrm{aux} + s_P s_\mathrm{on}P_0\,y
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol           | Units  | JSON    | Description                      | Default
-----------------|--------|---------|----------------------------------|--------
$P^\mathrm{aux}$ | [p.u.] | `paux`  | Auxiliary power output           |
$f$              | [p.u.] | `freq`  | Bus frequency, absolute per unit | 1.0
$P_\mathrm{e}$   | [p.u.] | `pelec` | Generator electrical power       | 0.0

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  P_0 &\leftarrow k_\mathrm{base}P_\mathrm{e} \\
  f_\mathrm{f} &\leftarrow f \\
  x_T &\leftarrow 0 \\
  s &\leftarrow 0
\end{aligned}
```

## Monitors

Monitor | Units  | Description            | Note
--------|--------|------------------------|-------------------------------
`paux`  | [p.u.] | Auxiliary power output | $P^\mathrm{aux}$ (system base)
`event` | [-]    | Event flag             | $s$
`ffilt` | [p.u.] | Filtered frequency     | $f_\mathrm{f}$
