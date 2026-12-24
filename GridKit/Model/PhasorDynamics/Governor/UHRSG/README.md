# UHRSG

UHRSG is the heat recovery steam generator and steam turbine model of CIGRE
Technical Brochure 238. The mechanical powers of up to six gas turbines set the
heat into a steam drum with tube friction, a bypass and a sliding-pressure
valve control.

## Notes

- The source powers are signals on system base. `MVABase` is the sum of the MVA
  bases of the source generators, which PowerWorld reads from the machines.
- The heat imbalance `Qimbalance` in Fig. 1 matches the initial source powers
  to `pmech`. It is 0 for a consistent case.
- The pressure controller uses the non-windup form of IEEE 421.5-2016 Fig.
  E.8(b). Its integral state follows the limited output through a lag of
  proportional over integral gain, so both gains must be positive. The limits 0
  and 1 then also confine the valve.
- `Pref` is the minimum steam pressure. The valve is fully open above it and
  regulates the pressure at it. `paux` adds to the pressure error.

## Block Diagram

![UHRSG governor block diagram](../../../../../docs/Figures/PhasorDynamics/UHRSG/diagram.png)

Figure 1: UHRSG governor model. Figure courtesy of the
[PowerWorld UHRSG model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20UHRSG.htm).

## Model Parameters

Symbol                | Units    | JSON      | Description                                    | Typical Value | Note
----------------------|----------|-----------|------------------------------------------------|---------------|--------------------------------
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
$T_v$                 | [s]      | `Tv`      | Steam valve time constant                      | 0.5           |
$K_p$                 | [p.u.]   | `Kp`      | Pressure controller proportional gain          | 10.0          |
$K_i$                 | [p.u./s] | `Ki`      | Pressure controller integral gain              | 2.0           |
$T_n$                 | [s]      | `Tn`      | Steam turbine lead time constant               | 3.0           |
$T_d$                 | [s]      | `Td`      | Steam turbine lag time constant                | 10.0          |
$Q_s$                 | [p.u.]   | `Qs`      | Supplemental firing                            | 0.0           |
$B_v$                 | [p.u.]   | `Bv`      | Bypass valve position                          | 0.0           |
$P^{\min}$            | [p.u.]   | `Pref`    | Minimum steam pressure reference               | 0.5           |
$T^\mathrm{rate}$     | [MW]     | `Trate`   | Steam turbine-rating power base                | 100.0         | Required
$S_\Sigma$            | [MVA]    | `MVABase` | Sum of the source generator bases              | 100.0         |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{drum}, T_v, T_d\} \\
  T^\mathrm{rate} &> 0 \\
  K_m, T_n, Q_s, B_v &\ge 0 \\
  P_\mathrm{gt}^{(k)} &< P_\mathrm{gt}^{(k+1)} \quad k \in \{1, \ldots, 6\},\ \text{curve supplied} \\
  Q_\mathrm{gt}^{(k)} &\le Q_\mathrm{gt}^{(k+1)} \quad k \in \{1, \ldots, 6\} \\
  K_p, K_i &> 0 \\
  P^{\min} &> 0 \\
  S_\Sigma &> 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{T^\mathrm{rate}} \\
  Q_g(x) &= \begin{cases} x & \text{all curve points zero} \\
  Q_\mathrm{gt}^{(1)} + \displaystyle\sum_{k=1}^{6} \text{linseg}\left(x;\, P_\mathrm{gt}^{(k)}, P_\mathrm{gt}^{(k+1)}, Q_\mathrm{gt}^{(k+1)} - Q_\mathrm{gt}^{(k)}\right) & \text{otherwise} \end{cases} \\
  k_\mathrm{gt} &= \dfrac{T^\mathrm{rate}}{S_\Sigma} \\
  Q_\mathrm{imb} &= \text{heat imbalance, set by initialization} \\
  s_1 &= \begin{cases} 1 & \text{signal \texttt{psource1} attached} \\ 0 & \text{otherwise} \end{cases} \\
  s_2 &= \begin{cases} 1 & \text{signal \texttt{psource2} attached} \\ 0 & \text{otherwise} \end{cases} \\
  s_3 &= \begin{cases} 1 & \text{signal \texttt{psource3} attached} \\ 0 & \text{otherwise} \end{cases} \\
  s_4 &= \begin{cases} 1 & \text{signal \texttt{psource4} attached} \\ 0 & \text{otherwise} \end{cases} \\
  s_5 &= \begin{cases} 1 & \text{signal \texttt{psource5} attached} \\ 0 & \text{otherwise} \end{cases} \\
  s_6 &= \begin{cases} 1 & \text{signal \texttt{psource6} attached} \\ 0 & \text{otherwise} \end{cases}
\end{aligned}
```

## Model Ports

Name       | Port   | Init  | Description
-----------|--------|-------|---------------------------------------
`psource1` | Input  | Known | Mechanical power of source generator 1
`psource2` | Input  | Known | Mechanical power of source generator 2
`psource3` | Input  | Known | Mechanical power of source generator 3
`psource4` | Input  | Known | Mechanical power of source generator 4
`psource5` | Input  | Known | Mechanical power of source generator 5
`psource6` | Input  | Known | Mechanical power of source generator 6
`paux`     | Input  | Known | Auxiliary pressure signal
`pmech`    | Output | Known | Mechanical power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol         | Units  | Description                  | Note
---------------|--------|------------------------------|----------------------------------
$x_\mathrm{T}$ | [p.u.] | Steam turbine lead-lag state | State 1 in Fig. 1; component base
$v$            | [p.u.] | Steam valve position         | State 2 in Fig. 1
$P_\mathrm{d}$ | [p.u.] | Drum pressure                | State 3 in Fig. 1
$x_\mathrm{I}$ | [p.u.] | Pressure controller integral | State 4 in Fig. 1

#### Algebraic

Symbol          | Units  | Description       | Note
----------------|--------|-------------------|---------------------------------------
$P_\mathrm{gt}$ | [p.u.] | Gas turbine power | Base `MVABase`
$P_\mathrm{t}$  | [p.u.] | Throttle pressure |
$P_\mathrm{m}$  | [p.u.] | Mechanical power  | System base; published through `pmech`

### External Variables

#### Differential

None.

#### Algebraic

Symbol               | Units  | Description                            | Note
---------------------|--------|----------------------------------------|------------------------------------
$P_\mathrm{s}^{(1)}$ | [p.u.] | Mechanical power of source generator 1 | Signal port `psource1`; system base
$P_\mathrm{s}^{(2)}$ | [p.u.] | Mechanical power of source generator 2 | Signal port `psource2`; system base
$P_\mathrm{s}^{(3)}$ | [p.u.] | Mechanical power of source generator 3 | Signal port `psource3`; system base
$P_\mathrm{s}^{(4)}$ | [p.u.] | Mechanical power of source generator 4 | Signal port `psource4`; system base
$P_\mathrm{s}^{(5)}$ | [p.u.] | Mechanical power of source generator 5 | Signal port `psource5`; system base
$P_\mathrm{s}^{(6)}$ | [p.u.] | Mechanical power of source generator 6 | Signal port `psource6`; system base
$P^\mathrm{aux}$     | [p.u.] | Auxiliary pressure signal              | Signal port `paux`; system base

## Model Equations

Functions: [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag), [`ramp`](../../../../CommonMath.md#ramp).

```math
\begin{aligned}
  q_t &= v P_\mathrm{t} \\
  q &= q_t + B_v\sqrt{\text{ramp}(P_\mathrm{t})} \\
  e_P &= P_\mathrm{t} - P^{\min} + k_\mathrm{base}P^\mathrm{aux} \\
  u_v &= \text{clamp}(K_p e_P + x_\mathrm{I};\, 0, 1)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_\mathrm{T} + \dfrac{1}{T_d}(q_t - x_\mathrm{T}) \\
  0 &= -\dot{v} + \dfrac{1}{T_v}(u_v - v) \\
  0 &= -\dot{P}_\mathrm{d} + \dfrac{1}{T_\mathrm{drum}}\left[Q_g(P_\mathrm{gt}) + Q_s + Q_\mathrm{imb} - q\right] \\
  0 &= -\dot{x}_\mathrm{I} + \dfrac{K_i}{K_p}(u_v - x_\mathrm{I})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -P_\mathrm{gt} + k_\mathrm{gt}k_\mathrm{base}\displaystyle\sum_{k=1}^{6} s_k P_\mathrm{s}^{(k)} \\
  0 &= -P_\mathrm{t} + P_\mathrm{d} - K_m q^2 \\
  0 &= -k_\mathrm{base} P_\mathrm{m} + \text{leadlag}(q_t, x_\mathrm{T}; T_n, T_d)
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  P_\mathrm{m} &\leftarrow \text{mechanical power} \\
  P_\mathrm{s}^{(1)} &\leftarrow \text{mechanical power of source generator 1} \\
  P_\mathrm{s}^{(2)} &\leftarrow \text{mechanical power of source generator 2} \\
  P_\mathrm{s}^{(3)} &\leftarrow \text{mechanical power of source generator 3} \\
  P_\mathrm{s}^{(4)} &\leftarrow \text{mechanical power of source generator 4} \\
  P_\mathrm{s}^{(5)} &\leftarrow \text{mechanical power of source generator 5} \\
  P_\mathrm{s}^{(6)} &\leftarrow \text{mechanical power of source generator 6} \\
  P^\mathrm{aux} &\leftarrow \text{auxiliary pressure signal or 0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  x_\mathrm{T} &\leftarrow k_\mathrm{base}P_\mathrm{m} \\
  d &\leftarrow d \text{ with } (1 - d)\left[P^{\min} - k_\mathrm{base}P^\mathrm{aux} + e(d)\right] = x_\mathrm{T} \\
  v &\leftarrow 1 - d \\
  x_\mathrm{I} &\leftarrow v \\
  P_\mathrm{t} &\leftarrow \dfrac{x_\mathrm{T}}{v} \\
  q &\leftarrow x_\mathrm{T} + B_v\sqrt{\text{ramp}(P_\mathrm{t})} \\
  P_\mathrm{d} &\leftarrow P_\mathrm{t} + K_m q^2 \\
  P_\mathrm{gt} &\leftarrow k_\mathrm{gt}k_\mathrm{base}\displaystyle\sum_{k=1}^{6} s_k P_\mathrm{s}^{(k)} \\
  Q_\mathrm{imb} &\leftarrow q - Q_s - Q_g(P_\mathrm{gt})
\end{aligned}
```

Here $e(d) = \dfrac{1}{K_p}\left[\text{clamp}^{-1}(1 - d;\, 0, 1) - (1 -
d)\right]$ is the pressure error at which the limited controller rests at $1 -
d$. It is 0 while the valve regulates and positive at full opening.

Initialization rejects $x_\mathrm{T} \le 0$.

### Output Initialization

None.

## Monitors

Monitor     | Units  | Description             | Note
------------|--------|-------------------------|-----------------------------
`pmech`     | [p.u.] | Mechanical power output | $P_\mathrm{m}$ (system base)
`pressure`  | [p.u.] | Throttle pressure       | $P_\mathrm{t}$
`drum`      | [p.u.] | Drum pressure           | $P_\mathrm{d}$
`valve`     | [p.u.] | Steam valve position    | $v$
`imbalance` | [p.u.] | Heat imbalance          | Component base
