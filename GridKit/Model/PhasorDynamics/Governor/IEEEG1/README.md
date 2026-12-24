# IEEEG1

IEEEG1 is a steam turbine-governor model with speed deadband, a governor
lead-lag, rate- and position-limited governor output, optional nonlinear
governor gain, turbine bowl and reheat stages, and separate high-pressure and
low-pressure mechanical-power outputs.

## Notes

- Input and output powers are on the turbine-rating base `Trate`, which must be
  positive. PowerWorld uses the machine MVA base when it is zero.
- The dashed `dbL`/`dbH` speed deadband block is only for IEEEG1D and is
  inactive when both are zero. IEEEG1 uses the Type 1 no-offset `db1` block.
- The deadbands are evaluated on the scaled speed $K\omega$. `db1` is in p.u.
  speed; PowerWorld lists it in Hz.
- The deadband hysteresis `Eps` and the governor-output backlash `db2` are not
  modeled and must be zero.
- At rest `pmech_lp` relates to `pmech_hp` as $K_2 + K_4 + K_6 + K_8$ to $K_1 +
  K_3 + K_5 + K_7$, so the two machines must be dispatched in this ratio.

## Block Diagram

![IEEEG1 governor block diagram](../../../../../docs/Figures/PhasorDynamics/IEEEG1/diagram.png)

Figure 1: IEEEG1 governor model. Figure courtesy of the
[PowerWorld IEEEG1 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20IEEEG1,%20IEEEG1D%20and%20IEEEG1_GE.htm).

## Model Parameters

Symbol                | Units    | JSON    | Description                                 | Typical Value | Note
----------------------|----------|---------|---------------------------------------------|---------------|--------------------------------
$K$                   | [p.u.]   | `K`     | Governor speed-control gain                 | 20.0          | Reciprocal of droop
$T_1$                 | [s]      | `T1`    | Governor lead-lag denominator time constant | 0.0           |
$T_2$                 | [s]      | `T2`    | Governor lead-lag numerator time constant   | 0.0           |
$T_3$                 | [s]      | `T3`    | Governor output servo time constant         | 0.1           |
$U_\mathrm{o}$        | [p.u./s] | `Uo`    | Maximum opening rate                        | 0.1           |
$U_\mathrm{c}$        | [p.u./s] | `Uc`    | Maximum closing rate                        | -0.1          |
$P^{\max}$            | [p.u.]   | `Pmax`  | Maximum governor output                     | 1.0           |
$P^{\min}$            | [p.u.]   | `Pmin`  | Minimum governor output                     | 0.0           |
$T_4$                 | [s]      | `T4`    | Turbine bowl time constant                  | 0.3           |
$K_1$                 | [p.u.]   | `K1`    | High-pressure fraction from turbine bowl    | 0.2           | Top output branch
$K_2$                 | [p.u.]   | `K2`    | Low-pressure fraction from turbine bowl     | 0.0           | Bottom output branch
$T_5$                 | [s]      | `T5`    | Reheater time constant                      | 5.0           |
$K_3$                 | [p.u.]   | `K3`    | High-pressure fraction from reheater        | 0.3           | Top output branch
$K_4$                 | [p.u.]   | `K4`    | Low-pressure fraction from reheater         | 0.0           | Bottom output branch
$T_6$                 | [s]      | `T6`    | Crossover time constant                     | 0.5           |
$K_5$                 | [p.u.]   | `K5`    | High-pressure fraction from crossover       | 0.5           | Top output branch
$K_6$                 | [p.u.]   | `K6`    | Low-pressure fraction from crossover        | 0.0           | Bottom output branch
$T_7$                 | [s]      | `T7`    | Double-reheat time constant                 | 0.5           |
$K_7$                 | [p.u.]   | `K7`    | High-pressure fraction from double reheat   | 0.0           | Top output branch
$K_8$                 | [p.u.]   | `K8`    | Low-pressure fraction from double reheat    | 0.0           | Bottom output branch
$D_\mathrm{H}$        | [p.u.]   | `dbH`   | IEEEG1D speed deadband upper limit          | 0.0           | Type 2 deadband
$D_\mathrm{L}$        | [p.u.]   | `dbL`   | IEEEG1D speed deadband lower limit          | 0.0           | Type 2 deadband
$D_\omega$            | [p.u.]   | `db1`   | Speed deadband half-width                   | 0.0           | Type 1 deadband
$\epsilon$            | [p.u.]   | `Eps`   | Speed deadband hysteresis                   | 0.0           |
$D_\mathrm{gv}$       | [p.u.]   | `db2`   | Governor-output backlash width              | 0.0           |
$T^\mathrm{rate}$     | [MW]     | `Trate` | Turbine-rating power base                   | 100.0         | Required
$G_V^{(1)}$           | [p.u.]   | `Gv1`   | Governor-output curve input point 1         | 0.0           | All points zero: identity curve
$P_\mathrm{GV}^{(1)}$ | [p.u.]   | `Pgv1`  | Governor-output curve value point 1         | 0.0           |
$G_V^{(2)}$           | [p.u.]   | `Gv2`   | Governor-output curve input point 2         | 0.0           |
$P_\mathrm{GV}^{(2)}$ | [p.u.]   | `Pgv2`  | Governor-output curve value point 2         | 0.0           |
$G_V^{(3)}$           | [p.u.]   | `Gv3`   | Governor-output curve input point 3         | 0.0           |
$P_\mathrm{GV}^{(3)}$ | [p.u.]   | `Pgv3`  | Governor-output curve value point 3         | 0.0           |
$G_V^{(4)}$           | [p.u.]   | `Gv4`   | Governor-output curve input point 4         | 0.0           |
$P_\mathrm{GV}^{(4)}$ | [p.u.]   | `Pgv4`  | Governor-output curve value point 4         | 0.0           |
$G_V^{(5)}$           | [p.u.]   | `Gv5`   | Governor-output curve input point 5         | 0.0           |
$P_\mathrm{GV}^{(5)}$ | [p.u.]   | `Pgv5`  | Governor-output curve value point 5         | 0.0           |
$G_V^{(6)}$           | [p.u.]   | `Gv6`   | Governor-output curve input point 6         | 0.0           |
$P_\mathrm{GV}^{(6)}$ | [p.u.]   | `Pgv6`  | Governor-output curve value point 6         | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_1, T_3, T_4, T_5, T_6, T_7\} \\
  T^\mathrm{rate} &> 0 \\
  K, T_2, D_\omega &\ge 0 \\
  T_1 &> \epsilon_T \quad \text{or} \quad T_2 = 0 \\
  U_\mathrm{c} &< 0 < U_\mathrm{o} \\
  P^{\min} &\le P^{\max} \\
  K_\mathrm{HP} &> 0 \\
  D_\mathrm{L} &\le 0 \le D_\mathrm{H} \\
  G_V^{(k)} &< G_V^{(k+1)} \quad k \in \{1, \ldots, 5\},\ \text{curve supplied} \\
  0 &\le P_\mathrm{GV}^{(k)} \le P_\mathrm{GV}^{(k+1)} \quad k \in \{1, \ldots, 5\} \\
  P_\mathrm{GV}^{(1)} &< P_\mathrm{GV}^{(6)} \quad \text{curve supplied} \\
  G_V^{(1)} &\le P^{\min}, \quad P^{\max} \le G_V^{(6)} \quad \text{curve supplied} \\
  \epsilon &= 0 \\
  D_\mathrm{gv} &= 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{T^\mathrm{rate}} \\
  K_\mathrm{HP} &= K_1 + K_3 + K_5 + K_7 \\
  N_\mathrm{GV}(x) &= \begin{cases} x & \text{all curve points zero} \\
  P_\mathrm{GV}^{(1)} + \displaystyle\sum_{k=1}^{5} \text{linseg}\left(x;\, G_V^{(k)}, G_V^{(k+1)}, P_\mathrm{GV}^{(k+1)} - P_\mathrm{GV}^{(k)}\right) & \text{otherwise} \end{cases}
\end{aligned}
```

## Model Ports

Name       | Port   | Init  | Description
-----------|--------|-------|------------------------------------------------
`speed`    | Input  | Known | Machine speed deviation
`pref`     | Input  | Known | Governor reference
`paux`     | Input  | Known | Auxiliary power input
`pmech_hp` | Output | Known | High-pressure mechanical-power output; required
`pmech_lp` | Output | Known | Low-pressure mechanical-power output

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description             | Note
----------------|--------|-------------------------|----------------------------------
$P_\mathrm{GV}$ | [p.u.] | Governor output         | State 1 in Fig. 1; component base
$x_\mathrm{LL}$ | [p.u.] | Governor lead-lag state | State 2 in Fig. 1; component base
$x_4$           | [p.u.] | Turbine bowl state      | State 3 in Fig. 1; component base
$x_5$           | [p.u.] | Reheater state          | State 4 in Fig. 1; component base
$x_6$           | [p.u.] | Crossover state         | State 5 in Fig. 1; component base
$x_7$           | [p.u.] | Double-reheat state     | State 6 in Fig. 1; component base

#### Algebraic

Symbol                     | Units  | Description                           | Note
---------------------------|--------|---------------------------------------|------------------------------------------
$P_\mathrm{m}^\mathrm{HP}$ | [p.u.] | High-pressure mechanical-power output | System base; published through `pmech_hp`
$P_\mathrm{m}^\mathrm{LP}$ | [p.u.] | Low-pressure mechanical-power output  | System base; published through `pmech_lp`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description             | Note
-----------------|--------|-------------------------|--------------------------------
$\omega$         | [p.u.] | Machine speed deviation | Signal port `speed`
$P^\mathrm{ref}$ | [p.u.] | Governor reference      | Signal port `pref`; system base
$P^\mathrm{aux}$ | [p.u.] | Auxiliary power input   | Signal port `paux`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`deadband1`](../../../../CommonMath.md#type-i-deadband), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  \omega_\mathrm{H} &= \text{deadband2}(K\omega;\, K D_\mathrm{L}, K D_\mathrm{H}) \\
  \omega_\mathrm{db} &= \text{deadband1}(\omega_\mathrm{H};\, -K D_\omega, K D_\omega) \\
  y_\omega &= \text{leadlag}(\omega_\mathrm{db}, x_\mathrm{LL}; T_2, T_1) \\
  e_G &= k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - y_\omega - P_\mathrm{GV}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{P}_\mathrm{GV} + \text{antiwindup}\left(P_\mathrm{GV}, \text{clamp}\left(\dfrac{e_G}{T_3};\, U_\mathrm{c}, U_\mathrm{o}\right);\, P^{\min}, P^{\max}\right) \\
  0 &= -\dot{x}_\mathrm{LL} + \dfrac{1}{T_1}(\omega_\mathrm{db} - x_\mathrm{LL}) \\
  0 &= -\dot{x}_4 + \dfrac{1}{T_4}\left[N_\mathrm{GV}(P_\mathrm{GV}) - x_4\right] \\
  0 &= -\dot{x}_5 + \dfrac{1}{T_5}(x_4 - x_5) \\
  0 &= -\dot{x}_6 + \dfrac{1}{T_6}(x_5 - x_6) \\
  0 &= -\dot{x}_7 + \dfrac{1}{T_7}(x_6 - x_7)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{base} P_\mathrm{m}^\mathrm{HP} + K_1 x_4 + K_3 x_5 + K_5 x_6 + K_7 x_7 \\
  0 &= -k_\mathrm{base} P_\mathrm{m}^\mathrm{LP} + K_2 x_4 + K_4 x_5 + K_6 x_6 + K_8 x_7
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol                     | Units  | JSON       | Description                           | Default
---------------------------|--------|------------|---------------------------------------|--------
$P_\mathrm{m}^\mathrm{HP}$ | [p.u.] | `pmech_hp` | High-pressure mechanical-power output |
$P_\mathrm{m}^\mathrm{LP}$ | [p.u.] | `pmech_lp` | Low-pressure mechanical-power output  |
$\omega$                   | [p.u.] | `speed`    | Machine speed deviation               | 0.0
$P^\mathrm{aux}$           | [p.u.] | `paux`     | Auxiliary power input                 | 0.0
$P^\mathrm{ref}$           | [p.u.] | `pref`     | Governor reference                    | 0.0

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  \omega_\mathrm{H} &\leftarrow \text{deadband2}(K\omega;\, K D_\mathrm{L}, K D_\mathrm{H}) \\
  \omega_\mathrm{db} &\leftarrow \text{deadband1}(\omega_\mathrm{H};\, -K D_\omega, K D_\omega) \\
  x_\mathrm{LL} &\leftarrow \omega_\mathrm{db} \\
  y_\omega &\leftarrow x_\mathrm{LL} \\
  P_\mathrm{GV} &\leftarrow \min\left(\max\left(k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - y_\omega, P^{\min}\right), P^{\max}\right) \\
  x_4 &\leftarrow N_\mathrm{GV}(P_\mathrm{GV}) \\
  x_5 &\leftarrow x_4 \\
  x_6 &\leftarrow x_5 \\
  x_7 &\leftarrow x_6
\end{aligned}
```

A limited state starts within its limits.

## Monitors

Monitor         | Units  | Description                           | Note
----------------|--------|---------------------------------------|-----------------------------------------
`pmech_hp`      | [p.u.] | High-pressure mechanical-power output | $P_\mathrm{m}^\mathrm{HP}$ (system base)
`pmech_lp`      | [p.u.] | Low-pressure mechanical-power output  | $P_\mathrm{m}^\mathrm{LP}$ (system base)
`pgv`           | [p.u.] | Governor output                       | $P_\mathrm{GV}$ (component base)
`leadlag`       | [p.u.] | Governor lead-lag state               | $x_\mathrm{LL}$ (component base)
`bowl`          | [p.u.] | Turbine bowl state                    | $x_4$ (component base)
`reheater`      | [p.u.] | Reheater state                        | $x_5$ (component base)
`crossover`     | [p.u.] | Crossover state                       | $x_6$ (component base)
`double_reheat` | [p.u.] | Double-reheat state                   | $x_7$ (component base)
