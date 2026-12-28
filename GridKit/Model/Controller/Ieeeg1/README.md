# IEEEG1

IEEEG1 is a steam turbine-governor model with a speed deadband, a lead-lag
stage, a rate- and position-limited governor output, an optional gain curve,
turbine bowl, reheater and crossover stages, and separate high-pressure and
low-pressure mechanical powers.

## Notes

- PowerWorld uses the machine base when $T^\mathrm{rate}=0$. GridKit requires
  $T^\mathrm{rate}>0$.
- PowerWorld's Governor Response Limits modes `Down Only` and `Fixed` are not
  modeled.
- PowerWorld models the `Eps` hysteresis and the `db2` backlash. GridKit rejects
  nonzero values.
- The `dbL` and `dbH` deadband of IEEEG1D is not part of IEEEG1.

## Block Diagram

![](../../../../docs/Figures/PhasorDynamics/IEEEG1_diagram.png)

Figure 1: Governor IEEEG1 model. Figure courtesy of [PowerWorld](https://www.powerworld.com/WebHelp/)

## Model Parameters

Symbol                  | Units    | JSON          | Description                                      | Typical Value | Note
------------------------|----------|---------------|--------------------------------------------------|---------------|------------------
$T^\mathrm{rate}$       | [MW]     | `Trate`       | Turbine rating                                   | Required      |
$K$                     | [p.u.]   | `K`           | Governor speed-control gain                      | 20.0          |
$T_1$                   | [s]      | `T1`          | Governor lead-lag denominator time constant      | 0.0           |
$T_2$                   | [s]      | `T2`          | Governor lead-lag numerator time constant        | 0.0           |
$T_3$                   | [s]      | `T3`          | Governor output servo time constant              | 0.1           |
$U_\mathrm{o}$          | [p.u./s] | `Uo`          | Maximum opening rate                             | 0.1           |
$U_\mathrm{c}$          | [p.u./s] | `Uc`          | Maximum closing rate                             | -0.1          |
$P^{\max}$              | [p.u.]   | `Pmax`        | Maximum governor output                          | 1.0           |
$P^{\min}$              | [p.u.]   | `Pmin`        | Minimum governor output                          | 0.0           |
$T_4$                   | [s]      | `T4`          | Turbine bowl time constant                       | 0.3           | State 3 in Fig. 1
$K_1$                   | [p.u.]   | `K1`          | High-pressure fraction from the turbine bowl     | 0.2           |
$K_2$                   | [p.u.]   | `K2`          | Low-pressure fraction from the turbine bowl      | 0.0           |
$T_5$                   | [s]      | `T5`          | Reheater time constant                           | 5.0           | State 4 in Fig. 1
$K_3$                   | [p.u.]   | `K3`          | High-pressure fraction from the reheater         | 0.3           |
$K_4$                   | [p.u.]   | `K4`          | Low-pressure fraction from the reheater          | 0.0           |
$T_6$                   | [s]      | `T6`          | Crossover time constant                          | 0.5           | State 5 in Fig. 1
$K_5$                   | [p.u.]   | `K5`          | High-pressure fraction from the crossover        | 0.5           |
$K_6$                   | [p.u.]   | `K6`          | Low-pressure fraction from the crossover         | 0.0           |
$T_7$                   | [s]      | `T7`          | Double-reheat time constant                      | 0.5           | State 6 in Fig. 1
$K_7$                   | [p.u.]   | `K7`          | High-pressure fraction from the double reheat    | 0.0           |
$K_8$                   | [p.u.]   | `K8`          | Low-pressure fraction from the double reheat     | 0.0           |
$D_{\omega}$            | [p.u.]   | `db1`         | Type 1 speed deadband threshold                  | 0.0           |
$\epsilon$              | [p.u.]   | `Eps`         | Deadband hysteresis, which is not supported      | 0.0           |
$D_{\mathrm{gv}}$       | [p.u.]   | `db2`         | Governor-output backlash, which is not supported | 0.0           |
$G_V^{(k)}$             | [p.u.]   | `Gv1`-`Gv6`   | Governor-output point $k$ of the gain curve      | 0.0           | $k=1,\ldots,6$
$P_{\mathrm{GV}}^{(k)}$ | [p.u.]   | `Pgv1`-`Pgv6` | Flow point $k$ of the gain curve                 | 0.0           | $k=1,\ldots,6$

### Parameter Validation

A valid IEEEG1 parameter set must satisfy the following conditions:

```math
\begin{aligned}
  T^\mathrm{rate} &> 0 \\
  T_1, T_2, T_3, T_4, T_5, T_6, T_7 &\ge 0 \\
  U_\mathrm{c} &< 0 < U_\mathrm{o} \\
  P^{\min} &\le P^{\max} \\
  D_{\omega} &\ge 0 \\
  \epsilon, D_{\mathrm{gv}} &= 0
\end{aligned}
```

### Model Derived Parameters

Let $\epsilon_T = 10^{-3}\ \mathrm{s}$. A time constant below $\epsilon_T$ is
raised to that floor in place, so every equation below uses the raised value:

```math
\begin{aligned}
  T_x &\leftarrow \text{max}(T_x, \epsilon_T), \quad x \in \{1, 3, 4, 5, 6, 7\} \\
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{10^6 T^\mathrm{rate}}
\end{aligned}
```

Multiplying by $k_\mathrm{base}$ converts a power from the system base to the
component base. $S^\mathrm{sys}$ is the system power base in VA.

Without points of the gain curve, that is with $G_V^{(k)}=P_\mathrm{GV}^{(k)}=0$
for every $k$, the flow is the governor output, $N_\mathrm{GV}(x)=x$. Otherwise

```math
\begin{aligned}
  G_V^{(k)} &< G_V^{(k+1)}, \quad k \in \{1,\ldots,5\} \\
  0 &\le P_\mathrm{GV}^{(k)} \le P_\mathrm{GV}^{(k+1)}, \quad k \in \{1,\ldots,5\} \\
  N_\mathrm{GV}(x) &= P_\mathrm{GV}^{(1)} + \sum_{k=1}^{5}\text{linseg}(x; G_V^{(k)}, G_V^{(k+1)}, P_\mathrm{GV}^{(k+1)} - P_\mathrm{GV}^{(k)})
\end{aligned}
```

## Model Ports

Name       | Port   | Init  | Description
-----------|--------|-------|----------------------------------------------
`speed`    | Input  | Known | Machine speed deviation
`pref`     | Input  | Known | Load reference on system base
`paux`     | Input  | Known | Auxiliary power on system base
`pmech_hp` | Output | Known | High-pressure mechanical power on system base
`pmech_lp` | Output | Known | Low-pressure mechanical power on system base

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description             | Note
----------------|--------|-------------------------|------------------
$P_\mathrm{GV}$ | [p.u.] | Governor output         | State 1 in Fig. 1
$x_\mathrm{LL}$ | [p.u.] | Governor lead-lag state | State 2 in Fig. 1
$x_4$           | [p.u.] | Turbine bowl state      | State 3 in Fig. 1
$x_5$           | [p.u.] | Reheater state          | State 4 in Fig. 1
$x_6$           | [p.u.] | Crossover state         | State 5 in Fig. 1
$x_7$           | [p.u.] | Double-reheat state     | State 6 in Fig. 1

#### Algebraic

Symbol                      | Units    | Description                                   | Note
----------------------------|----------|-----------------------------------------------|-----------------------------
$\omega_\mathrm{db}$        | [p.u.]   | Speed deviation after the deadband            |
$y_{\omega}$                | [p.u.]   | Governor lead-lag output                      |
$e_G$                       | [p.u.]   | Governor error                                |
$r_G$                       | [p.u./s] | Limited rate of the governor output           |
$P_\mathrm{GV}^\mathrm{nl}$ | [p.u.]   | Flow of the gain curve                        |
$P_\mathrm{m}^\mathrm{HP}$  | [p.u.]   | High-pressure mechanical power on system base | Published through `pmech_hp`
$P_\mathrm{m}^\mathrm{LP}$  | [p.u.]   | Low-pressure mechanical power on system base  | Published through `pmech_lp`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                    | Note
-----------------|--------|--------------------------------|--------------------
$\omega$         | [p.u.] | Machine speed deviation        | Signal port `speed`
$P_\mathrm{ref}$ | [p.u.] | Load reference on system base  | Signal port `pref`
$P_\mathrm{aux}$ | [p.u.] | Auxiliary power on system base | Signal port `paux`

## Model Equations

Smooth functions: [`antiwindup`](../../../CommonMath.md#antiwindup), [`clamp`](../../../CommonMath.md#clamp), [`deadband1`](../../../CommonMath.md#type-i-deadband), [`leadlag`](../../../CommonMath.md#lead-lag), [`linseg`](../../../CommonMath.md#linear-segment).

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{P}_\mathrm{GV} + \text{antiwindup}(P_\mathrm{GV}, r_G; P^{\min}, P^{\max}) \\
  0 &= -\dot{x}_\mathrm{LL} + \dfrac{1}{T_1}(K\omega_\mathrm{db} - x_\mathrm{LL}) \\
  0 &= -\dot{x}_4 + \dfrac{1}{T_4}(P_\mathrm{GV}^\mathrm{nl} - x_4) \\
  0 &= -\dot{x}_5 + \dfrac{1}{T_5}(x_4 - x_5) \\
  0 &= -\dot{x}_6 + \dfrac{1}{T_6}(x_5 - x_6) \\
  0 &= -\dot{x}_7 + \dfrac{1}{T_7}(x_6 - x_7)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -\omega_\mathrm{db} + \text{deadband1}(\omega; -D_{\omega}, D_{\omega}) \\
  0 &= -y_{\omega} + \text{leadlag}(K\omega_\mathrm{db}, x_\mathrm{LL}; T_2, T_1) \\
  0 &= -e_G + k_\mathrm{base}(P_\mathrm{ref} + P_\mathrm{aux}) - y_{\omega} - P_\mathrm{GV} \\
  0 &= -r_G + \text{clamp}\left(\dfrac{1}{T_3}e_G; U_\mathrm{c}, U_\mathrm{o}\right) \\
  0 &= -P_\mathrm{GV}^\mathrm{nl} + N_\mathrm{GV}(P_\mathrm{GV}) \\
  0 &= -P_\mathrm{m}^\mathrm{HP} + \dfrac{1}{k_\mathrm{base}}(K_1x_4 + K_3x_5 + K_5x_6 + K_7x_7) \\
  0 &= -P_\mathrm{m}^\mathrm{LP} + \dfrac{1}{k_\mathrm{base}}(K_2x_4 + K_4x_5 + K_6x_6 + K_8x_7)
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  \omega &\leftarrow \text{machine speed deviation} \\
  P_\mathrm{ref} &\leftarrow \text{load reference on system base} \\
  P_\mathrm{aux} &\leftarrow \text{auxiliary power on system base} \\
  P_\mathrm{m}^\mathrm{HP}, P_\mathrm{m}^\mathrm{LP} &\leftarrow \text{mechanical powers on system base}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero. `inverseClamp` inverts the smooth
[`clamp`](../../../CommonMath.md#clamp) and is zero here for equal rate limits.

```math
\begin{aligned}
  \omega_\mathrm{db} &\leftarrow \text{deadband1}(\omega; -D_{\omega}, D_{\omega}) \\
  x_\mathrm{LL}, y_{\omega} &\leftarrow K\omega_\mathrm{db} \\
  e_G &\leftarrow T_3\,\text{inverseClamp}(0; U_\mathrm{c}, U_\mathrm{o}) \\
  r_G &\leftarrow 0 \\
  P_\mathrm{GV} &\leftarrow k_\mathrm{base}(P_\mathrm{ref} + P_\mathrm{aux}) - y_{\omega} - e_G \\
  P_\mathrm{GV}^\mathrm{nl}, x_4, x_5, x_6, x_7 &\leftarrow N_\mathrm{GV}(P_\mathrm{GV})
\end{aligned}
```

Initialization rejects values that do not satisfy

```math
\begin{aligned}
  P^{\min} &\le P_\mathrm{GV} \le P^{\max} \\
  P_\mathrm{m}^\mathrm{HP} &= \dfrac{1}{k_\mathrm{base}}(K_1 + K_3 + K_5 + K_7)P_\mathrm{GV}^\mathrm{nl} \\
  P_\mathrm{m}^\mathrm{LP} &= \dfrac{1}{k_\mathrm{base}}(K_2 + K_4 + K_6 + K_8)P_\mathrm{GV}^\mathrm{nl}
\end{aligned}
```

## Monitors

Monitor         | Units  | Description                                   | Note
----------------|--------|-----------------------------------------------|---------------------------
`pmech_hp`      | [p.u.] | High-pressure mechanical power on system base | $P_\mathrm{m}^\mathrm{HP}$
`pmech_lp`      | [p.u.] | Low-pressure mechanical power on system base  | $P_\mathrm{m}^\mathrm{LP}$
`pgv`           | [p.u.] | Governor output on component base             | $P_\mathrm{GV}$
`leadlag`       | [p.u.] | Governor lead-lag state                       | $x_\mathrm{LL}$
`bowl`          | [p.u.] | Turbine bowl state on component base          | $x_4$
`reheater`      | [p.u.] | Reheater state on component base              | $x_5$
`crossover`     | [p.u.] | Crossover state on component base             | $x_6$
`double_reheat` | [p.u.] | Double-reheat state on component base         | $x_7$
