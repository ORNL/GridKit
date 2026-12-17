# IEEEG1

IEEEG1 is a steam turbine-governor model with speed deadband, a governor
lead-lag, rate- and position-limited governor output, optional nonlinear
governor gain, turbine bowl and reheat stages, and separate high-pressure and
low-pressure mechanical-power outputs.

## Notes

- PowerWorld uses the machine MVA base when $T^\mathrm{rate}=0$; GridKit
  requires $T^\mathrm{rate}>0$.
- PowerWorld's Governor Response Limits modes `Down Only` and `Fixed` set the
  output limits to the initial governor output; GridKit does not.
- PowerWorld models the `Eps` deadband hysteresis and the `db2` backlash;
  GridKit rejects nonzero values.
- The IEEEG1D-only `dbL`/`dbH` speed deadband is not part of IEEEG1.

## Block Diagram

![](../../../../../docs/Figures/PhasorDynamics/IEEEG1_diagram.png)

Figure 1: Governor IEEEG1 model. Figure courtesy of [PowerWorld](https://www.powerworld.com/WebHelp/)

## Model Parameters

Symbol                | Units      | JSON          | Description                                   | Typical Value | Note
----------------------|------------|---------------|-----------------------------------------------|---------------|----------------------------
$T^\mathrm{rate}$     | [MW]       | `Trate`       | Turbine rating                                | Required      |
$K$                   | [p.u.]     | `K`           | Governor speed-control gain                   | 20.0          |
$T_1$                 | [sec]      | `T1`          | Governor lead-lag denominator time constant   | 0.0           |
$T_2$                 | [sec]      | `T2`          | Governor lead-lag numerator time constant     | 0.0           |
$T_3$                 | [sec]      | `T3`          | Governor output servo time constant           | 0.1           |
$U_\mathrm{o}$        | [p.u./sec] | `Uo`          | Maximum opening rate                          | 0.1           | Source label: `UO`
$U_\mathrm{c}$        | [p.u./sec] | `Uc`          | Maximum closing rate                          | -0.1          | Source label: `UC`
$P^{\max}$            | [p.u.]     | `Pmax`        | Maximum governor output                       | 1.0           | Source label: `PMAX`
$P^{\min}$            | [p.u.]     | `Pmin`        | Minimum governor output                       | 0.0           | Source label: `PMIN`
$T_4$                 | [sec]      | `T4`          | Turbine bowl time constant                    | 0.3           | State 3 in Fig. 1
$K_1$                 | [p.u.]     | `K1`          | High-pressure fraction from the turbine bowl  | 0.2           | Top output branch
$K_2$                 | [p.u.]     | `K2`          | Low-pressure fraction from the turbine bowl   | 0.0           | Bottom output branch
$T_5$                 | [sec]      | `T5`          | Reheater time constant                        | 5.0           | State 4 in Fig. 1
$K_3$                 | [p.u.]     | `K3`          | High-pressure fraction from the reheater      | 0.3           | Top output branch
$K_4$                 | [p.u.]     | `K4`          | Low-pressure fraction from the reheater       | 0.0           | Bottom output branch
$T_6$                 | [sec]      | `T6`          | Crossover time constant                       | 0.5           | State 5 in Fig. 1
$K_5$                 | [p.u.]     | `K5`          | High-pressure fraction from the crossover     | 0.5           | Top output branch
$K_6$                 | [p.u.]     | `K6`          | Low-pressure fraction from the crossover      | 0.0           | Bottom output branch
$T_7$                 | [sec]      | `T7`          | Double-reheat time constant                   | 0.5           | State 6 in Fig. 1
$K_7$                 | [p.u.]     | `K7`          | High-pressure fraction from the double reheat | 0.0           | Top output branch
$K_8$                 | [p.u.]     | `K8`          | Low-pressure fraction from the double reheat  | 0.0           | Bottom output branch
$D_{\omega}$          | [p.u.]     | `db1`         | Type 1 speed deadband threshold               | 0.0           | uses CommonMath `deadband1`
$\epsilon$            | [p.u.]     | `Eps`         | Unsupported deadband hysteresis               | 0.0           |
$D_\mathrm{gv}$       | [p.u.]     | `db2`         | Unsupported governor-output backlash          | 0.0           |
$G_V^{(k)}$           | [p.u.]     | `Gv1`-`Gv6`   | Governor-output point $k$ of the gain curve   | 0.0           | $k=1,\ldots,6$
$P_\mathrm{GV}^{(k)}$ | [p.u.]     | `Pgv1`-`Pgv6` | Flow point $k$ of the gain curve              | 0.0           | $k=1,\ldots,6$

### Parameter Validation

A valid IEEEG1 parameter set must satisfy the following conditions:

```math
\begin{aligned}
  T^\mathrm{rate} &> 0 \\
  T_2 &\ge 0 \\
  U_\mathrm{c} &< 0 < U_\mathrm{o} \\
  P^{\min} &\le P^{\max} \\
  D_{\omega} &\ge 0 \\
  \epsilon &= 0 \\
  D_\mathrm{gv} &= 0 \\
  G_V^{(k)} &< G_V^{(k+1)} \quad k\in\{1,\ldots,5\},\ s^\mathrm{curve}=1 \\
  P_\mathrm{GV}^{(k)} &\le P_\mathrm{GV}^{(k+1)} \quad k\in\{1,\ldots,5\},\ s^\mathrm{curve}=1 \\
  P_\mathrm{GV}^{(1)} &\ge 0 \quad s^\mathrm{curve}=1
\end{aligned}
```

### Model Derived Parameters

Let $\epsilon_T=10^{-3}\ \mathrm{sec}$. A time constant below $\epsilon_T$ is
raised to that floor in place:

```math
\begin{aligned}
  T_x &\leftarrow \text{max}(T_x,\epsilon_T) \quad x\in\{1,3,4,5,6,7\} \\
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{10^6\,T^\mathrm{rate}} \\
  k_\mathrm{LL} &= \dfrac{T_2}{T_1} \\
  s^\mathrm{curve} &= \begin{cases}
    0 & G_V^{(k)} = P_\mathrm{GV}^{(k)} = 0 \quad k\in\{1,\ldots,6\} \\
    1 & \text{otherwise}
  \end{cases} \\
  m^{(k)} &= \begin{cases}
    \dfrac{P_\mathrm{GV}^{(k+1)} - P_\mathrm{GV}^{(k)}}{G_V^{(k+1)} - G_V^{(k)}} & s^\mathrm{curve}=1 \\
    0 & s^\mathrm{curve}=0
  \end{cases} \quad k\in\{1,\ldots,5\} \\
  N_\mathrm{GV}(x) &= s^\mathrm{curve}\left(P_\mathrm{GV}^{(1)} + \sum_{k\in\{1,\ldots,5\}} m^{(k)}[\text{ramp}(x - G_V^{(k)}) - \text{ramp}(x - G_V^{(k+1)})]\right) + (1 - s^\mathrm{curve})x
\end{aligned}
```

Multiplying by $k_\mathrm{base}$ converts system base to component base;
$S^\mathrm{sys}$ is the system power base in VA.

## Model Ports

Name       | Port   | Init    | Description
-----------|--------|---------|-------------------------------
`omega`    | Input  | Known   | Rotor speed deviation
`pref`     | Input  | Known   | Load reference
`paux`     | Input  | Known   | Auxiliary reference
`pmech_hp` | Output | Unknown | High-pressure mechanical power
`pmech_lp` | Output | Unknown | Low-pressure mechanical power

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description             | Note
----------------|--------|-------------------------|-------------------------------------
$P_\mathrm{GV}$ | [p.u.] | Governor output         | State 1 in Fig. 1
$x_\mathrm{LL}$ | [p.u.] | Governor lead-lag state | State 2 in Fig. 1
$x_4$           | [p.u.] | Turbine bowl state      | State 3 in Fig. 1; denominator $T_4$
$x_5$           | [p.u.] | Reheater state          | State 4 in Fig. 1; denominator $T_5$
$x_6$           | [p.u.] | Crossover state         | State 5 in Fig. 1; denominator $T_6$
$x_7$           | [p.u.] | Double-reheat state     | State 6 in Fig. 1; denominator $T_7$

#### Algebraic

Symbol                      | Units      | Description                             | Note
----------------------------|------------|-----------------------------------------|--------------------------------------------------
$\omega_\mathrm{db}$        | [p.u.]     | Deadbanded speed deviation              | Defined by CommonMath `deadband1`
$y_{\omega}$                | [p.u.]     | Lead-lag speed signal                   | Output of $K(1+sT_2)/(1+sT_1)$
$e_G$                       | [p.u.]     | Governor command error                  | Sum of references minus speed and output feedback
$r_G$                       | [p.u./sec] | Rate-limited governor derivative target | Limited by $U_\mathrm{c}$ and $U_\mathrm{o}$
$P_\mathrm{GV}^\mathrm{nl}$ | [p.u.]     | Gain curve output                       |
$P_\mathrm{m}^\mathrm{HP}$  | [p.u.]     | High-pressure mechanical power          | Source label: `PMECH_HP`; system base
$P_\mathrm{m}^\mathrm{LP}$  | [p.u.]     | Low-pressure mechanical power           | Source label: `PMECH_LP`; system base

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description           | Note
-----------------|--------|-----------------------|---------------------------------
$\omega$         | [p.u.] | Rotor speed deviation | Signal port `omega`
$P_\mathrm{ref}$ | [p.u.] | Load reference        | Signal port `pref`; system base
$P_\mathrm{aux}$ | [p.u.] | Auxiliary reference   | Signal port `paux`; system base

## Model Equations

Smooth functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`deadband1`](../../../../CommonMath.md#type-i-deadband), [`ramp`](../../../../CommonMath.md#ramp).

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot P_\mathrm{GV} + \text{antiwindup}(P_\mathrm{GV}, r_G;\, P^{\min}, P^{\max}) \\
  0 &= -\dot x_\mathrm{LL} + \dfrac{1}{T_1}(K\omega_\mathrm{db} - x_\mathrm{LL}) \\
  0 &= -\dot x_4 + \dfrac{1}{T_4}(P_\mathrm{GV}^\mathrm{nl} - x_4) \\
  0 &= -\dot x_5 + \dfrac{1}{T_5}(x_4 - x_5) \\
  0 &= -\dot x_6 + \dfrac{1}{T_6}(x_5 - x_6) \\
  0 &= -\dot x_7 + \dfrac{1}{T_7}(x_6 - x_7)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -\omega_\mathrm{db} + \text{deadband1}(\omega;\, -D_{\omega}, D_{\omega}) \\
  0 &= -y_{\omega} + x_\mathrm{LL} + k_\mathrm{LL}(K\omega_\mathrm{db} - x_\mathrm{LL}) \\
  0 &= -e_G + k_\mathrm{base}(P_\mathrm{ref} + P_\mathrm{aux}) - y_{\omega} - P_\mathrm{GV} \\
  0 &= -r_G + \text{clamp}\left(\dfrac{1}{T_3}e_G;\, U_\mathrm{c}, U_\mathrm{o}\right) \\
  0 &= -P_\mathrm{GV}^\mathrm{nl} + N_\mathrm{GV}(P_\mathrm{GV}) \\
  0 &= -k_\mathrm{base}P_\mathrm{m}^\mathrm{HP} + K_1x_4 + K_3x_5 + K_5x_6 + K_7x_7 \\
  0 &= -k_\mathrm{base}P_\mathrm{m}^\mathrm{LP} + K_2x_4 + K_4x_5 + K_6x_6 + K_8x_7
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  \omega &\leftarrow \text{rotor speed deviation} \\
  P_\mathrm{ref} &\leftarrow \text{load reference on system base} \\
  P_\mathrm{aux} &\leftarrow \text{auxiliary reference on system base}
\end{aligned}
```

### Internal Initialization

All internal derivatives are set to zero. Initialization requires
$P^{\min}\le P_\mathrm{GV}\le P^{\max}$.

```math
\begin{aligned}
  \omega_\mathrm{db} &\leftarrow \text{deadband1}(\omega;\, -D_{\omega}, D_{\omega}) \\
  x_\mathrm{LL}, y_{\omega} &\leftarrow K\omega_\mathrm{db} \\
  P_\mathrm{GV} &\leftarrow k_\mathrm{base}(P_\mathrm{ref} + P_\mathrm{aux}) - y_{\omega} \\
  e_G, r_G &\leftarrow 0 \\
  P_\mathrm{GV}^\mathrm{nl} &\leftarrow N_\mathrm{GV}(P_\mathrm{GV}) \\
  x_4, x_5, x_6, x_7 &\leftarrow P_\mathrm{GV}^\mathrm{nl}
\end{aligned}
```

### Output Initialization

```math
\begin{aligned}
  P_\mathrm{m}^\mathrm{HP} &\leftarrow \dfrac{1}{k_\mathrm{base}}(K_1 + K_3 + K_5 + K_7)P_\mathrm{GV}^\mathrm{nl} \\
  P_\mathrm{m}^\mathrm{LP} &\leftarrow \dfrac{1}{k_\mathrm{base}}(K_2 + K_4 + K_6 + K_8)P_\mathrm{GV}^\mathrm{nl}
\end{aligned}
```

## Monitors

Monitor    | Units  | Description                    | Note
-----------|--------|--------------------------------|------------------------------------------
`pmech_hp` | [p.u.] | High-pressure mechanical power | $P_\mathrm{m}^\mathrm{HP}$; system base
`pmech_lp` | [p.u.] | Low-pressure mechanical power  | $P_\mathrm{m}^\mathrm{LP}$; system base
`pgv`      | [p.u.] | Governor output                | $P_\mathrm{GV}$; component base
`xll`      | [p.u.] | Governor lead-lag state        | $x_\mathrm{LL}$
`x4`       | [p.u.] | Turbine bowl state             | $x_4$; component base
`x5`       | [p.u.] | Reheater state                 | $x_5$; component base
`x6`       | [p.u.] | Crossover state                | $x_6$; component base
`x7`       | [p.u.] | Double-reheat state            | $x_7$; component base
