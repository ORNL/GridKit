# IEEEG1PID

IEEEG1PID is the IEEE type 1 speed-governor model with a PID controller, a
droop on measured electrical power, a rate- and position-limited valve, four
turbine stages, and high- and low-pressure shaft outputs.

## Notes

- The shaft gains $K_\mathrm{H}$ and $K_\mathrm{L}$ (`KHinit` and `KLinit` in
  Fig. 1) match both shafts to their initial power. `pmechlp` may be left open
  for a single shaft.
- `Plosshp` and `Plosslp` are on the machine bases `MBaseH` and `MBaseL`, which
  PowerWorld reads from the machines. Fig. 1 interchanges the two losses; the
  model follows its initialization formula.
- `Trate` must be positive. PowerWorld uses the sum of the machine MVA bases
  when it is zero.
- The speed deadband is evaluated on the speed scaled by $K_\omega$.

## Block Diagram

![IEEEG1PID governor block diagram](../../../../../docs/Figures/PhasorDynamics/IEEEG1PID/diagram.png)

Figure 1: IEEEG1PID governor model. Figure courtesy of the
[PowerWorld IEEEG1PID model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20IEEEG1PID.htm).

## Model Parameters

Symbol                        | Units    | JSON      | Description                                       | Typical Value | Note
------------------------------|----------|-----------|---------------------------------------------------|---------------|--------------
$R$                           | [p.u.]   | `Droop`   | Droop on electrical power                         | 0.05          |
$T_\mathrm{dc}$               | [s]      | `Tdc`     | Droop time constant                               | 0.5           |
$K_p$                         | [p.u.]   | `Kp`      | Proportional gain                                 | 10.0          |
$K_i$                         | [p.u./s] | `Ki`      | Integral gain                                     | 1.0           |
$K_d$                         | [s]      | `Kd`      | Derivative gain                                   | 0.0           |
$T_d$                         | [s]      | `Td`      | Derivative time constant                          | 0.1           |
$T_\mathrm{cv}$               | [s]      | `Tcv`     | Valve positioner time constant                    | 0.1           |
$U_\mathrm{o}$                | [p.u./s] | `Uo`      | Maximum valve opening velocity                    | 0.1           |
$U_\mathrm{c}$                | [p.u./s] | `Uc`      | Maximum valve closing velocity                    | -0.2          |
$P^{\max}$                    | [p.u.]   | `Pmax`    | Maximum valve opening                             | 1.0           |
$P^{\min}$                    | [p.u.]   | `Pmin`    | Minimum valve opening                             | 0.0           |
$P_\mathrm{throt}$            | [p.u.]   | `Pthrot`  | Throttle pressure                                 | 1.0           |
$T_b$                         | [s]      | `Tb`      | High-pressure turbine bowl time constant          | 0.3           |
$K_1$                         | [p.u.]   | `K1`      | High-pressure power fraction of the bowl          | 0.3           |
$K_2$                         | [p.u.]   | `K2`      | Low-pressure power fraction of the bowl           | 0.0           |
$T_\mathrm{rh}$               | [s]      | `Trh`     | Reheater time constant                            | 8.0           |
$K_3$                         | [p.u.]   | `K3`      | High-pressure power fraction of the reheater      | 0.4           |
$K_4$                         | [p.u.]   | `K4`      | Low-pressure power fraction of the reheater       | 0.0           |
$T_\mathrm{co}$               | [s]      | `Tco`     | Crossover time constant                           | 0.4           |
$K_5$                         | [p.u.]   | `K5`      | High-pressure power fraction of the crossover     | 0.3           |
$K_6$                         | [p.u.]   | `K6`      | Low-pressure power fraction of the crossover      | 0.0           |
$T_\mathrm{rhd}$              | [s]      | `Trhd`    | Double reheat time constant                       | 0.0           |
$K_7$                         | [p.u.]   | `K7`      | High-pressure power fraction of the double reheat | 0.0           |
$K_8$                         | [p.u.]   | `K8`      | Low-pressure power fraction of the double reheat  | 0.0           |
$P_\mathrm{loss}^\mathrm{HP}$ | [p.u.]   | `Plosshp` | High-pressure turbine power loss                  | 0.0           | Base `MBaseH`
$P_\mathrm{loss}^\mathrm{LP}$ | [p.u.]   | `Plosslp` | Low-pressure turbine power loss                   | 0.0           | Base `MBaseL`
$S^\mathrm{HP}$               | [MVA]    | `MBaseH`  | High-pressure machine base                        | 100.0         |
$S^\mathrm{LP}$               | [MVA]    | `MBaseL`  | Low-pressure machine base                         | 100.0         |
$D_\mathrm{lim}$              | [p.u.]   | `Dlim`    | Integrator margin beyond the valve limits         | 0.05          |
$D_\mathrm{H}$                | [p.u.]   | `dbH`     | Speed deadband upper limit                        | 0.0           |
$D_\mathrm{L}$                | [p.u.]   | `dbL`     | Speed deadband lower limit                        | 0.0           |
$T^\mathrm{rate}$             | [MW]     | `Trate`   | Turbine-rating power base                         | 100.0         | Required

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{dc}, T_d, T_\mathrm{cv}, T_b, T_\mathrm{rh}, T_\mathrm{co}, T_\mathrm{rhd}\} \\
  T^\mathrm{rate} &> 0 \\
  R, K_p, K_i, K_d, P_\mathrm{loss}^\mathrm{HP}, P_\mathrm{loss}^\mathrm{LP}, S^\mathrm{HP}, S^\mathrm{LP}, D_\mathrm{lim} &\ge 0 \\
  K_p + K_i &> 0 \\
  U_\mathrm{c} &< 0 < U_\mathrm{o} \\
  P^{\min} &\le P^{\max} \\
  P_\mathrm{throt} &> 0 \\
  K_\mathrm{HP} &> 0 \\
  K_\mathrm{LP} &> 0 \quad \text{when } \texttt{pmechlp} \text{ is assigned} \\
  D_\mathrm{L} &\le 0 \le D_\mathrm{H}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{T^\mathrm{rate}} \\
  K_\omega &= \max(K_p, 1) \\
  K_\mathrm{HP} &= K_1 + K_3 + K_5 + K_7 \\
  K_\mathrm{LP} &= K_2 + K_4 + K_6 + K_8 \\
  P_\mathrm{l}^\mathrm{HP} &= \dfrac{S^\mathrm{HP}}{T^\mathrm{rate}}P_\mathrm{loss}^\mathrm{HP} \\
  P_\mathrm{l}^\mathrm{LP} &= \dfrac{S^\mathrm{LP}}{T^\mathrm{rate}}P_\mathrm{loss}^\mathrm{LP} \\
  K_\mathrm{H}, K_\mathrm{L} &= \text{shaft gains, set by initialization}
\end{aligned}
```

## Model Ports

Name      | Port   | Init    | Description
----------|--------|---------|-------------------------------------------------
`speed`   | Input  | Known   | High-pressure machine speed deviation
`pelec`   | Input  | Known   | High-pressure machine electrical power; required
`peleclp` | Input  | Known   | Low-pressure machine electrical power
`pref`    | Input  | Unknown | Speed-load reference
`paux`    | Input  | Known   | Auxiliary power input
`pmech`   | Output | Known   | High-pressure mechanical power output; required
`pmechlp` | Output | Known   | Low-pressure mechanical power output

## Model Variables

### Internal Variables

#### Differential

Symbol         | Units  | Description                 | Note
---------------|--------|-----------------------------|----------------------------------
$x_R$          | [p.u.] | Electrical power droop      | State 1 in Fig. 1; component base
$x_\mathrm{I}$ | [p.u.] | Controller integrator       | State 2 in Fig. 1; component base
$x_D$          | [p.u.] | Controller derivative state | State 3 in Fig. 1; component base
$P_\mathrm{v}$ | [p.u.] | Valve opening               | State 4 in Fig. 1; component base
$P_5$          | [p.u.] | Turbine bowl power          | State 5 in Fig. 1; component base
$P_6$          | [p.u.] | Reheater power              | State 6 in Fig. 1; component base
$P_7$          | [p.u.] | Crossover power             | State 7 in Fig. 1; component base
$P_8$          | [p.u.] | Double reheat power         | State 8 in Fig. 1; component base

#### Algebraic

Symbol                     | Units  | Description                    | Note
---------------------------|--------|--------------------------------|-----------------------------------------
$P_\mathrm{m}^\mathrm{HP}$ | [p.u.] | High-pressure mechanical power | System base; published through `pmech`
$P_\mathrm{m}^\mathrm{LP}$ | [p.u.] | Low-pressure mechanical power  | System base; published through `pmechlp`

### External Variables

#### Differential

None.

#### Algebraic

Symbol                     | Units  | Description                            | Note
---------------------------|--------|----------------------------------------|-----------------------------------
$\omega$                   | [p.u.] | High-pressure machine speed deviation  | Signal port `speed`
$P_\mathrm{e}^\mathrm{HP}$ | [p.u.] | High-pressure machine electrical power | Signal port `pelec`; system base
$P_\mathrm{e}^\mathrm{LP}$ | [p.u.] | Low-pressure machine electrical power  | Signal port `peleclp`; system base
$P^\mathrm{ref}$           | [p.u.] | Speed-load reference                   | Signal port `pref`; system base
$P^\mathrm{aux}$           | [p.u.] | Auxiliary power input                  | Signal port `paux`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband).

```math
\begin{aligned}
  \omega_\mathrm{db} &= \dfrac{1}{K_\omega}\text{deadband2}(K_\omega\omega;\, K_\omega D_\mathrm{L}, K_\omega D_\mathrm{H}) \\
  e &= k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - x_R - \omega_\mathrm{db} \\
  u_\mathrm{cv} &= K_p e + x_\mathrm{I} + \dfrac{K_d}{T_d}(e - x_D)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_R + \dfrac{1}{T_\mathrm{dc}}\left[R k_\mathrm{base}(P_\mathrm{e}^\mathrm{HP} + P_\mathrm{e}^\mathrm{LP}) - x_R\right] \\
  0 &= -\dot{x}_\mathrm{I} + \text{gated}(x_\mathrm{I}, K_i e) \\
  0 &= -\dot{x}_D + \dfrac{1}{T_d}(e - x_D) \\
  0 &= -\dot{P}_\mathrm{v} + \text{antiwindup}\left(P_\mathrm{v}, \text{clamp}\left(\dfrac{1}{T_\mathrm{cv}}(u_\mathrm{cv} - P_\mathrm{v});\, U_\mathrm{c}, U_\mathrm{o}\right);\, P^{\min}, P^{\max}\right) \\
  0 &= -\dot{P}_5 + \dfrac{1}{T_b}(P_\mathrm{throt}P_\mathrm{v} - P_5) \\
  0 &= -\dot{P}_6 + \dfrac{1}{T_\mathrm{rh}}(P_5 - P_6) \\
  0 &= -\dot{P}_7 + \dfrac{1}{T_\mathrm{co}}(P_6 - P_7) \\
  0 &= -\dot{P}_8 + \dfrac{1}{T_\mathrm{rhd}}(P_7 - P_8)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{base} P_\mathrm{m}^\mathrm{HP} + K_\mathrm{H}(K_1 P_5 + K_3 P_6 + K_5 P_7 + K_7 P_8) - P_\mathrm{l}^\mathrm{HP} \\
  0 &= -k_\mathrm{base} P_\mathrm{m}^\mathrm{LP} + K_\mathrm{L}(K_2 P_5 + K_4 P_6 + K_6 P_7 + K_8 P_8) - P_\mathrm{l}^\mathrm{LP}
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  P_\mathrm{m}^\mathrm{HP} &\leftarrow \text{high-pressure mechanical power} \\
  P_\mathrm{m}^\mathrm{LP} &\leftarrow \text{low-pressure mechanical power} \\
  \omega &\leftarrow \text{high-pressure machine speed deviation or 0} \\
  P_\mathrm{e}^\mathrm{HP} &\leftarrow \text{high-pressure machine electrical power} \\
  P_\mathrm{e}^\mathrm{LP} &\leftarrow \text{low-pressure machine electrical power or 0} \\
  P^\mathrm{aux} &\leftarrow \text{auxiliary power input or 0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  P_\mathrm{H} &\leftarrow k_\mathrm{base}P_\mathrm{m}^\mathrm{HP} + P_\mathrm{l}^\mathrm{HP} \\
  P_\mathrm{L} &\leftarrow k_\mathrm{base}P_\mathrm{m}^\mathrm{LP} + P_\mathrm{l}^\mathrm{LP} \\
  P_5 &\leftarrow P_\mathrm{H} + P_\mathrm{L} \\
  K_\mathrm{H} &\leftarrow \dfrac{P_\mathrm{H}}{K_\mathrm{HP}P_5} \\
  K_\mathrm{L} &\leftarrow \begin{cases} \dfrac{P_\mathrm{L}}{K_\mathrm{LP}P_5} & K_\mathrm{LP} > 0 \\ 0 & \text{otherwise} \end{cases} \\
  P_6 &\leftarrow P_5 \\
  P_7 &\leftarrow P_5 \\
  P_8 &\leftarrow P_5 \\
  P_\mathrm{v} &\leftarrow \dfrac{P_5}{P_\mathrm{throt}} \\
  u_\mathrm{cv} &\leftarrow P_\mathrm{v} + T_\mathrm{cv}\,\text{clamp}^{-1}(0;\, U_\mathrm{c}, U_\mathrm{o}) \\
  x_\mathrm{I} &\leftarrow \begin{cases} u_\mathrm{cv} & K_i > 0 \\ 0 & K_i = 0 \end{cases} \\
  e &\leftarrow \begin{cases} 0 & K_i > 0 \\ \dfrac{u_\mathrm{cv}}{K_p} & K_i = 0 \end{cases} \\
  x_D &\leftarrow e \\
  x_R &\leftarrow R k_\mathrm{base}(P_\mathrm{e}^\mathrm{HP} + P_\mathrm{e}^\mathrm{LP}) \\
  \omega_\mathrm{db} &\leftarrow \dfrac{1}{K_\omega}\text{deadband2}(K_\omega\omega;\, K_\omega D_\mathrm{L}, K_\omega D_\mathrm{H})
\end{aligned}
```

Initialization rejects $P_5 \le 0$ and $P_\mathrm{v}$ outside $[P^{\min},
P^{\max}]$.

### Output Initialization

```math
\begin{aligned}
  P^\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}\left[e + x_R + \omega_\mathrm{db}\right] - P^\mathrm{aux}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor    | Units  | Description                           | Note
-----------|--------|---------------------------------------|-----------------------------------------
`pmech`    | [p.u.] | High-pressure mechanical power output | $P_\mathrm{m}^\mathrm{HP}$ (system base)
`pmechlp`  | [p.u.] | Low-pressure mechanical power output  | $P_\mathrm{m}^\mathrm{LP}$ (system base)
`valve`    | [p.u.] | Valve opening                         | $P_\mathrm{v}$ (component base)
`integral` | [p.u.] | Controller integrator                 | $x_\mathrm{I}$ (component base)

## Appendix A: Integrator Limit

The integrator limits act only while the valve is at the limit on the same side:

```math
\begin{aligned}
  \text{gated}(x, f) =
    \begin{cases}
      0 & x > P^{\max} + D_\mathrm{lim},\ P_\mathrm{v} \ge P^{\max},\ f > 0 \\
      0 & x < P^{\min} - D_\mathrm{lim},\ P_\mathrm{v} \le P^{\min},\ f < 0 \\
      f & \text{otherwise}
    \end{cases}
\end{aligned}
```

The model evaluates the conditions with the smooth
[`above`](../../../../CommonMath.md#above),
[`below`](../../../../CommonMath.md#below) and
[$\sigma$](../../../../CommonMath.md#logistic-function).
