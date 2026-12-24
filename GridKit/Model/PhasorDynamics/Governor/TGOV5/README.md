# TGOV5

TGOV5 is the IEEE type 1 speed-governor model extended by a boiler. It has a
load reference control, a drum with steam pressure drop, a fuel controller on
the pressure error, four turbine stages, and high- and low-pressure shaft
outputs.

## Notes

- `Psp` is the initial throttle pressure. A positive value replaces `C3` by the
  value that gives this pressure. With `Psp` of 0 the pressure follows from
  `C3` and `K13`.
- `B` acts on the deviation of `freq` from 1.0 p.u.
- The fuel transport delay `Td` is not modeled and must be zero.
- The steady state follows from `pmech`. The machine on `pmechlp` must be
  dispatched at $K_\mathrm{LP} / K_\mathrm{HP}$ of that power.
- The default load reference follows `pref` (`Kl` = 1, `Kmw` = 0). `Kmw` = 1
  and `Kl` = 0 give a control of the electrical power.

## Block Diagram

![TGOV5 governor block diagram](../../../../../docs/Figures/PhasorDynamics/TGOV5/diagram.png)

Figure 1: TGOV5 governor model. Figure courtesy of the
[PowerWorld TGOV5 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20TGOV5.htm).

## Model Parameters

Symbol            | Units    | JSON      | Description                                         | Typical Value | Note
------------------|----------|-----------|-----------------------------------------------------|---------------|--------------------------------
$S^\mathrm{base}$ | [MVA]    | `mva`     | Component power base                                | 100.0         |
$K$               | [p.u.]   | `K`       | Governor gain, reciprocal of droop                  | 20.0          |
$T_1$             | [s]      | `T1`      | Governor lag time constant                          | 0.2           |
$T_2$             | [s]      | `T2`      | Governor lead time constant                         | 0.0           |
$T_3$             | [s]      | `T3`      | Valve positioner time constant                      | 0.1           |
$U_\mathrm{o}$    | [p.u./s] | `Uo`      | Maximum valve opening velocity                      | 0.1           |
$U_\mathrm{c}$    | [p.u./s] | `Uc`      | Maximum valve closing velocity                      | -0.2          |
$V^{\max}$        | [p.u.]   | `Vmax`    | Maximum valve position                              | 1.0           |
$V^{\min}$        | [p.u.]   | `Vmin`    | Minimum valve position                              | 0.0           |
$T_4$             | [s]      | `T4`      | Steam bowl time constant                            | 0.3           |
$K_1$             | [p.u.]   | `K1`      | High-pressure power fraction of the steam bowl      | 0.3           |
$K_2$             | [p.u.]   | `K2`      | Low-pressure power fraction of the steam bowl       | 0.0           |
$T_5$             | [s]      | `T5`      | Reheater time constant                              | 7.0           |
$K_3$             | [p.u.]   | `K3`      | High-pressure power fraction of the reheater        | 0.4           |
$K_4$             | [p.u.]   | `K4`      | Low-pressure power fraction of the reheater         | 0.0           |
$T_6$             | [s]      | `T6`      | Crossover time constant                             | 0.4           |
$K_5$             | [p.u.]   | `K5`      | High-pressure power fraction of the crossover       | 0.3           |
$K_6$             | [p.u.]   | `K6`      | Low-pressure power fraction of the crossover        | 0.0           |
$T_7$             | [s]      | `T7`      | Double reheat time constant                         | 0.0           |
$K_7$             | [p.u.]   | `K7`      | High-pressure power fraction of the double reheat   | 0.0           |
$K_8$             | [p.u.]   | `K8`      | Low-pressure power fraction of the double reheat    | 0.0           |
$K_9$             | [p.u.]   | `K9`      | Pressure drop gain of the drum pressure             | 0.0           |
$K_{10}$          | [p.u.]   | `K10`     | Fuel feedforward gain of the steam flow             | 0.2           |
$K_{11}$          | [p.u.]   | `K11`     | Fuel feedforward gain of the desired power          | 0.6           |
$K_{12}$          | [p.u.]   | `K12`     | Pressure error bias gain of the load reference      | 0.0           |
$K_{13}$          | [p.u.]   | `K13`     | Pressure setpoint gain of the power demand          | 0.0           |
$K_{14}$          | [p.u./s] | `K14`     | Load reference integrator gain                      | 0.1           | 0: constant load reference
$R^{\max}$        | [p.u./s] | `Rmax`    | Maximum load reference rate                         | 0.05          |
$R^{\min}$        | [p.u./s] | `Rmin`    | Minimum load reference rate                         | -0.05         |
$L^{\max}$        | [p.u.]   | `Lmax`    | Maximum load reference                              | 1.1           |
$L^{\min}$        | [p.u.]   | `Lmin`    | Minimum load reference                              | 0.0           |
$C_1$             | [p.u.]   | `C1`      | Pressure drop coefficient                           | 0.1           |
$C_2$             | [p.u.]   | `C2`      | Pressure error bias gain                            | 0.5           |
$C_3$             | [p.u.]   | `C3`      | Pressure setpoint offset                            | 0.0           | Replaced when `Psp` is positive
$B$               | [p.u.]   | `B`       | Frequency bias of the desired power                 | 0.0           |
$C_\mathrm{B}$    | [s]      | `Cb`      | Boiler storage time constant                        | 200.0         |
$K_\mathrm{I}$    | [1/s]    | `Ki`      | Pressure controller integral gain                   | 0.01          |
$T_\mathrm{I}$    | [s]      | `Ti`      | Pressure controller proportional lead time constant | 200.0         |
$T_\mathrm{R}$    | [s]      | `Tr`      | Pressure controller lead time constant              | 10.0          |
$T_\mathrm{R1}$   | [s]      | `Tr1`     | Pressure controller lag time constant               | 1.0           |
$C^{\max}$        | [p.u.]   | `Cmax`    | Maximum pressure controller output                  | 1.0           |
$C^{\min}$        | [p.u.]   | `Cmin`    | Minimum pressure controller output                  | -0.2          |
$T_\mathrm{D}$    | [s]      | `Td`      | Fuel transport delay                                | 0.0           | Must be 0
$T_\mathrm{F}$    | [s]      | `Tf`      | Fuel system time constant                           | 25.0          |
$T_\mathrm{W}$    | [s]      | `Tw`      | Water wall time constant                            | 7.0           |
$P_\mathrm{set}$  | [p.u.]   | `Psp`     | Initial throttle pressure                           | 1.0           |
$T_\mathrm{MW}$   | [s]      | `Tmw`     | Power transducer time constant                      | 0.1           |
$K_\mathrm{L}$    | [p.u.]   | `Kl`      | Load reference feedback gain                        | 1.0           |
$K_\mathrm{MW}$   | [p.u.]   | `Kmw`     | Electrical power feedback gain                      | 0.0           |
$D_\mathrm{PE}$   | [p.u.]   | `DeltaPe` | Pressure error deadband half-width                  | 0.02          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_1, T_3, T_4, T_5, T_6, T_7, C_\mathrm{B}, T_\mathrm{R1}, T_\mathrm{F}, T_\mathrm{W}, T_\mathrm{MW}\} \\
  S^\mathrm{base} &> 0 \\
  K, T_2, K_9, K_{13}, K_{14}, C_1, K_\mathrm{I}, T_\mathrm{I}, T_\mathrm{R}, P_\mathrm{set}, K_\mathrm{L}, K_\mathrm{MW}, D_\mathrm{PE} &\ge 0 \\
  U_\mathrm{c} &< 0 < U_\mathrm{o} \\
  V^{\min} &\le V^{\max} \\
  K_\mathrm{HP} &> 0 \\
  R^{\min} &< 0 < R^{\max} \\
  L^{\min} &\le L^{\max} \\
  C^{\min} &< C^{\max} \\
  T_\mathrm{D} &= 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  K_\mathrm{HP} &= K_1 + K_3 + K_5 + K_7 \\
  K_\mathrm{LP} &= K_2 + K_4 + K_6 + K_8 \\
  (e^{\min}, e^{\max}) &= \begin{cases} (R^{\min}/K_{14}, R^{\max}/K_{14}) & K_{14} > 0 \\[1ex] (R^{\min}, R^{\max}) & K_{14} = 0 \end{cases} \\
  c_3 &= \text{pressure setpoint offset in effect, set by initialization}
\end{aligned}
```

## Model Ports

Name      | Port   | Init    | Description
----------|--------|---------|------------------------------------------------
`speed`   | Input  | Known   | High-pressure machine speed deviation
`freq`    | Input  | Known   | Bus frequency, absolute per unit
`pelec`   | Input  | Known   | Machine electrical power
`pref`    | Input  | Unknown | Active-power reference
`paux`    | Input  | Known   | Auxiliary power input
`pmech`   | Output | Known   | High-pressure mechanical power output; required
`pmechlp` | Output | Unknown | Low-pressure mechanical power output

## Model Variables

### Internal Variables

#### Differential

Symbol            | Units  | Description                        | Note
------------------|--------|------------------------------------|-----------------------------------
$V$               | [p.u.] | Valve position                     | State 1 in Fig. 1; component base
$x_\mathrm{LL}$   | [p.u.] | Governor lead-lag state            | State 2 in Fig. 1; component base
$m_s$             | [p.u.] | Steam flow of the turbine bowl     | State 3 in Fig. 1; component base
$P_5$             | [p.u.] | Reheater power                     | State 4 in Fig. 1; component base
$P_6$             | [p.u.] | Crossover power                    | State 5 in Fig. 1; component base
$P_7$             | [p.u.] | Double reheat power                | State 6 in Fig. 1; component base
$P^\mathrm{meas}$ | [p.u.] | Filtered electrical power          | State 7 in Fig. 1; component base
$P_\mathrm{O}$    | [p.u.] | Load reference                     | State 8 in Fig. 1; component base
$x_\mathrm{F}$    | [p.u.] | Fuel flow                          | State 9 in Fig. 1; component base
$x_\mathrm{W}$    | [p.u.] | Heat release                       | State 10 in Fig. 1; component base
$x_\mathrm{C}$    | [p.u.] | Pressure controller lead-lag state | State 11 in Fig. 1
$x_\mathrm{I}$    | [p.u.] | Pressure controller integral       | State 12 in Fig. 1
$P_\mathrm{D}$    | [p.u.] | Drum pressure                      | State 13 in Fig. 1

#### Algebraic

Symbol                     | Units  | Description                    | Note
---------------------------|--------|--------------------------------|-----------------------------------------
$P_\mathrm{m}^\mathrm{HP}$ | [p.u.] | High-pressure mechanical power | System base; published through `pmech`
$P_\mathrm{m}^\mathrm{LP}$ | [p.u.] | Low-pressure mechanical power  | System base; published through `pmechlp`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                           | Note
-----------------|--------|---------------------------------------|-----------------------------------------------------------------
$\omega$         | [p.u.] | High-pressure machine speed deviation | Signal port `speed`
$f$              | [p.u.] | Bus frequency, absolute per unit      | Signal port `freq`; Required when `B` is nonzero
$P_\mathrm{e}$   | [p.u.] | Machine electrical power              | Signal port `pelec`; system base; Required when `Kmw` is nonzero
$P^\mathrm{ref}$ | [p.u.] | Active-power reference                | Signal port `pref`; system base
$P^\mathrm{aux}$ | [p.u.] | Auxiliary power input                 | Signal port `paux`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  P_\mathrm{dem} &= k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) \\
  P_\mathrm{des} &= P_\mathrm{dem} - B(f - 1) \\
  P_\mathrm{SP} &= K_{13}P_\mathrm{dem} + c_3 \\
  P_\mathrm{T} &= P_\mathrm{D} - m_s^2(C_1 - K_9 P_\mathrm{D}) \\
  P_\mathrm{E} &= P_\mathrm{SP} - P_\mathrm{T} \\
  b_\mathrm{E} &= (C_2 + K_{12}P_\mathrm{SP}P_\mathrm{O})\,\text{deadband2}(P_\mathrm{E};\, -D_\mathrm{PE}, D_\mathrm{PE}) \\
  y_\mathrm{C} &= \text{leadlag}(P_\mathrm{E}, x_\mathrm{C}; T_\mathrm{R}, T_\mathrm{R1}) \\
  u_\mathrm{C} &= K_\mathrm{I}T_\mathrm{I}y_\mathrm{C} + x_\mathrm{I}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V} + \text{antiwindup}\left(V, \text{clamp}\left(\dfrac{1}{T_3}\left[P_\mathrm{O} - \text{leadlag}(K\omega, x_\mathrm{LL}; T_2, T_1) - V\right];\, U_\mathrm{c}, U_\mathrm{o}\right);\, V^{\min}, V^{\max}\right) \\
  0 &= -\dot{x}_\mathrm{LL} + \dfrac{1}{T_1}(K\omega - x_\mathrm{LL}) \\
  0 &= -\dot{m}_s + \dfrac{1}{T_4}(V P_\mathrm{T} - m_s) \\
  0 &= -\dot{P}_5 + \dfrac{1}{T_5}(m_s - P_5) \\
  0 &= -\dot{P}_6 + \dfrac{1}{T_6}(P_5 - P_6) \\
  0 &= -\dot{P}_7 + \dfrac{1}{T_7}(P_6 - P_7) \\
  0 &= -\dot{P}^\mathrm{meas} + \dfrac{1}{T_\mathrm{MW}}(k_\mathrm{base}P_\mathrm{e} - P^\mathrm{meas}) \\
  0 &= -\dot{P}_\mathrm{O} + K_{14}\,\text{antiwindup}\left(P_\mathrm{O}, \text{clamp}\left(P_\mathrm{des} - b_\mathrm{E} - K_\mathrm{MW}P^\mathrm{meas} - K_\mathrm{L}P_\mathrm{O};\, e^{\min}, e^{\max}\right);\, L^{\min}, L^{\max}\right) \\
  0 &= -\dot{x}_\mathrm{F} + \dfrac{1}{T_\mathrm{F}}\left[\text{clamp}(u_\mathrm{C};\, C^{\min}, C^{\max}) + K_{11}P_\mathrm{des} + K_{10}m_s - x_\mathrm{F}\right] \\
  0 &= -\dot{x}_\mathrm{W} + \dfrac{1}{T_\mathrm{W}}(x_\mathrm{F} - x_\mathrm{W}) \\
  0 &= -\dot{x}_\mathrm{C} + \dfrac{1}{T_\mathrm{R1}}(P_\mathrm{E} - x_\mathrm{C}) \\
  0 &= -\dot{x}_\mathrm{I} + K_\mathrm{I}\,\text{antiwindup}(u_\mathrm{C}, y_\mathrm{C};\, C^{\min}, C^{\max}) \\
  0 &= -\dot{P}_\mathrm{D} + \dfrac{1}{C_\mathrm{B}}(x_\mathrm{W} - m_s)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{base} P_\mathrm{m}^\mathrm{HP} + K_1 m_s + K_3 P_5 + K_5 P_6 + K_7 P_7 \\
  0 &= -k_\mathrm{base} P_\mathrm{m}^\mathrm{LP} + K_2 m_s + K_4 P_5 + K_6 P_6 + K_8 P_7
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  P_\mathrm{m}^\mathrm{HP} &\leftarrow \text{high-pressure mechanical power} \\
  \omega &\leftarrow \text{high-pressure machine speed deviation or 0} \\
  f &\leftarrow \text{bus frequency, absolute per unit or 1.0} \\
  P_\mathrm{e} &\leftarrow \text{machine electrical power or 0} \\
  P^\mathrm{aux} &\leftarrow \text{auxiliary power input or 0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  m_s &\leftarrow \dfrac{k_\mathrm{base}}{K_\mathrm{HP}}P_\mathrm{m}^\mathrm{HP} \\
  P_5 &\leftarrow m_s \\
  P_6 &\leftarrow m_s \\
  P_7 &\leftarrow m_s \\
  P_\mathrm{m}^\mathrm{LP} &\leftarrow \dfrac{K_\mathrm{LP}}{k_\mathrm{base}}m_s \\
  x_\mathrm{LL} &\leftarrow K\omega \\
  P^\mathrm{meas} &\leftarrow k_\mathrm{base}P_\mathrm{e} \\
  P_\mathrm{T} &\leftarrow \begin{cases} P_\mathrm{set} & P_\mathrm{set} > 0 \\ P_\mathrm{SP} & P_\mathrm{set} = 0 \end{cases} \\
  V &\leftarrow \dfrac{m_s}{P_\mathrm{T}} \\
  P_\mathrm{O} &\leftarrow V + x_\mathrm{LL} + T_3\,\text{clamp}^{-1}(0;\, U_\mathrm{c}, U_\mathrm{o}) \\
  P_\mathrm{dem} &\leftarrow B(f - 1) + K_\mathrm{MW}P^\mathrm{meas} + K_\mathrm{L}P_\mathrm{O} + \text{clamp}^{-1}(0;\, e^{\min}, e^{\max}) \\
  c_3 &\leftarrow \begin{cases} P_\mathrm{set} - K_{13}P_\mathrm{dem} & P_\mathrm{set} > 0 \\ C_3 & P_\mathrm{set} = 0 \end{cases} \\
  P_\mathrm{D} &\leftarrow \dfrac{P_\mathrm{T} + C_1 m_s^2}{1 + K_9 m_s^2} \\
  x_\mathrm{F} &\leftarrow m_s \\
  x_\mathrm{W} &\leftarrow m_s \\
  x_\mathrm{C} &\leftarrow 0 \\
  y_\mathrm{F} &\leftarrow (1 - K_{10})m_s - K_{11}P_\mathrm{des} \\
  x_\mathrm{I} &\leftarrow \text{clamp}^{-1}(y_\mathrm{F};\, C^{\min}, C^{\max})
\end{aligned}
```

Initialization rejects $m_s \le 0$, $P_\mathrm{T} \le 0.01$, $V$ outside
$[V^{\min}, V^{\max}]$, $P_\mathrm{O}$ outside $[L^{\min}, L^{\max}]$, and
$y_\mathrm{F}$ outside $(C^{\min}, C^{\max})$.

### Output Initialization

```math
\begin{aligned}
  P^\mathrm{ref} &\leftarrow \dfrac{P_\mathrm{dem}}{k_\mathrm{base}} - P^\mathrm{aux}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor     | Units  | Description                           | Note
------------|--------|---------------------------------------|-----------------------------------------
`pmech`     | [p.u.] | High-pressure mechanical power output | $P_\mathrm{m}^\mathrm{HP}$ (system base)
`pmechlp`   | [p.u.] | Low-pressure mechanical power output  | $P_\mathrm{m}^\mathrm{LP}$ (system base)
`valve`     | [p.u.] | Valve position                        | $V$ (component base)
`reference` | [p.u.] | Load reference                        | $P_\mathrm{O}$ (component base)
`drum`      | [p.u.] | Drum pressure                         | $P_\mathrm{D}$
`steamflow` | [p.u.] | Steam flow                            | $m_s$ (component base)
