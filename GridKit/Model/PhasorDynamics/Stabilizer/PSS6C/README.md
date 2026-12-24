# PSS6C

PSS6C is the IEEE 421.5-2016 dual-input stabilizer in canonical form. It
derives accelerating power from the electrical power and machine speed and
passes it through a chain of four integrators with common feedback. An output
logic needs a minimum electrical power.

## Notes

- The wiring is that of input codes `Ics1` = 3 and `Ics2` = 1, where 1 is the
  speed deviation and 3 the electrical power on machine base. Another signal
  can be wired to `speed` if it is a per-unit deviation, such as the bus
  frequency deviation.
- A zero $K_{i3}$ or $K_{i4}$ shortens the canonical chain to two or three
  integrators.
- The output logic is a smooth switch at one power and has no hysteresis, so
  `PSSDeactivation` must equal `PSSActivation`. Zero disables it.
- `Xcomp` and `Tcomp` belong to the compensated frequency of input code 7. That
  signal comes from its source.

## Block Diagram

![PSS6C stabilizer block diagram](../../../../../docs/Figures/PhasorDynamics/PSS6C/diagram.png)

Figure 1: PSS6C stabilizer model. Figure courtesy of the
[PowerWorld PSS6C model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Stabilizer%20PSS6C.htm).

## Model Parameters

Symbol                        | Units  | JSON              | Description                                       | Typical Value | Note
------------------------------|--------|-------------------|---------------------------------------------------|---------------|-----
$S^\mathrm{mach}$             | [MVA]  | `mva`             | Machine power base                                | 100.0         |
$K_{S1}$                      | [p.u.] | `Ks1`             | Power lag gain                                    | 1.0           |
$T_1$                         | [s]    | `T1`              | Power transducer time constant                    | 0.02          |
$T_3$                         | [s]    | `T3`              | Power lag time constant                           | 0.2           |
$K_{S2}$                      | [p.u.] | `Ks2`             | Speed transducer gain                             | 1.0           |
$M_\mathrm{acc}$              | [s]    | `Macc`            | Speed derivative gain, twice the inertia constant | 7.0           |
$T_2$                         | [s]    | `T2`              | Speed transducer time constant                    | 0.02          |
$T_4$                         | [s]    | `T4`              | Speed derivative time constant                    | 0.2           |
$T_D$                         | [s]    | `Td`              | Washout time constant                             | 10.0          |
$K_0$                         | [p.u.] | `K0`              | Gain of the chain input                           | 0.012         |
$K_1$                         | [p.u.] | `K1`              | Gain of the first integrator                      | 0.488         |
$K_2$                         | [p.u.] | `K2`              | Gain of the second integrator                     | 0.064         |
$K_3$                         | [p.u.] | `K3`              | Gain of the third integrator                      | 0.224         |
$K_4$                         | [p.u.] | `K4`              | Gain of the fourth integrator                     | 0.1           |
$K_{i3}$                      | [p.u.] | `Ki3`             | Third integrator input gain                       | 1.0           |
$K_{i4}$                      | [p.u.] | `Ki4`             | Fourth integrator input gain                      | 1.0           |
$K_S$                         | [p.u.] | `Ks`              | Main gain                                         | 1.0           |
$T_{i1}$                      | [s]    | `Ti1`             | First integrator time constant                    | 0.076         |
$T_{i2}$                      | [s]    | `Ti2`             | Second integrator time constant                   | 0.086         |
$T_{i3}$                      | [s]    | `Ti3`             | Third integrator time constant                    | 1.068         |
$T_{i4}$                      | [s]    | `Ti4`             | Fourth integrator time constant                   | 1.913         |
$V_\mathrm{SI1}^{\max}$       | [p.u.] | `Vsi1max`         | Maximum power input                               | 2.0           |
$V_\mathrm{SI1}^{\min}$       | [p.u.] | `Vsi1min`         | Minimum power input                               | -2.0          |
$V_\mathrm{SI2}^{\max}$       | [p.u.] | `Vsi2max`         | Maximum speed input                               | 2.0           |
$V_\mathrm{SI2}^{\min}$       | [p.u.] | `Vsi2min`         | Minimum speed input                               | -2.0          |
$V_\mathrm{ST}^{\max}$        | [p.u.] | `VSTmax`          | Maximum stabilizer output                         | 0.1           |
$V_\mathrm{ST}^{\min}$        | [p.u.] | `VSTmin`          | Minimum stabilizer output                         | -0.1          |
$P_\mathrm{PSS}^\mathrm{on}$  | [MW]   | `PSSActivation`   | Electrical power above which the output is active | 0.0           |
$P_\mathrm{PSS}^\mathrm{off}$ | [MW]   | `PSSDeactivation` | Electrical power below which the output is zero   | 0.0           |
$T_\mathrm{pg}$               | [s]    | `Tpgfilt`         | Output logic power filter time constant           | 0.05          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_1, T_3, T_2, T_4, T_\mathrm{pg}\} \\
  S^\mathrm{mach} &> 0 \\
  K_{i3}, K_{i4}, P_\mathrm{PSS}^\mathrm{on}, P_\mathrm{PSS}^\mathrm{off} &\ge 0 \\
  T_D &> 0 \\
  T_{i1}, T_{i2}, T_{i3}, T_{i4} &> 0 \\
  V_\mathrm{SI1}^{\min} &< V_\mathrm{SI1}^{\max} \\
  V_\mathrm{SI2}^{\min} &< V_\mathrm{SI2}^{\max} \\
  V_\mathrm{ST}^{\min} &\le 0 \le V_\mathrm{ST}^{\max} \\
  P_\mathrm{PSS}^\mathrm{off} &= P_\mathrm{PSS}^\mathrm{on}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{mach}} \\
  s_P &= \begin{cases} 1 & P_\mathrm{PSS}^\mathrm{on} > 0 \\
  0 & P_\mathrm{PSS}^\mathrm{on} = 0 \end{cases} \\
  P^\mathrm{on} &= \dfrac{P_\mathrm{PSS}^\mathrm{on}}{S^\mathrm{mach}}
\end{aligned}
```

## Model Ports

Name     | Port   | Init  | Description
---------|--------|-------|-----------------------------------
`speed`  | Input  | Known | Machine speed deviation; required
`pelec`  | Input  | Known | Machine electrical power; required
`output` | Output | Known | Limited stabilizer signal

## Model Variables

### Internal Variables

#### Differential

Symbol   | Units    | Description                              | Note
---------|----------|------------------------------------------|-----------------------------------
$x_1$    | [p.u.]   | Washout state                            | State 1 in Fig. 1
$x_2$    | [p.u.]   | Power transducer state                   | State 2 in Fig. 1; component base
$x_3$    | [p.u.]   | Speed transducer state                   | State 3 in Fig. 1
$x_4$    | [p.u.]   | Power lag state                          | State 4 in Fig. 1; component base
$x_5$    | [p.u.]   | Speed derivative state                   | State 5 in Fig. 1
$x_6$    | [p.u. s] | First integrator of the canonical chain  | State 6 in Fig. 1 times $T_{i1}$
$x_7$    | [p.u. s] | Second integrator of the canonical chain | State 7 in Fig. 1 times $T_{i2}$
$x_8$    | [p.u. s] | Third integrator of the canonical chain  | State 8 in Fig. 1 times $T_{i3}$
$x_9$    | [p.u. s] | Fourth integrator of the canonical chain | State 9 in Fig. 1 times $T_{i4}$
$x_{10}$ | [p.u.]   | Filtered electrical power                | State 10 in Fig. 1; component base

#### Algebraic

Symbol          | Units  | Description               | Note
----------------|--------|---------------------------|---------------------------
$V_\mathrm{ss}$ | [p.u.] | Limited stabilizer signal | Published through `output`

### External Variables

#### Differential

None.

#### Algebraic

Symbol         | Units  | Description              | Note
---------------|--------|--------------------------|---------------------------------
$\omega$       | [p.u.] | Machine speed deviation  | Signal port `speed`
$P_\mathrm{e}$ | [p.u.] | Machine electrical power | Signal port `pelec`; system base

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`clamp`](../../../../CommonMath.md#clamp).

```math
\begin{aligned}
  c_1 &= \text{clamp}(k_\mathrm{base} P_\mathrm{e};\, V_\mathrm{SI1}^{\min}, V_\mathrm{SI1}^{\max}) \\
  c_2 &= \text{clamp}(\omega;\, V_\mathrm{SI2}^{\min}, V_\mathrm{SI2}^{\max}) \\
  v_1 &= x_2 - x_4 - \dfrac{M_\mathrm{acc}}{T_4}(x_3 - x_5) \\
  v_6 &= x_1 - v_1 - \dfrac{1}{T_{i1}} x_6 - \dfrac{1}{T_{i2}} x_7 - \dfrac{1}{T_{i3}} x_8 - \dfrac{1}{T_{i4}} x_9 \\
  v_7 &= K_0 v_6 + \dfrac{K_1}{T_{i1}} x_6 + \dfrac{K_2}{T_{i2}} x_7 + \dfrac{K_3}{T_{i3}} x_8 + \dfrac{K_4}{T_{i4}} x_9 \\
  g_P &= 1 + s_P\left[\text{above}(x_{10};\, P^\mathrm{on}) - 1\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_1 + \dfrac{1}{T_D}(v_1 - x_1) \\
  0 &= -\dot{x}_2 + \dfrac{1}{T_1}(c_1 - x_2) \\
  0 &= -\dot{x}_3 + \dfrac{1}{T_2}(K_{S2} c_2 - x_3) \\
  0 &= -\dot{x}_4 + \dfrac{1}{T_3}(K_{S1} x_2 - x_4) \\
  0 &= -\dot{x}_5 + \dfrac{1}{T_4}(x_3 - x_5) \\
  0 &= -\dot{x}_6 + v_6 \\
  0 &= -\dot{x}_7 + \dfrac{1}{T_{i1}} x_6 \\
  0 &= -\dot{x}_8 + \dfrac{K_{i3}}{T_{i2}} x_7 \\
  0 &= -\dot{x}_9 + \dfrac{K_{i4}}{T_{i3}} x_8 \\
  0 &= -\dot{x}_{10} + \dfrac{1}{T_\mathrm{pg}}(k_\mathrm{base} P_\mathrm{e} - x_{10})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_\mathrm{ss} + g_P\,\text{clamp}(K_S v_7;\, V_\mathrm{ST}^{\min}, V_\mathrm{ST}^{\max})
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol          | Units  | JSON     | Description               | Default
----------------|--------|----------|---------------------------|--------
$V_\mathrm{ss}$ | [p.u.] | `output` | Limited stabilizer signal |
$\omega$        | [p.u.] | `speed`  | Machine speed deviation   | 0.0
$P_\mathrm{e}$  | [p.u.] | `pelec`  | Machine electrical power  | 0.0

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  c_1 &\leftarrow \text{clamp}(k_\mathrm{base} P_\mathrm{e};\, V_\mathrm{SI1}^{\min}, V_\mathrm{SI1}^{\max}) \\
  x_2 &\leftarrow c_1 \\
  c_2 &\leftarrow \text{clamp}(\omega;\, V_\mathrm{SI2}^{\min}, V_\mathrm{SI2}^{\max}) \\
  x_3 &\leftarrow K_{S2} c_2 \\
  x_4 &\leftarrow K_{S1} x_2 \\
  x_5 &\leftarrow x_3 \\
  v_1 &\leftarrow x_2 - x_4 - \dfrac{M_\mathrm{acc}}{T_4}(x_3 - x_5) \\
  x_1 &\leftarrow v_1 \\
  x_{10} &\leftarrow k_\mathrm{base} P_\mathrm{e} \\
  x_6 &\leftarrow 0 \\
  x_7 &\leftarrow 0 \\
  x_8 &\leftarrow 0 \\
  x_9 &\leftarrow 0
\end{aligned}
```

## Monitors

Monitor | Units  | Description               | Note
--------|--------|---------------------------|----------------
`vss`   | [p.u.] | Limited stabilizer signal | $V_\mathrm{ss}$
