# CCOMP4

CCOMP4 is the voltage compensator of a machine that shares its terminal bus
with up to three sister units. It adds cross-current and reactive-current
compensation to the terminal voltage that the exciter regulates.

## Notes

- Each unit has its own CCOMP4. Unit 1 is the machine of the model, units 2 to 4
  are its sister units.
- The currents of all units are on the component base, also those of a sister
  unit with another rating.
- The output drives the `ec` input of the exciter.
- A positive $K_1$ raises the compensated voltage with the reactive power of
  unit 1, a positive $K_2$, $K_3$ or $K_4$ lowers it with that of a sister unit.
- The data of the
  [WECC CCOMP model](https://www.wecc.org/sites/default/files/documents/products/2024/Cross-Current_Compensation.pdf)
  convert to $K_1 = -(x_c + x_\mathrm{comp})$ and $K_2 = -x_c$.

## Block Diagram

![CCOMP4 voltage compensator block diagram](../../../../../docs/Figures/PhasorDynamics/CCOMP4/diagram.png)

Figure 1: CCOMP4 voltage compensator model. Figure courtesy of the
[PowerWorld CCOMP4 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Voltage%20Compensator%20CCOMP4.htm).

## Model Parameters

Symbol            | Units  | JSON   | Description                     | Typical Value | Note
------------------|--------|--------|---------------------------------|---------------|-----------------
$S^\mathrm{base}$ | [MVA]  | `mva`  | Component power base            | 100.0         | Rating of unit 1
$K_1$             | [p.u.] | `K1`   | Compensation constant of unit 1 | 0.08          |
$K_2$             | [p.u.] | `K2`   | Compensation constant of unit 2 | 0.13          |
$K_3$             | [p.u.] | `K3`   | Compensation constant of unit 3 | 0.0           |
$K_4$             | [p.u.] | `K4`   | Compensation constant of unit 4 | 0.0           |
$K_c$             | [p.u.] | `Kc`   | Overall gain                    | 1.0           |
$T$               | [s]    | `T`    | Time constant                   | 0.01          |
$V^{\max}$        | [p.u.] | `Vmax` | Maximum compensation voltage    | 0.2           |
$V^{\min}$        | [p.u.] | `Vmin` | Minimum compensation voltage    | -0.2          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \\
  S^\mathrm{base} &> 0 \\
  V^{\min} &< V^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}}
\end{aligned}
```

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|--------------------------------------------------------
`bus`  | Bus    | Known | Terminal bus voltage
`bus2` | Bus    | Known | Terminal bus voltage of unit 2; `bus` when unattached
`bus3` | Bus    | Known | Terminal bus voltage of unit 3; `bus` when unattached
`bus4` | Bus    | Known | Terminal bus voltage of unit 4; `bus` when unattached
`ir`   | Input  | Known | Machine terminal current, real component; required
`ii`   | Input  | Known | Machine terminal current, imaginary component; required
`ir2`  | Input  | Known | Terminal current of unit 2, real component
`ii2`  | Input  | Known | Terminal current of unit 2, imaginary component
`ir3`  | Input  | Known | Terminal current of unit 3, real component
`ii3`  | Input  | Known | Terminal current of unit 3, imaginary component
`ir4`  | Input  | Known | Terminal current of unit 4, real component
`ii4`  | Input  | Known | Terminal current of unit 4, imaginary component
`ec`   | Output | Known | Compensated terminal voltage magnitude; required

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description          | Note
-------|--------|----------------------|----------------------
$V_c$  | [p.u.] | Compensation voltage | Limited lag in Fig. 1

#### Algebraic

Symbol | Units  | Description                            | Note
-------|--------|----------------------------------------|-----------------------
$E_C$  | [p.u.] | Compensated terminal voltage magnitude | Published through `ec`

### External Variables

#### Differential

None.

#### Algebraic

Symbol   | Units  | Description                                     | Note
---------|--------|-------------------------------------------------|-------------------------------
$V_r$    | [p.u.] | Terminal voltage, real component                | Bus input
$V_i$    | [p.u.] | Terminal voltage, imaginary component           | Bus input
$V_{r2}$ | [p.u.] | Terminal voltage of unit 2, real component      | Bus input
$V_{i2}$ | [p.u.] | Terminal voltage of unit 2, imaginary component | Bus input
$V_{r3}$ | [p.u.] | Terminal voltage of unit 3, real component      | Bus input
$V_{i3}$ | [p.u.] | Terminal voltage of unit 3, imaginary component | Bus input
$V_{r4}$ | [p.u.] | Terminal voltage of unit 4, real component      | Bus input
$V_{i4}$ | [p.u.] | Terminal voltage of unit 4, imaginary component | Bus input
$I_r$    | [p.u.] | Machine terminal current, real component        | Signal port `ir`; system base
$I_i$    | [p.u.] | Machine terminal current, imaginary component   | Signal port `ii`; system base
$I_{r2}$ | [p.u.] | Terminal current of unit 2, real component      | Signal port `ir2`; system base
$I_{i2}$ | [p.u.] | Terminal current of unit 2, imaginary component | Signal port `ii2`; system base
$I_{r3}$ | [p.u.] | Terminal current of unit 3, real component      | Signal port `ir3`; system base
$I_{i3}$ | [p.u.] | Terminal current of unit 3, imaginary component | Signal port `ii3`; system base
$I_{r4}$ | [p.u.] | Terminal current of unit 4, real component      | Signal port `ir4`; system base
$I_{i4}$ | [p.u.] | Terminal current of unit 4, imaginary component | Signal port `ii4`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup).

```math
\begin{aligned}
  E_T &= \sqrt{V_r^2 + V_i^2} \\
  E_{T2} &= \sqrt{V_{r2}^2 + V_{i2}^2} \\
  E_{T3} &= \sqrt{V_{r3}^2 + V_{i3}^2} \\
  E_{T4} &= \sqrt{V_{r4}^2 + V_{i4}^2} \\
  I_{q1} &= \dfrac{k_\mathrm{base}}{E_T}(V_i I_r - V_r I_i) \\
  I_{q2} &= \dfrac{k_\mathrm{base}}{E_{T2}}(V_{i2} I_{r2} - V_{r2} I_{i2}) \\
  I_{q3} &= \dfrac{k_\mathrm{base}}{E_{T3}}(V_{i3} I_{r3} - V_{r3} I_{i3}) \\
  I_{q4} &= \dfrac{k_\mathrm{base}}{E_{T4}}(V_{i4} I_{r4} - V_{r4} I_{i4}) \\
  u_c &= K_c(K_2 I_{q2} + K_3 I_{q3} + K_4 I_{q4} - K_1 I_{q1})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_c + \text{antiwindup}\left(V_c, \dfrac{1}{T}(u_c - V_c);\, V^{\min}, V^{\max}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -E_C + E_T - V_c
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol   | Units  | JSON  | Description                                     | Default
---------|--------|-------|-------------------------------------------------|--------
$E_C$    | [p.u.] | `ec`  | Compensated terminal voltage magnitude          |
$I_r$    | [p.u.] | `ir`  | Machine terminal current, real component        | 0.0
$I_i$    | [p.u.] | `ii`  | Machine terminal current, imaginary component   | 0.0
$I_{r2}$ | [p.u.] | `ir2` | Terminal current of unit 2, real component      | 0.0
$I_{i2}$ | [p.u.] | `ii2` | Terminal current of unit 2, imaginary component | 0.0
$I_{r3}$ | [p.u.] | `ir3` | Terminal current of unit 3, real component      | 0.0
$I_{i3}$ | [p.u.] | `ii3` | Terminal current of unit 3, imaginary component | 0.0
$I_{r4}$ | [p.u.] | `ir4` | Terminal current of unit 4, real component      | 0.0
$I_{i4}$ | [p.u.] | `ii4` | Terminal current of unit 4, imaginary component | 0.0

### Input Initialization

```math
\begin{aligned}
  V_r, V_i &\leftarrow \text{terminal bus voltage} \\
  V_{r2}, V_{i2}, V_{r3}, V_{i3}, V_{r4}, V_{i4} &\leftarrow \text{terminal bus voltage of units 2 to 4}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  V_c &\leftarrow E_T - E_C
\end{aligned}
```

## Monitors

Monitor | Units  | Description                            | Note
--------|--------|----------------------------------------|------
`ec`    | [p.u.] | Compensated terminal voltage magnitude | $E_C$
`vc`    | [p.u.] | Compensation voltage                   | $V_c$
