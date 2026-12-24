# PFQRG

PFQRG regulates the power factor or the reactive power of a machine through the
supplementary signal of its voltage regulator.

## Notes

- The parameter `Ref` is replaced by the signals `qref` and `pfref`, which are
  the machine reactive power and power factor at rest. `J` selects the one in
  use.
- Fig. 1 adds signal and reference. The model takes the difference, reference
  less signal, so that positive gains regulate.
- The power factor is signed, positive for an overexcited and negative for an
  underexcited machine. Its error acts on the distance from unity, which is
  continuous through unity and grows with the reactive power.
- The output passes a 1 ms lag, because the measured signals jump at a fault.
- The limit acts on the output alone, and the integral part has no limit.

## Block Diagram

![PFQRG regulator block diagram](../../../../../docs/Figures/PhasorDynamics/PFQRG/diagram.png)

Figure 1: PFQRG regulator model. Figure courtesy of the
[PowerWorld PFQRG model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Stabilizer%20PFQRG.htm).

## Model Parameters

Symbol            | Units     | JSON  | Description        | Typical Value | Note
------------------|-----------|-------|--------------------|---------------|-----------------------------------
$S^\mathrm{mach}$ | [MVA]     | `mva` | Machine power base | 100.0         |
$J$               | [integer] | `J`   | Control mode       | 1             | 0: power factor; 1: reactive power
$K_P$             | [p.u.]    | `Kp`  | Proportional gain  | 0.05          |
$K_I$             | [p.u./s]  | `Ki`  | Integral gain      | 0.1           |
$V_S^{\max}$      | [p.u.]    | `Max` | Output limit       | 0.1           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  S^\mathrm{mach} &> 0 \\
  K_P, K_I &\ge 0 \\
  J &\in \{0, 1\} \\
  K_P + K_I &> 0 \\
  V_S^{\max} &> 0
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{mach}} \\
  s_Q &= \begin{cases} 1 & J = 1 \\
  0 & J = 0 \end{cases} \\
  \epsilon_S &= 10^{-3} \\
  T_\mathrm{out} &= 10^{-3}
\end{aligned}
```

## Model Ports

Name     | Port   | Init  | Description
---------|--------|-------|--------------------------------------------------------
`bus`    | Bus    | Known | Terminal bus voltage
`ir`     | Input  | Known | Machine terminal current, real component; required
`ii`     | Input  | Known | Machine terminal current, imaginary component; required
`qref`   | Input  | Known | Reactive power reference
`pfref`  | Input  | Known | Signed power factor reference
`output` | Output | Known | Limited supplementary signal

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description                  | Note
----------------|--------|------------------------------|---------------------------
$x_I$           | [p.u.] | Integral state               | State 1 in Fig. 1
$V_\mathrm{ss}$ | [p.u.] | Limited supplementary signal | Published through `output`

#### Algebraic

None.

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                                   | Note
-----------------|--------|-----------------------------------------------|--------------------------------
$V_r$            | [p.u.] | Terminal voltage, real component              | Bus input
$V_i$            | [p.u.] | Terminal voltage, imaginary component         | Bus input
$I_r$            | [p.u.] | Machine terminal current, real component      | Signal port `ir`; system base
$I_i$            | [p.u.] | Machine terminal current, imaginary component | Signal port `ii`; system base
$Q^\mathrm{ref}$ | [p.u.] | Reactive power reference                      | Signal port `qref`; system base
$F^\mathrm{ref}$ | [-]    | Signed power factor reference                 | Signal port `pfref`

## Model Equations

Functions: [`clamp`](../../../../CommonMath.md#clamp).

```math
\begin{aligned}
  P_T &= k_\mathrm{base}(V_r I_r + V_i I_i) \\
  Q_T &= k_\mathrm{base}(V_i I_r - V_r I_i) \\
  P_A &= \sqrt{P_T^2 + \epsilon_S^2} \\
  S_A &= \sqrt{P_T^2 + Q_T^2 + \epsilon_S^2} \\
  d_T &= \dfrac{Q_T \sqrt{Q_T^2 + \epsilon_S^2}}{S_A(S_A + P_A)} \\
  d^\mathrm{ref} &= 2\sigma(F^\mathrm{ref}) - 1 - F^\mathrm{ref} \\
  e &= s_Q(k_\mathrm{base} Q^\mathrm{ref} - Q_T) + (1 - s_Q)(d^\mathrm{ref} - d_T)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_I + K_I e \\
  0 &= -\dot{V}_\mathrm{ss} + \dfrac{1}{T_\mathrm{out}}\left[\text{clamp}(x_I + K_P e;\, -V_S^{\max}, V_S^{\max}) - V_\mathrm{ss}\right]
\end{aligned}
```

#### Algebraic

None.

### External Equations

None.

## Initialization

### Initial Values

Symbol           | Units  | JSON     | Description                                   | Default
-----------------|--------|----------|-----------------------------------------------|--------
$V_\mathrm{ss}$  | [p.u.] | `output` | Limited supplementary signal                  |
$I_r$            | [p.u.] | `ir`     | Machine terminal current, real component      | 0.0
$I_i$            | [p.u.] | `ii`     | Machine terminal current, imaginary component | 0.0
$Q^\mathrm{ref}$ | [p.u.] | `qref`   | Reactive power reference                      | 0.0
$F^\mathrm{ref}$ | -      | `pfref`  | Signed power factor reference                 | 0.0

### Input Initialization

```math
\begin{aligned}
  V_r, V_i &\leftarrow \text{terminal bus voltage}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  x_I &\leftarrow 0
\end{aligned}
```

## Monitors

Monitor | Units  | Description                  | Note
--------|--------|------------------------------|----------------
`vss`   | [p.u.] | Limited supplementary signal | $V_\mathrm{ss}$
