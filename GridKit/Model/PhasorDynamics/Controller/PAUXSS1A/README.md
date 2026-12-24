# PAUXSS1A

PAUXSS1A is a single-input stabilizer that acts on the auxiliary power input of
a governor or an electrical controller. It has a washout, a second-order
filter, two lead-lag stages, and an output limit.

## Notes

- The input codes of `Ics` select the signal `freq`, `pelec` or `pbranch`. Both
  powers are taken on the component base.
- The output drives a `paux` input. A negative $K_S$ supports frequency when
  `freq` is selected.
- With $A_2 = 0$ the filter is a first-order lag with time constant $A_1$, at
  least 1 ms.

## Block Diagram

![PAUXSS1A auxiliary power controller block diagram](../../../../../docs/Figures/PhasorDynamics/PAUXSS1A/diagram.png)

Figure 1: PAUXSS1A auxiliary power controller model. Figure courtesy of the
[PowerWorld PAUXSS1A model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Paux%20Controller%20PAUXSS1A.htm).

## Model Parameters

Symbol            | Units     | JSON      | Description                  | Typical Value | Note
------------------|-----------|-----------|------------------------------|---------------|----------------------------------------------------------
$S^\mathrm{rate}$ | [MVA]     | `mva`     | Power base                   | 100.0         | Generator rating
$D_\mathrm{flow}$ | [integer] | `FlowDir` | Direction of the branch flow | 1             | Nonnegative: into the branch, negative: out of the branch
$I_\mathrm{cs}$   | [integer] | `Ics`     | Input signal code            | 1             | 1: frequency, 2: electrical power, 3: branch power
$A_1$             | [s]       | `A1`      | First filter coefficient     | 0.0           |
$A_2$             | [s^2]     | `A2`      | Second filter coefficient    | 0.0           |
$T_1$             | [s]       | `T1`      | First lead time constant     | 0.0           |
$T_2$             | [s]       | `T2`      | First lag time constant      | 0.02          |
$T_3$             | [s]       | `T3`      | Second lead time constant    | 0.0           |
$T_4$             | [s]       | `T4`      | Second lag time constant     | 0.02          |
$T_5$             | [s]       | `T5`      | Washout time constant        | 10.0          |
$T_6$             | [s]       | `T6`      | Transducer time constant     | 0.02          |
$K_S$             | [p.u.]    | `Ks`      | Stabilizer gain              | -10.0         |
$L_S^{\max}$      | [p.u.]    | `Lsmax`   | Maximum output               | 0.05          |
$L_S^{\min}$      | [p.u.]    | `Lsmin`   | Minimum output               | -0.05         |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_2, T_4, T_5, T_6\} \\
  S^\mathrm{rate} &> 0 \\
  A_1, A_2, T_1, T_3 &\ge 0 \\
  I_\mathrm{cs} &\in \{1, 2, 3\} \\
  L_S^{\min} &\le 0 \le L_S^{\max}, \quad L_S^{\min} < L_S^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{rate}} \\
  s_k &= \begin{cases} 1 & I_\mathrm{cs} = k \\
  0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2, 3\} \\
  s_\mathrm{flow} &= \begin{cases} s_3 & D_\mathrm{flow} \ge 0 \\
  -s_3 & D_\mathrm{flow} < 0 \end{cases} \\
  s_A &= \begin{cases} 1 & A_2 > 0 \\
  0 & A_2 = 0 \end{cases} \\
  G_1 &= \begin{cases} 0 & A_2 > 0 \\
  \dfrac{1}{\max(A_1, \epsilon_T)} & A_2 = 0 \end{cases} \\
  G_2 &= \begin{cases} \dfrac{1}{A_2} & A_2 > 0 \\
  0 & A_2 = 0 \end{cases}
\end{aligned}
```

## Model Ports

Name      | Port   | Init  | Description
----------|--------|-------|---------------------------------
`freq`    | Input  | Known | Bus frequency, absolute per unit
`pelec`   | Input  | Known | Generator electrical power
`pbranch` | Input  | Known | Branch active power
`paux`    | Output | Known | Auxiliary power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units    | Description           | Note
----------------|----------|-----------------------|--------------------------
$x_6$           | [p.u.]   | Transducer state      | Selected signal
$x_5$           | [p.u.]   | Washout state         |
$x_\mathrm{N1}$ | [p.u.]   | First filter state    | Filter output
$x_\mathrm{N2}$ | [p.u./s] | Second filter state   | Rate of the filter output
$x_2$           | [p.u.]   | First lead-lag state  |
$x_4$           | [p.u.]   | Second lead-lag state |

#### Algebraic

Symbol           | Units  | Description     | Note
-----------------|--------|-----------------|--------------------------------------
$P^\mathrm{aux}$ | [p.u.] | Auxiliary power | System base; published through `paux`

### External Variables

#### Differential

None.

#### Algebraic

Symbol              | Units  | Description                      | Note
--------------------|--------|----------------------------------|-----------------------------------
$f$                 | [p.u.] | Bus frequency, absolute per unit | Signal port `freq`
$P_\mathrm{e}$      | [p.u.] | Generator electrical power       | Signal port `pelec`; system base
$P_\mathrm{branch}$ | [p.u.] | Branch active power              | Signal port `pbranch`; system base

## Model Equations

Functions: [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  u &= s_1 f + s_2 k_\mathrm{base}P_\mathrm{e} + s_\mathrm{flow} k_\mathrm{base}P_\mathrm{branch} \\
  v_\mathrm{W} &= K_S(x_6 - x_5) \\
  v_1 &= \text{leadlag}(x_\mathrm{N1}, x_2; T_1, T_2) \\
  v_2 &= \text{leadlag}(v_1, x_4; T_3, T_4)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_6 + \dfrac{1}{T_6}(u - x_6) \\
  0 &= -\dot{x}_5 + \dfrac{1}{T_5}(x_6 - x_5) \\
  0 &= -\dot{x}_\mathrm{N1} + s_A x_\mathrm{N2} + G_1(v_\mathrm{W} - x_\mathrm{N1}) \\
  0 &= -\dot{x}_\mathrm{N2} + G_2(v_\mathrm{W} - x_\mathrm{N1} - A_1 x_\mathrm{N2}) - (1 - s_A)x_\mathrm{N2} \\
  0 &= -\dot{x}_2 + \dfrac{1}{T_2}(x_\mathrm{N1} - x_2) \\
  0 &= -\dot{x}_4 + \dfrac{1}{T_4}(v_1 - x_4)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{base} P^\mathrm{aux} + \text{clamp}(v_2;\, L_S^{\min}, L_S^{\max})
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol              | Units  | JSON      | Description                      | Default
--------------------|--------|-----------|----------------------------------|--------
$P^\mathrm{aux}$    | [p.u.] | `paux`    | Auxiliary power output           |
$f$                 | [p.u.] | `freq`    | Bus frequency, absolute per unit | 1.0
$P_\mathrm{e}$      | [p.u.] | `pelec`   | Generator electrical power       | 0.0
$P_\mathrm{branch}$ | [p.u.] | `pbranch` | Branch active power              | 0.0

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  u &\leftarrow s_1 f + s_2 k_\mathrm{base}P_\mathrm{e} + s_\mathrm{flow} k_\mathrm{base}P_\mathrm{branch} \\
  x_6 &\leftarrow u \\
  x_5 &\leftarrow x_6 \\
  x_\mathrm{N1} &\leftarrow 0 \\
  x_2 &\leftarrow 0 \\
  v_1 &\leftarrow 0 \\
  x_4 &\leftarrow 0 \\
  x_\mathrm{N2} &\leftarrow 0
\end{aligned}
```

## Monitors

Monitor | Units  | Description            | Note
--------|--------|------------------------|-------------------------------
`paux`  | [p.u.] | Auxiliary power output | $P^\mathrm{aux}$ (system base)
