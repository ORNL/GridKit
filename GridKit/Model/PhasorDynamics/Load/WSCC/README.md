# WSCC

WSCC is a static load model with constant-impedance, constant-current, and
constant-power terms and a linear frequency term for each of active and
reactive power.

## Notes

- Source: [PowerWorld WSCC model
  reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Load%20Characteristic%20WSCC.htm).
- The frequency term scales the whole load when $p_4 = q_4 = 0$, and only the
  frequency-dependent fractions otherwise.
- The fractions refer to a voltage of 1 p.u. and need not sum to 1 because the
  initial operating point sets the scale.

## Model Parameters

Symbol      | Units  | JSON  | Description                                 | Typical Value | Note
------------|--------|-------|---------------------------------------------|---------------|-----
$p_1$       | [p.u.] | `p1`  | Constant-impedance active-power fraction    | 0.0           |
$q_1$       | [p.u.] | `q1`  | Constant-impedance reactive-power fraction  | 1.0           |
$p_2$       | [p.u.] | `p2`  | Constant-current active-power fraction      | 1.0           |
$q_2$       | [p.u.] | `q2`  | Constant-current reactive-power fraction    | 0.0           |
$p_3$       | [p.u.] | `p3`  | Constant-power active-power fraction        | 0.0           |
$q_3$       | [p.u.] | `q3`  | Constant-power reactive-power fraction      | 0.0           |
$p_4$       | [p.u.] | `p4`  | Frequency-dependent active-power fraction   | 0.0           |
$q_4$       | [p.u.] | `q4`  | Frequency-dependent reactive-power fraction | 0.0           |
$\lambda_P$ | [p.u.] | `lpd` | Active-power frequency index                | 0.0           |
$\lambda_Q$ | [p.u.] | `lqd` | Reactive-power frequency index              | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

None.

### Model Derived Parameters

```math
\begin{aligned}
  k_f &= \begin{cases}
      1 & p_4 = q_4 = 0 \\
      0 & \text{otherwise}
    \end{cases}
\end{aligned}
```

## Model Ports

Name   | Port  | Init  | Description
-------|-------|-------|---------------------------------
`bus`  | Bus   | Known | Terminal bus voltage
`freq` | Input | Known | Bus frequency, absolute per unit

## Model Variables

### Internal Variables

#### Differential

None.

#### Algebraic

Symbol | Units  | Description                           | Note
-------|--------|---------------------------------------|------------
$I_r$  | [p.u.] | Terminal current, real component      | System base
$I_i$  | [p.u.] | Terminal current, imaginary component | System base

### External Variables

#### Differential

None.

#### Algebraic

Symbol | Units  | Description                           | Note
-------|--------|---------------------------------------|-------------------
$V_r$  | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$  | [p.u.] | Terminal voltage, imaginary component | Bus input
$f$    | [p.u.] | Bus frequency, absolute per unit      | Signal port `freq`

## Model Equations

```math
\begin{aligned}
  V^2 &= V_r^2 + V_i^2 \\
  \Delta_P &= \lambda_P(f - 1) \\
  \Delta_Q &= \lambda_Q(f - 1) \\
  P &= P_\mathrm{load}\left[(p_1 V^2 + p_2 V + p_3)(1 + k_f\Delta_P) + p_4(1 + \Delta_P)\right] \\
  Q &= Q_\mathrm{load}\left[(q_1 V^2 + q_2 V + q_3)(1 + k_f\Delta_Q) + q_4(1 + \Delta_Q)\right]
\end{aligned}
```

### Internal Equations

#### Differential

None.

#### Algebraic

```math
\begin{aligned}
  0 &= -I_r - \dfrac{1}{V^2}(V_r P + V_i Q) \\
  0 &= -I_i - \dfrac{1}{V^2}(V_i P - V_r Q)
\end{aligned}
```

### External Equations

```math
\begin{aligned}
  \Delta I_r^\mathrm{bus} &+= I_r \\
  \Delta I_i^\mathrm{bus} &+= I_i
\end{aligned}
```

## Initialization

### Initial Values

Symbol | Units  | JSON         | Description                                                    | Default
-------|--------|--------------|----------------------------------------------------------------|--------
$I_r$  | [p.u.] | `ir`         | Initial real terminal current into the bus on system base      |
$I_i$  | [p.u.] | `ii`         | Initial imaginary terminal current into the bus on system base |
       | -      | `in_service` | Initial service status                                         | `true`
$f$    | [p.u.] | `freq`       | Bus frequency, absolute per unit                               | 1.0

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
  \Delta_P &\leftarrow \lambda_P(f - 1) \\
  \Delta_Q &\leftarrow \lambda_Q(f - 1) \\
  P_\mathrm{load} &\leftarrow -\dfrac{V_r I_r + V_i I_i}{(p_1 V^2 + p_2 V + p_3)(1 + k_f\Delta_P) + p_4(1 + \Delta_P)} \\
  Q_\mathrm{load} &\leftarrow -\dfrac{V_i I_r - V_r I_i}{(q_1 V^2 + q_2 V + q_3)(1 + k_f\Delta_Q) + q_4(1 + \Delta_Q)}
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|--------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | System base
`q`     | [p.u.] | Reactive power into the bus           | System base
