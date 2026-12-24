# EXTL

EXTL restores the active and reactive power of a voltage-dependent load to
their initial values through limited multipliers.

## Notes

- The underlying load is a constant impedance.

## Block Diagram

![EXTL load block diagram](../../../../../docs/Figures/PhasorDynamics/EXTL/diagram.png)

Figure 1: EXTL load model. Figure courtesy of the
[PowerWorld EXTL model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Load%20Characteristic%20EXTL.htm).

## Model Parameters

Symbol       | Units  | JSON     | Description                       | Typical Value | Note
-------------|--------|----------|-----------------------------------|---------------|-----
$K_P$        | [1/s]  | `Kp`     | Active-power restoration gain     | 0.1           |
$m_P^{\max}$ | [p.u.] | `Pmltmx` | Maximum active-power multiplier   | 1.5           |
$m_P^{\min}$ | [p.u.] | `Pmltmn` | Minimum active-power multiplier   | 0.5           |
$K_Q$        | [1/s]  | `Kq`     | Reactive-power restoration gain   | 0.1           |
$m_Q^{\max}$ | [p.u.] | `Qmltmx` | Maximum reactive-power multiplier | 1.5           |
$m_Q^{\min}$ | [p.u.] | `Qmltmn` | Minimum reactive-power multiplier | 0.5           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  K_P, K_Q &\ge 0 \\
  m_P^{\min} &< 1 < m_P^{\max} \\
  m_Q^{\min} &< 1 < m_Q^{\max}
\end{aligned}
```

### Model Derived Parameters

None.

## Model Ports

Name  | Port | Init  | Description
------|------|-------|---------------------
`bus` | Bus  | Known | Terminal bus voltage

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description               | Note
-------|--------|---------------------------|------------------
$m_P$  | [p.u.] | Active-power multiplier   | State 1 in Fig. 1
$m_Q$  | [p.u.] | Reactive-power multiplier | State 2 in Fig. 1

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
-------|--------|---------------------------------------|----------
$V_r$  | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$  | [p.u.] | Terminal voltage, imaginary component | Bus input

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup).

```math
\begin{aligned}
  v^2 &= \dfrac{V_r^2 + V_i^2}{V_\mathrm{init}^2}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{m}_P + \text{antiwindup}\left(m_P,\, K_P(1 - v^2 m_P);\, m_P^{\min}, m_P^{\max}\right) \\
  0 &= -\dot{m}_Q + \text{antiwindup}\left(m_Q,\, K_Q(1 - v^2 m_Q);\, m_Q^{\min}, m_Q^{\max}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -I_r - (G m_P V_r + B m_Q V_i) \\
  0 &= -I_i - (G m_P V_i - B m_Q V_r)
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
  V_\mathrm{init} &\leftarrow E_C \\
  G &\leftarrow -\dfrac{V_r I_r + V_i I_i}{E_C^2} \\
  B &\leftarrow -\dfrac{V_i I_r - V_r I_i}{E_C^2} \\
  m_P &\leftarrow 1 \\
  m_Q &\leftarrow 1
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|--------------------
`pmult` | [p.u.] | Active-power multiplier               | $m_P$
`qmult` | [p.u.] | Reactive-power multiplier             | $m_Q$
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | System base
`q`     | [p.u.] | Reactive power into the bus           | System base
