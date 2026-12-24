# DLIGHT

DLIGHT is a discharge lighting load model with exponential voltage dependence
that extinguishes between a breakpoint and an extinction voltage.

## Notes

- Source: [PowerWorld DLIGHT model
  reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Load%20Characteristic%20DLIGHT.htm).
- The load restores as soon as the voltage recovers above $V_\mathrm{ext}$.
- The fraction of lit lamps follows the voltage through a 1 ms lag.

## Model Parameters

Symbol           | Units  | JSON     | Description                     | Typical Value | Note
-----------------|--------|----------|---------------------------------|---------------|-----
$n_P$            | [-]    | `Pcoeff` | Active-power voltage exponent   | 1.0           |
$n_Q$            | [-]    | `Qcoeff` | Reactive-power voltage exponent | 4.5           |
$V_\mathrm{brk}$ | [p.u.] | `Vbreak` | Breakpoint voltage              | 0.75          |
$V_\mathrm{ext}$ | [p.u.] | `Vext`   | Extinction voltage              | 0.65          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  n_P, n_Q &\ge 0 \\
  0 \le V_\mathrm{ext} &< V_\mathrm{brk}
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
  T_\lambda &= 10^{-3}
\end{aligned}
```

## Model Ports

Name  | Port | Init  | Description
------|------|-------|---------------------
`bus` | Bus  | Known | Terminal bus voltage

## Model Variables

### Internal Variables

#### Differential

Symbol    | Units | Description           | Note
----------|-------|-----------------------|-----
$\lambda$ | [-]   | Fraction of lit lamps |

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

Functions: [`linseg`](../../../../CommonMath.md#linear-segment).

```math
\begin{aligned}
  V^2 &= V_r^2 + V_i^2 \\
  P &= P_\mathrm{load}\,\lambda V^{n_P} \\
  Q &= Q_\mathrm{load}\,\lambda V^{n_Q}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{\lambda} + \dfrac{1}{T_\lambda}\left[\text{linseg}(V;\, V_\mathrm{ext}, V_\mathrm{brk}, 1) - \lambda\right]
\end{aligned}
```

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
  V^2 &\leftarrow V_r^2 + V_i^2 \\
  \lambda &\leftarrow \text{linseg}(V;\, V_\mathrm{ext}, V_\mathrm{brk}, 1) \\
  P_\mathrm{load} &\leftarrow -\dfrac{V_r I_r + V_i I_i}{\lambda V^{n_P}} \\
  Q_\mathrm{load} &\leftarrow -\dfrac{V_i I_r - V_r I_i}{\lambda V^{n_Q}}
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|--------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | System base
`q`     | [p.u.] | Reactive power into the bus           | System base
