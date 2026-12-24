# TGOV2

TGOV2 is a steam turbine-governor model with a droop governor, a limited
throttle, a reheater and an intercept valve for fast valving.

## Notes

- The intercept valve position is the input `ivalve`, 1 when unattached. The
  timed closing and reopening of PowerWorld (`Ta`, `Tb`, `Tc`) is not modeled.
- `K` is the shaft power fraction ahead of the reheater. PowerWorld describes
  it as the governor gain.

## Block Diagram

![TGOV2 governor block diagram](../../../../../docs/Figures/PhasorDynamics/TGOV2/diagram.png)

Figure 1: TGOV2 governor model. Figure courtesy of the
[PowerWorld TGOV2 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20TGOV2.htm).

## Model Parameters

Symbol            | Units  | JSON   | Description                      | Typical Value | Note
------------------|--------|--------|----------------------------------|---------------|-----
$S^\mathrm{base}$ | [MVA]  | `mva`  | Component power base             | 100.0         |
$R$               | [p.u.] | `R`    | Permanent droop                  | 0.05          |
$T_1$             | [s]    | `T1`   | Governor mechanism time constant | 0.3           |
$V^{\max}$        | [p.u.] | `Vmax` | Maximum throttle position        | 1.0           |
$V^{\min}$        | [p.u.] | `Vmin` | Minimum throttle position        | 0.0           |
$K$               | [p.u.] | `K`    | High-pressure power fraction     | 0.3           |
$T_3$             | [s]    | `T3`   | Reheater time constant           | 8.0           |
$D_\mathrm{t}$    | [p.u.] | `Dt`   | Turbine damping coefficient      | 0.0           |
$T_\mathrm{t}$    | [s]    | `Tt`   | Intercept valve time constant    | 0.1           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_1, T_3, T_\mathrm{t}\} \\
  S^\mathrm{base} &> 0 \\
  R &> 0 \\
  V^{\min} &\le V^{\max}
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

Name     | Port   | Init    | Description
---------|--------|---------|----------------------------------
`speed`  | Input  | Known   | Machine speed deviation
`ivalve` | Input  | Known   | Intercept valve position
`pref`   | Input  | Unknown | Speed-load reference
`paux`   | Input  | Known   | Auxiliary power input
`pmech`  | Output | Known   | Mechanical power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description       | Note
----------------|--------|-------------------|----------------------------------
$V$             | [p.u.] | Throttle position | State 1 in Fig. 1; component base
$P_\mathrm{RH}$ | [p.u.] | Reheat pressure   | State 2 in Fig. 1; component base
$P_\mathrm{IV}$ | [p.u.] | Reheat power      | State 3 in Fig. 1; component base

#### Algebraic

Symbol         | Units  | Description      | Note
---------------|--------|------------------|---------------------------------------
$P_\mathrm{m}$ | [p.u.] | Mechanical power | System base; published through `pmech`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description              | Note
-----------------|--------|--------------------------|-------------------------------------------
$\omega$         | [p.u.] | Machine speed deviation  | Signal port `speed`
$v$              | [p.u.] | Intercept valve position | Signal port `ivalve`; 1 = open, 0 = closed
$P^\mathrm{ref}$ | [p.u.] | Speed-load reference     | Signal port `pref`; system base
$P^\mathrm{aux}$ | [p.u.] | Auxiliary power input    | Signal port `paux`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup).

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V} + \text{antiwindup}\left(V, \dfrac{1}{T_1}\left[\dfrac{k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - \omega}{R} - V\right];\, V^{\min}, V^{\max}\right) \\
  0 &= -\dot{P}_\mathrm{RH} + \dfrac{1}{T_3}\left[(1 - K)V - P_\mathrm{RH}\right] \\
  0 &= -\dot{P}_\mathrm{IV} + \dfrac{1}{T_\mathrm{t}}(v P_\mathrm{RH} - P_\mathrm{IV})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{base} P_\mathrm{m} + K V + P_\mathrm{IV} - D_\mathrm{t}\omega
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  P_\mathrm{m} &\leftarrow \text{mechanical power} \\
  \omega &\leftarrow \text{machine speed deviation or 0} \\
  v &\leftarrow \text{intercept valve position or 1.0} \\
  P^\mathrm{aux} &\leftarrow \text{auxiliary power input or 0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  s_v &\leftarrow K + v(1 - K) \\
  V &\leftarrow \dfrac{1}{s_v}\left[k_\mathrm{base}P_\mathrm{m} + D_\mathrm{t}\omega\right] \\
  P_\mathrm{RH} &\leftarrow (1 - K)V \\
  P_\mathrm{IV} &\leftarrow v P_\mathrm{RH}
\end{aligned}
```

Initialization rejects $s_v \le 0$ and $V$ outside $[V^{\min}, V^{\max}]$.

### Output Initialization

```math
\begin{aligned}
  P^\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}\left[R V + \omega\right] - P^\mathrm{aux}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor  | Units  | Description             | Note
---------|--------|-------------------------|---------------------------------
`pmech`  | [p.u.] | Mechanical power output | $P_\mathrm{m}$ (system base)
`valve`  | [p.u.] | Throttle position       | $V$ (component base)
`reheat` | [p.u.] | Reheat pressure         | $P_\mathrm{RH}$ (component base)
