# TGOV1D

TGOV1D is the TGOV1 steam turbine-governor model with a speed deadband. A droop
acts on a limited valve lag and a turbine lead-lag.

## Notes

- With `dbH` and `dbL` at zero the model equals TGOV1.
- The smooth deadband is evaluated on the system frequency base
  $f^\mathrm{sys}$. It also acts on the turbine damping `Dt`, as in Fig. 1.
- `Pvmax` and `Pvmin` are the PowerWorld parameters `Vmax` and `Vmin`, named as
  in TGOV1.
- The input `Paux` of Fig. 1 is not a port, as in TGOV1.

## Block Diagram

![TGOV1D governor block diagram](../../../../../docs/Figures/PhasorDynamics/TGOV1D/diagram.png)

Figure 1: TGOV1D governor model. Figure courtesy of the
[PowerWorld TGOV1D model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20TGOV1%20and%20TGOV1D.htm).

## Model Parameters

Symbol                | Units  | JSON    | Description                     | Typical Value | Note
----------------------|--------|---------|---------------------------------|---------------|-----
$T^\mathrm{rate}$     | [MW]   | `Trate` | Turbine-rating power base       | 100.0         |
$R$                   | [p.u.] | `R`     | Permanent droop                 | 0.05          |
$T_1$                 | [s]    | `T1`    | Steam-bowl time constant        | 0.5           |
$T_2$                 | [s]    | `T2`    | Turbine numerator time constant | 2.5           |
$T_3$                 | [s]    | `T3`    | Reheater time constant          | 7.5           |
$P_\mathrm{v}^{\max}$ | [p.u.] | `Pvmax` | Maximum valve position          | 1.0           |
$P_\mathrm{v}^{\min}$ | [p.u.] | `Pvmin` | Minimum valve position          | 0.0           |
$D_\mathrm{t}$        | [p.u.] | `Dt`    | Turbine damping coefficient     | 0.0           |
$D_H$                 | [p.u.] | `dbH`   | Upper speed deadband            | 0.0           |
$D_L$                 | [p.u.] | `dbL`   | Lower speed deadband            | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_1, T_3\} \\
  T^\mathrm{rate} &> 0 \\
  R &\ne 0 \\
  P_\mathrm{v}^{\min} &\le P_\mathrm{v}^{\max} \\
  D_L &\le 0 \le D_H
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{T^\mathrm{rate}}
\end{aligned}
```

## Model Ports

Name    | Port   | Init    | Description
--------|--------|---------|----------------------------------
`speed` | Input  | Known   | Machine speed deviation
`pref`  | Input  | Unknown | Governor reference
`pmech` | Output | Known   | Mechanical power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol            | Units  | Description            | Note
------------------|--------|------------------------|----------------------------------
$x_\mathrm{turb}$ | [p.u.] | Turbine lead-lag state | State 1 in Fig. 1; component base
$P_\mathrm{v}$    | [p.u.] | Valve position         | State 2 in Fig. 1; component base

#### Algebraic

Symbol         | Units  | Description      | Note
---------------|--------|------------------|---------------------------------------
$P_\mathrm{m}$ | [p.u.] | Mechanical power | System base; published through `pmech`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description             | Note
-----------------|--------|-------------------------|--------------------------------
$\omega$         | [p.u.] | Machine speed deviation | Signal port `speed`
$P^\mathrm{ref}$ | [p.u.] | Governor reference      | Signal port `pref`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  \omega_\mathrm{db} &= \dfrac{1}{f^\mathrm{sys}}\text{deadband2}(f^\mathrm{sys}\omega;\, f^\mathrm{sys}D_L, f^\mathrm{sys}D_H)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_\mathrm{turb} + \dfrac{1}{T_3}(P_\mathrm{v} - x_\mathrm{turb}) \\
  0 &= -\dot{P}_\mathrm{v} + \dfrac{1}{T_1}\,\text{antiwindup}\left(P_\mathrm{v}, \dfrac{1}{R}(k_\mathrm{base}P^\mathrm{ref} - \omega_\mathrm{db}) - P_\mathrm{v};\, P_\mathrm{v}^{\min}, P_\mathrm{v}^{\max}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{base} P_\mathrm{m} + \text{leadlag}(P_\mathrm{v}, x_\mathrm{turb}; T_2, T_3) - D_\mathrm{t}\omega_\mathrm{db}
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  P_\mathrm{m} &\leftarrow \text{mechanical power} \\
  \omega &\leftarrow \text{machine speed deviation or 0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  \omega_\mathrm{db} &\leftarrow \dfrac{1}{f^\mathrm{sys}}\text{deadband2}(f^\mathrm{sys}\omega;\, f^\mathrm{sys}D_L, f^\mathrm{sys}D_H) \\
  P_\mathrm{v} &\leftarrow k_\mathrm{base}P_\mathrm{m} + D_\mathrm{t}\omega_\mathrm{db} \\
  x_\mathrm{turb} &\leftarrow P_\mathrm{v}
\end{aligned}
```

Initialization rejects $P_\mathrm{v}$ outside $[P_\mathrm{v}^{\min},
P_\mathrm{v}^{\max}]$.

### Output Initialization

```math
\begin{aligned}
  P^\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}(\omega_\mathrm{db} + R P_\mathrm{v})
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor   | Units  | Description             | Note
----------|--------|-------------------------|-----------------------------------
`pmech`   | [p.u.] | Mechanical power output | $P_\mathrm{m}$ (system base)
`valve`   | [p.u.] | Valve position          | $P_\mathrm{v}$ (component base)
`turbine` | [p.u.] | Turbine lead-lag state  | $x_\mathrm{turb}$ (component base)
