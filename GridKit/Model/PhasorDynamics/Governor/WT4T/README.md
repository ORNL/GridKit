# WT4T

WT4T is the simplified model of a type 4 wind turbine. It sets the active-power
order from the reference and a limited proportional-integral regulator of the
electrical power.

## Notes

- $P_\mathrm{ref}$ enters the first sum of Fig. 1 with a negative sign, which
  the figure does not show; with a positive sign the regulator has no
  equilibrium.
- The rate feedback acts on the regulator output, as in WT4E1. Fig. 1 takes it
  behind the second sum, which gives positive feedback.
- A positive `paux` lowers the power order, as drawn.
- `pord` is set by the electrical controller, which must initialize first.
- The rating `MWCap` is not inherited from the converter.

## Block Diagram

![WT4T power-control block diagram](../../../../../docs/Figures/PhasorDynamics/WT4T/diagram.png)

Figure 1: WT4T power-control model. Figure courtesy of the
[PowerWorld WT4T model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20WT4T.htm).

## Model Parameters

Symbol            | Units    | JSON    | Description                           | Typical Value | Note
------------------|----------|---------|---------------------------------------|---------------|---------------
$S^\mathrm{base}$ | [MW]     | `MWCap` | Component power base                  | 100.0         | Turbine rating
$T_\mathrm{pw}$   | [s]      | `Tpw`   | Electrical-power filter time constant | 0.05          |
$K_\mathrm{pp}$   | [p.u.]   | `Kpp`   | Proportional gain                     | 0.08          |
$K_\mathrm{ip}$   | [p.u./s] | `Kip`   | Integral gain                         | 0.1           |
$T_f$             | [s]      | `Tf`    | Washout time constant                 | 0.1           |
$K_f$             | [s]      | `Kf`    | Washout gain                          | 0.0           |
$\Delta P^{\max}$ | [p.u.]   | `dPmx`  | Maximum regulator output              | 0.1           |
$\Delta P^{\min}$ | [p.u.]   | `dPmn`  | Minimum regulator output              | -0.1          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{pw}, T_f\} \\
  S^\mathrm{base} &> 0 \\
  K_\mathrm{pp}, K_\mathrm{ip}, K_f &\ge 0 \\
  \Delta P^{\min} &< \Delta P^{\max}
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

Name    | Port   | Init    | Description
--------|--------|---------|------------------------------------
`pelec` | Input  | Known   | Electrical power; required
`pref`  | Input  | Unknown | Active-power reference
`paux`  | Input  | Known   | Auxiliary power input
`pord`  | Output | Known   | Active-power order output; required

## Model Variables

### Internal Variables

#### Differential

Symbol         | Units  | Description               | Note
---------------|--------|---------------------------|----------------------------------
$P_\mathrm{f}$ | [p.u.] | Filtered electrical power | State 1 in Fig. 1; component base
$x_I$          | [p.u.] | Regulator integrator      | State 2 in Fig. 1; component base
$x_f$          | [p.u.] | Washout state             | State 3 in Fig. 1; component base

#### Algebraic

Symbol           | Units  | Description        | Note
-----------------|--------|--------------------|--------------------------------------
$\Delta P$       | [p.u.] | Regulator output   | Component base
$P_\mathrm{ord}$ | [p.u.] | Active-power order | System base; published through `pord`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description            | Note
-----------------|--------|------------------------|---------------------------------
$P_\mathrm{e}$   | [p.u.] | Electrical power       | Signal port `pelec`; system base
$P_\mathrm{ref}$ | [p.u.] | Active-power reference | Signal port `pref`; system base
$P_\mathrm{aux}$ | [p.u.] | Auxiliary power input  | Signal port `paux`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp).

```math
\begin{aligned}
  e_P &= P_\mathrm{f} - k_\mathrm{base}(P_\mathrm{ref} - P_\mathrm{aux}) - \dfrac{K_f}{T_f}(\Delta P - x_f) \\
  u &= K_\mathrm{pp}e_P + x_I
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{P}_\mathrm{f} + \dfrac{1}{T_\mathrm{pw}}(k_\mathrm{base}P_\mathrm{e} - P_\mathrm{f}) \\
  0 &= -\dot{x}_I + K_\mathrm{ip}\,\text{antiwindup}(u, e_P;\, \Delta P^{\min}, \Delta P^{\max}) \\
  0 &= -\dot{x}_f + \dfrac{1}{T_f}(\Delta P - x_f)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -\Delta P + \text{clamp}(u;\, \Delta P^{\min}, \Delta P^{\max}) \\
  0 &= -k_\mathrm{base} P_\mathrm{ord} + k_\mathrm{base}P_\mathrm{ref} - \Delta P
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  P_\mathrm{ord} &\leftarrow \text{active-power order} \\
  P_\mathrm{e} &\leftarrow \text{electrical power} \\
  P_\mathrm{aux} &\leftarrow \text{auxiliary power input or 0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  P_\mathrm{f} &\leftarrow k_\mathrm{base}P_\mathrm{e} \\
  P_r &\leftarrow P_\mathrm{f} + k_\mathrm{base}P_\mathrm{aux} \\
  \Delta P &\leftarrow P_r - k_\mathrm{base}P_\mathrm{ord} \\
  x_I &\leftarrow \text{clamp}^{-1}(\Delta P;\, \Delta P^{\min}, \Delta P^{\max}) \\
  x_f &\leftarrow \Delta P
\end{aligned}
```

Initialization rejects $\Delta P$ outside $(\Delta P^{\min}, \Delta P^{\max})$.

### Output Initialization

```math
\begin{aligned}
  P_\mathrm{ref} &\leftarrow \dfrac{P_r}{k_\mathrm{base}}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor | Units  | Description        | Note
--------|--------|--------------------|-------------------------------
`pord`  | [p.u.] | Active-power order | $P_\mathrm{ord}$ (system base)
`dp`    | [p.u.] | Regulator output   | $\Delta P$ (component base)
