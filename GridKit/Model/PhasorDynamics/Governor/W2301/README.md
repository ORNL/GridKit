# W2301

W2301 is the Woodward 2301 governor with proportional-integral speed control, a
droop on measured electrical power, a limited valve servo, and a lead-lag
turbine.

## Notes

- PowerWorld reads `Gain` and `Velamx` without using them. Both are active
  here; `Gain` of 1 and a large `Velamx` reproduce PowerWorld.
- The speed lead $1 + 2 s \beta$ carries a lag of $\epsilon_T$.

## Block Diagram

![W2301 governor block diagram](../../../../../docs/Figures/PhasorDynamics/W2301/diagram.png)

Figure 1: W2301 governor model. Figure courtesy of the
[PowerWorld W2301 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20W2301.htm).

## Model Parameters

Symbol                 | Units    | JSON     | Description                    | Typical Value | Note
-----------------------|----------|----------|--------------------------------|---------------|---------
$T^\mathrm{rate}$      | [MW]     | `Trate`  | Turbine-rating power base      | 100.0         | Required
$T_p$                  | [s]      | `Tp`     | Power transducer time constant | 0.05          |
$\alpha$               | [-]      | `Alpha`  | Gain setting                   | 0.5           |
$\beta$                | [s]      | `Beta`   | Reset setting                  | 0.5           |
$\rho$                 | [s]      | `Rho`    | Compensation setting           | 0.1           |
$\gamma$               | [p.u.]   | `Gamma`  | Droop setting                  | 0.05          |
$K_\mathrm{turb}$      | [p.u.]   | `Gain`   | Turbine gain                   | 1.0           |
$T_V$                  | [s]      | `TV`     | Valve actuator time constant   | 0.1           |
$V_\mathrm{el}^{\max}$ | [p.u./s] | `Velamx` | Maximum valve velocity         | 1.0           |
$G^{\max}$             | [p.u.]   | `Gmax`   | Maximum valve opening          | 1.0           |
$G^{\min}$             | [p.u.]   | `Gmin`   | Minimum valve opening          | 0.0           |
$G_\mathrm{nl}$        | [p.u.]   | `Gnl`    | Valve opening at no load       | 0.0           |
$T_\mathrm{turb}$      | [s]      | `Tturb`  | Turbine time constant          | 0.5           |
$D$                    | [p.u.]   | `D`      | Turbine damping coefficient    | 0.0           |
$K_\mathrm{t}$         | [-]      | `Kt`     | Turbine lead-lag ratio         | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_p, T_V, T_\mathrm{turb}\} \\
  T^\mathrm{rate} &> 0 \\
  \rho &\ge 0 \\
  \alpha &< 1.05 \\
  \beta &> 0 \\
  \gamma &> 0 \\
  K_\mathrm{turb} &> 0 \\
  V_\mathrm{el}^{\max} &> 0 \\
  G^{\min} &< G^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{T^\mathrm{rate}} \\
  K_\mathrm{I} &= \dfrac{1}{\beta(1.05 - \alpha)}
\end{aligned}
```

## Model Ports

Name    | Port   | Init    | Description
--------|--------|---------|-----------------------------------
`speed` | Input  | Known   | Machine speed deviation
`pelec` | Input  | Known   | Machine electrical power; required
`pref`  | Input  | Unknown | Active-power reference
`paux`  | Input  | Known   | Auxiliary power input
`pmech` | Output | Known   | Mechanical power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol            | Units  | Description               | Note
------------------|--------|---------------------------|----------------------------------
$P^\mathrm{meas}$ | [p.u.] | Filtered electrical power | State 1 in Fig. 1; component base
$x_\mathrm{I}$    | [p.u.] | Speed-control integrator  | State 2 in Fig. 1
$G$               | [p.u.] | Valve opening             | State 3 in Fig. 1
$x_\mathrm{T}$    | [p.u.] | Turbine lead-lag state    | State 4 in Fig. 1; component base
$x_\omega$        | [p.u.] | Speed lead state          | Not circled in Fig. 1

#### Algebraic

Symbol         | Units  | Description      | Note
---------------|--------|------------------|---------------------------------------
$P_\mathrm{m}$ | [p.u.] | Mechanical power | System base; published through `pmech`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description              | Note
-----------------|--------|--------------------------|---------------------------------
$\omega$         | [p.u.] | Machine speed deviation  | Signal port `speed`
$P_\mathrm{e}$   | [p.u.] | Machine electrical power | Signal port `pelec`; system base
$P^\mathrm{ref}$ | [p.u.] | Active-power reference   | Signal port `pref`; system base
$P^\mathrm{aux}$ | [p.u.] | Auxiliary power input    | Signal port `paux`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`leadlag`](../../../../CommonMath.md#lead-lag), [`slew`](../../../../CommonMath.md#slew).

```math
\begin{aligned}
  e_\omega &= \gamma\left[k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - P^\mathrm{meas}\right] - \text{leadlag}(\omega, x_\omega; 2\beta, \epsilon_T) \\
  G^\mathrm{cmd} &= x_\mathrm{I} + \dfrac{\rho}{2} K_\mathrm{I} e_\omega \\
  P_\mathrm{turb} &= K_\mathrm{turb}(G - G_\mathrm{nl})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{P}^\mathrm{meas} + \dfrac{1}{T_p}(k_\mathrm{base} P_\mathrm{e} - P^\mathrm{meas}) \\
  0 &= -\dot{x}_\mathrm{I} + K_\mathrm{I} e_\omega \\
  0 &= -\dot{G} + \text{antiwindup}\left(G, \text{slew}\left(\dfrac{1}{T_V}(G^\mathrm{cmd} - G);\, V_\mathrm{el}^{\max}\right);\, G^{\min}, G^{\max}\right) \\
  0 &= -\dot{x}_\mathrm{T} + \dfrac{1}{T_\mathrm{turb}}(P_\mathrm{turb} - x_\mathrm{T}) \\
  0 &= -\dot{x}_\omega + \dfrac{1}{\epsilon_T}(\omega - x_\omega)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{base} P_\mathrm{m} + \text{leadlag}(P_\mathrm{turb}, x_\mathrm{T}; K_\mathrm{t} T_\mathrm{turb}, T_\mathrm{turb}) - D\omega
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
  P_\mathrm{e} &\leftarrow \text{machine electrical power} \\
  P^\mathrm{aux} &\leftarrow \text{auxiliary power input or 0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  x_\mathrm{T} &\leftarrow k_\mathrm{base} P_\mathrm{m} + D\omega \\
  G &\leftarrow \dfrac{x_\mathrm{T}}{K_\mathrm{turb}} + G_\mathrm{nl} \\
  x_\mathrm{I} &\leftarrow G \\
  x_\omega &\leftarrow \omega \\
  P^\mathrm{meas} &\leftarrow k_\mathrm{base} P_\mathrm{e}
\end{aligned}
```

Initialization rejects $G$ outside $[G^{\min}, G^{\max}]$.

### Output Initialization

```math
\begin{aligned}
  P^\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}\left[P^\mathrm{meas} + \dfrac{\omega}{\gamma}\right] - P^\mathrm{aux}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor | Units  | Description               | Note
--------|--------|---------------------------|-----------------------------------
`pmech` | [p.u.] | Mechanical power output   | $P_\mathrm{m}$ (system base)
`gate`  | [p.u.] | Valve opening             | $G$
`pmeas` | [p.u.] | Filtered electrical power | $P^\mathrm{meas}$ (component base)
