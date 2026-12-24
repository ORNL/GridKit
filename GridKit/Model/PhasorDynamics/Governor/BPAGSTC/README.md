# BPAGSTC

BPAGSTC is the BPA type S steam governor with a rate- and position-limited
valve and a tandem-compound double-reheat type C turbine.

## Notes

- `pref` is $P_0$ in Fig. 1. `mva` is the base of the per-unit limits.
- PowerWorld lists no parameter names for this model. The names follow the
  labels of Fig. 1.

## Block Diagram

![BPAGSTC governor block diagram](../../../../../docs/Figures/PhasorDynamics/BPAGSTC/diagram.png)

Figure 1: BPAGSTC governor model. Figure courtesy of the
[PowerWorld BPAGSTC model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20BPA%20GSTC.htm).

## Model Parameters

Symbol                  | Units    | JSON    | Description                          | Typical Value | Note
------------------------|----------|---------|--------------------------------------|---------------|--------------------
$S^\mathrm{base}$       | [MVA]    | `mva`   | Component power base                 | 100.0         |
$K_1$                   | [p.u.]   | `K1`    | Governor gain                        | 20.0          | Reciprocal of droop
$T_1$                   | [s]      | `T1`    | Governor lag time constant           | 0.2           |
$T_2$                   | [s]      | `T2`    | Governor lead time constant          | 0.0           |
$T_3$                   | [s]      | `T3`    | Servo time constant                  | 0.1           |
$\dot{P}^\mathrm{up}$   | [p.u./s] | `Pup`   | Maximum valve opening rate           | 0.1           |
$\dot{P}^\mathrm{down}$ | [p.u./s] | `Pdown` | Maximum valve closing rate           | -0.2          | Negative
$P^{\max}$              | [p.u.]   | `Pmax`  | Maximum valve power                  | 1.0           |
$P^{\min}$              | [p.u.]   | `Pmin`  | Minimum valve power                  | 0.0           |
$T_\mathrm{CH}$         | [s]      | `Tch`   | Steam chest time constant            | 0.3           |
$F_\mathrm{VHP}$        | [p.u.]   | `Fvhp`  | Very-high-pressure power fraction    | 0.22          |
$T_\mathrm{RH1}$        | [s]      | `Trh1`  | First reheater time constant         | 8.0           |
$F_\mathrm{HP}$         | [p.u.]   | `Fhp`   | High-pressure power fraction         | 0.22          |
$T_\mathrm{RH2}$        | [s]      | `Trh2`  | Second reheater time constant        | 8.0           |
$F_\mathrm{IP}$         | [p.u.]   | `Fip`   | Intermediate-pressure power fraction | 0.3           |
$T_\mathrm{CO}$         | [s]      | `Tco`   | Crossover time constant              | 0.4           |
$F_\mathrm{LP}$         | [p.u.]   | `Flp`   | Low-pressure power fraction          | 0.26          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_1, T_3, T_\mathrm{CH}, T_\mathrm{RH1}, T_\mathrm{RH2}, T_\mathrm{CO}\} \\
  S^\mathrm{base} &> 0 \\
  K_1, T_2 &\ge 0 \\
  \dot{P}^\mathrm{down} &< 0 < \dot{P}^\mathrm{up} \\
  P^{\min} &\le P^{\max} \\
  F_\Sigma &> 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  F_\Sigma &= F_\mathrm{VHP} + F_\mathrm{HP} + F_\mathrm{IP} + F_\mathrm{LP}
\end{aligned}
```

## Model Ports

Name    | Port   | Init    | Description
--------|--------|---------|----------------------------------
`speed` | Input  | Known   | Machine speed deviation
`pref`  | Input  | Unknown | Active-power reference
`paux`  | Input  | Known   | Auxiliary power input
`pmech` | Output | Known   | Mechanical power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description             | Note
----------------|--------|-------------------------|----------------------------------
$P_\mathrm{GV}$ | [p.u.] | Valve power             | State 1 in Fig. 1; component base
$x_\mathrm{LL}$ | [p.u.] | Governor lead-lag state | State 2 in Fig. 1; component base
$y_3$           | [p.u.] | Steam chest power       | State 3 in Fig. 1; component base
$y_4$           | [p.u.] | First reheater power    | State 4 in Fig. 1; component base
$y_5$           | [p.u.] | Second reheater power   | State 5 in Fig. 1; component base
$y_6$           | [p.u.] | Crossover power         | State 6 in Fig. 1; component base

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
$P^\mathrm{ref}$ | [p.u.] | Active-power reference  | Signal port `pref`; system base
$P^\mathrm{aux}$ | [p.u.] | Auxiliary power input   | Signal port `paux`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag).

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{P}_\mathrm{GV} + \text{antiwindup}\left(P_\mathrm{GV}, \text{clamp}\left(\dfrac{1}{T_3}\left[k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - \text{leadlag}(K_1\omega, x_\mathrm{LL}; T_2, T_1) - P_\mathrm{GV}\right];\, \dot{P}^\mathrm{down}, \dot{P}^\mathrm{up}\right);\, P^{\min}, P^{\max}\right) \\
  0 &= -\dot{x}_\mathrm{LL} + \dfrac{1}{T_1}(K_1\omega - x_\mathrm{LL}) \\
  0 &= -\dot{y}_3 + \dfrac{1}{T_\mathrm{CH}}(P_\mathrm{GV} - y_3) \\
  0 &= -\dot{y}_4 + \dfrac{1}{T_\mathrm{RH1}}(y_3 - y_4) \\
  0 &= -\dot{y}_5 + \dfrac{1}{T_\mathrm{RH2}}(y_4 - y_5) \\
  0 &= -\dot{y}_6 + \dfrac{1}{T_\mathrm{CO}}(y_5 - y_6)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{base} P_\mathrm{m} + F_\mathrm{VHP} y_3 + F_\mathrm{HP} y_4 + F_\mathrm{IP} y_5 + F_\mathrm{LP} y_6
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
  P^\mathrm{aux} &\leftarrow \text{auxiliary power input or 0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  P_\mathrm{GV} &\leftarrow \dfrac{k_\mathrm{base}}{F_\Sigma}P_\mathrm{m} \\
  y_3 &\leftarrow P_\mathrm{GV} \\
  y_4 &\leftarrow P_\mathrm{GV} \\
  y_5 &\leftarrow P_\mathrm{GV} \\
  y_6 &\leftarrow P_\mathrm{GV} \\
  x_\mathrm{LL} &\leftarrow K_1\omega
\end{aligned}
```

Initialization rejects $P_\mathrm{GV}$ outside $[P^{\min}, P^{\max}]$.

### Output Initialization

```math
\begin{aligned}
  P^\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}\left[P_\mathrm{GV} + x_\mathrm{LL} + T_3\,\text{clamp}^{-1}(0;\, \dot{P}^\mathrm{down}, \dot{P}^\mathrm{up})\right] - P^\mathrm{aux}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor | Units  | Description             | Note
--------|--------|-------------------------|---------------------------------
`pmech` | [p.u.] | Mechanical power output | $P_\mathrm{m}$ (system base)
`valve` | [p.u.] | Valve power             | $P_\mathrm{GV}$ (component base)
