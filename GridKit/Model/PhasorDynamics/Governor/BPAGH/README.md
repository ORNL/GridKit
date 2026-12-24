# BPAGH

BPAGH is the BPA type H hydro-mechanical governor and turbine model with
permanent droop, dashpot droop, a rate-limited pilot valve, and a linear
penstock.

## Notes

- `pref` is $P_0$ and `K1` is $K_1'$ in Fig. 1. `mva` is the base of `Pmax`.
- PowerWorld lists no parameter names for this model. The names follow the
  labels of Fig. 1.
- The smooth antiwindup lets $v$ creep past its limits, so the gate servo takes
  it through a clamp.

## Block Diagram

![BPAGH governor block diagram](../../../../../docs/Figures/PhasorDynamics/BPAGH/diagram.png)

Figure 1: BPAGH governor model. Figure courtesy of the
[PowerWorld BPAGH model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20BPA%20GH.htm).

## Model Parameters

Symbol                  | Units    | JSON    | Description               | Typical Value | Note
------------------------|----------|---------|---------------------------|---------------|---------
$S^\mathrm{base}$       | [MVA]    | `mva`   | Component power base      | 100.0         |
$K_1$                   | [p.u.]   | `K1`    | Speed gain                | 1.0           |
$R$                     | [p.u.]   | `R`     | Permanent droop           | 0.05          |
$T_G$                   | [s]      | `Tg`    | Gate servo time constant  | 0.2           |
$T_P$                   | [s]      | `Tp`    | Pilot valve time constant | 0.04          |
$\dot{P}^\mathrm{up}$   | [p.u./s] | `Pup`   | Maximum gate opening rate | 0.1           |
$\dot{P}^\mathrm{down}$ | [p.u./s] | `Pdown` | Maximum gate closing rate | -0.1          | Negative
$P^{\max}$              | [p.u.]   | `Pmax`  | Maximum gate power        | 1.0           |
$D_d$                   | [p.u.]   | `Dd`    | Dashpot droop             | 0.3           |
$T_d$                   | [s]      | `Td`    | Dashpot time constant     | 5.0           |
$T_W$                   | [s]      | `Tw`    | Water starting time       | 1.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_G, T_P, T_d, T_W\} \\
  S^\mathrm{base} &> 0 \\
  R &> 0 \\
  \dot{P}^\mathrm{down} &< 0 < \dot{P}^\mathrm{up} \\
  P^{\max} &> 0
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

Name    | Port   | Init  | Description
--------|--------|-------|----------------------------------
`speed` | Input  | Known | Machine speed deviation
`pref`  | Input  | Known | Active-power reference
`paux`  | Input  | Known | Auxiliary power input
`pmech` | Output | Known | Mechanical power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol | Units    | Description    | Note
-------|----------|----------------|----------------------------------
$x_T$  | [p.u.]   | Penstock state | State 1 in Fig. 1; component base
$g$    | [p.u.]   | Gate power     | State 2 in Fig. 1; component base
$v$    | [p.u./s] | Gate velocity  | State 3 in Fig. 1
$x_d$  | [p.u.]   | Dashpot state  | State 4 in Fig. 1; component base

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

```math
\begin{aligned}
  e &= R\left[k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - g\right] - K_1\omega - D_d(g - x_d)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_T + \dfrac{2}{T_W}(g - x_T) \\
  0 &= -\dot{g} + \text{antiwindup}\left(g, \text{clamp}(v;\, \dot{P}^\mathrm{down}, \dot{P}^\mathrm{up});\, 0, P^{\max}\right) \\
  0 &= -\dot{v} + \text{antiwindup}\left(v, \dfrac{1}{T_P}\left(\dfrac{e}{T_G} - v\right);\, \dot{P}^\mathrm{down}, \dot{P}^\mathrm{up}\right) \\
  0 &= -\dot{x}_d + \dfrac{1}{T_d}(g - x_d)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{base} P_\mathrm{m} + \text{leadlag}\left(g, x_T; -T_W, \tfrac{1}{2}T_W\right)
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol           | Units  | JSON    | Description             | Default
-----------------|--------|---------|-------------------------|--------
$P_\mathrm{m}$   | [p.u.] | `pmech` | Mechanical power output |
$\omega$         | [p.u.] | `speed` | Machine speed deviation | 0.0
$P^\mathrm{aux}$ | [p.u.] | `paux`  | Auxiliary power input   | 0.0
$P^\mathrm{ref}$ | [p.u.] | `pref`  | Active-power reference  | 0.0

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  g &\leftarrow k_\mathrm{base}P_\mathrm{m} \\
  x_d &\leftarrow g \\
  e &\leftarrow R\left[k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - g\right] - K_1\omega - D_d(g - x_d) \\
  v &\leftarrow \min\left(\max\left(\dfrac{e}{T_G}, \dot{P}^\mathrm{down}\right), \dot{P}^\mathrm{up}\right) \\
  x_T &\leftarrow g
\end{aligned}
```

A limited state starts within its limits.

## Monitors

Monitor    | Units    | Description             | Note
-----------|----------|-------------------------|-----------------------------
`pmech`    | [p.u.]   | Mechanical power output | $P_\mathrm{m}$ (system base)
`gate`     | [p.u.]   | Gate power              | $g$ (component base)
`velocity` | [p.u./s] | Gate velocity           | $v$
