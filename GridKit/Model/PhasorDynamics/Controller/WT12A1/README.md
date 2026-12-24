# WT12A1

WT12A1 is the pseudo-governor model of type 1 and type 2 wind turbines, which
represents the aerodynamics and the pitch control by a droop and a
proportional-integral speed control. It also covers WT1P.

## Notes

- `Ki` and `Kw` are the WT1P parameters. `Ki` = 0 selects the WT12A1 form $K_I
  = 1/T_I$; `Ti` = 0 then disables the integrator.
- `Kw` multiplies the speed error; it is not drawn in Fig. 1.
- `Pimax` and `Pimin` limit a power in per unit.
- The limiter follows the sum of both paths, so the integrator state is not
  limited.
- Speed and speed reference are deviations, 0 at synchronous speed.
- The rating `mva` is not inherited from the generator.

## Block Diagram

![WT12A1 aerodynamic block diagram](../../../../../docs/Figures/PhasorDynamics/WT12A1/diagram.png)

Figure 1: WT12A1 aerodynamic model. Figure courtesy of the
[PowerWorld WT12A1 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Stabilizer%20WT12A1%20and%20WT1P.htm).

## Model Parameters

Symbol               | Units    | JSON     | Description                | Typical Value | Note
---------------------|----------|----------|----------------------------|---------------|------------------
$S^\mathrm{base}$    | [MVA]    | `mva`    | Component power base       | 100.0         |
$K_\mathrm{droop}$   | [p.u.]   | `Kdroop` | Droop gain                 | 0.01          |
$K_P$                | [p.u.]   | `Kp`     | Proportional gain          | 10.0          |
$T_I$                | [s]      | `Ti`     | Integrator time constant   | 0.1           |
$T_1$                | [s]      | `T1`     | First lag time constant    | 0.1           |
$T_2$                | [s]      | `T2`     | Second lag time constant   | 0.1           |
$T_\mathrm{PE}$      | [s]      | `Tpe`    | Power filter time constant | 0.1           |
$\mathit{PI}^{\max}$ | [p.u.]   | `Pimax`  | Maximum controller output  | 1.0           |
$\mathit{PI}^{\min}$ | [p.u.]   | `Pimin`  | Minimum controller output  | 0.0           |
$K_\mathrm{i}$       | [p.u./s] | `Ki`     | Integral gain              | 0.0           | 0 selects $1/T_I$
$K_\omega$           | [p.u.]   | `Kw`     | Speed gain                 | 1.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_1, T_2, T_\mathrm{PE}\} \\
  S^\mathrm{base} &> 0 \\
  K_\mathrm{droop}, K_P, T_I, K_\mathrm{i} &\ge 0 \\
  \mathit{PI}^{\min} &< \mathit{PI}^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  K_I &= \begin{cases} K_\mathrm{i} & K_\mathrm{i} > 0 \\
  \dfrac{1}{T_I} & K_\mathrm{i} = 0,\ T_I > 0 \\
  0 & K_\mathrm{i} = T_I = 0 \end{cases}
\end{aligned}
```

## Model Ports

Name    | Port   | Init  | Description
--------|--------|-------|--------------------------------------------------
`speed` | Input  | Known | Generator speed deviation; required
`pelec` | Input  | Known | Electrical power; required
`wref`  | Input  | Known | Speed reference, deviation from synchronous speed
`pref`  | Input  | Known | Active-power reference
`pmech` | Output | Known | Mechanical power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol         | Units  | Description               | Note
---------------|--------|---------------------------|----------------------------------------------------------
$P_\mathrm{f}$ | [p.u.] | Filtered electrical power | State 1 in Fig. 1; component base
$x_I$          | [p.u.] | Controller integrator     | State 2 in Fig. 1; component base
$P_1$          | [p.u.] | First lag output          | State 3 in Fig. 1; component base
$P_\mathrm{m}$ | [p.u.] | Mechanical power          | State 4 in Fig. 1; system base; published through `pmech`

#### Algebraic

Symbol         | Units  | Description               | Note
---------------|--------|---------------------------|---------------
$e$            | [p.u.] | Controller error          |
$P_\mathrm{c}$ | [p.u.] | Limited controller output | Component base

### External Variables

#### Differential

None.

#### Algebraic

Symbol                | Units  | Description                                       | Note
----------------------|--------|---------------------------------------------------|---------------------------------
$\omega$              | [p.u.] | Generator speed deviation                         | Signal port `speed`
$P_\mathrm{e}$        | [p.u.] | Electrical power                                  | Signal port `pelec`; system base
$\omega_\mathrm{ref}$ | [p.u.] | Speed reference, deviation from synchronous speed | Signal port `wref`
$P^\mathrm{ref}$      | [p.u.] | Active-power reference                            | Signal port `pref`; system base

## Model Equations

Functions: [`clamp`](../../../../CommonMath.md#clamp).

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{P}_\mathrm{f} + \dfrac{1}{T_\mathrm{PE}}(k_\mathrm{base}P_\mathrm{e} - P_\mathrm{f}) \\
  0 &= -\dot{x}_I + K_I e \\
  0 &= -\dot{P}_1 + \dfrac{1}{T_1}(P_\mathrm{c} - P_1) \\
  0 &= -\dot{P}_\mathrm{m} + \dfrac{1}{T_2}\left(\dfrac{P_1}{k_\mathrm{base}} - P_\mathrm{m}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e + K_\omega(\omega_\mathrm{ref} - \omega) + K_\mathrm{droop}(k_\mathrm{base}P^\mathrm{ref} - P_\mathrm{f}) \\
  0 &= -P_\mathrm{c} + \text{clamp}(K_P e + x_I;\, \mathit{PI}^{\min}, \mathit{PI}^{\max})
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol                | Units  | JSON    | Description                                       | Default
----------------------|--------|---------|---------------------------------------------------|--------
$P_\mathrm{m}$        | [p.u.] | `pmech` | Mechanical power output                           |
$\omega$              | [p.u.] | `speed` | Generator speed deviation                         | 0.0
$P_\mathrm{e}$        | [p.u.] | `pelec` | Electrical power                                  | 0.0
$\omega_\mathrm{ref}$ | [p.u.] | `wref`  | Speed reference, deviation from synchronous speed | 0.0
$P^\mathrm{ref}$      | [p.u.] | `pref`  | Active-power reference                            | 0.0

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  P_\mathrm{f} &\leftarrow k_\mathrm{base}P_\mathrm{e} \\
  e &\leftarrow K_\omega(\omega_\mathrm{ref} - \omega) + K_\mathrm{droop}(k_\mathrm{base}P^\mathrm{ref} - P_\mathrm{f}) \\
  P_1 &\leftarrow k_\mathrm{base}P_\mathrm{m} \\
  P_\mathrm{c} &\leftarrow P_1 \\
  x_I &\leftarrow P_\mathrm{c}
\end{aligned}
```

## Monitors

Monitor | Units  | Description               | Note
--------|--------|---------------------------|--------------------------------
`pmech` | [p.u.] | Mechanical power output   | $P_\mathrm{m}$ (system base)
`pc`    | [p.u.] | Limited controller output | $P_\mathrm{c}$ (component base)
