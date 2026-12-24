# LCFB1

LCFB1 is the turbine load controller that resets the reference of a governor
until the generator power meets its setpoint, with an optional frequency bias.

## Notes

- The parameter `Pmwset` is replaced by the signal `pmwset`, which is the
  generator power with the frequency bias at rest.
- The output drives the `pref` input of the governor. Set `mva` to the rating
  of that governor.
- `PowerControlFlag` = false opens the error path, including the frequency
  bias, and leaves the initial reference.
- With the signs of Fig. 1, a positive $F_b$ lowers the power target below
  nominal frequency. Use a negative $F_b$ to support frequency.

## Block Diagram

![LCFB1 turbine load block diagram](../../../../../docs/Figures/PhasorDynamics/LCFB1/diagram.png)

Figure 1: LCFB1 turbine load model. Figure courtesy of the
[PowerWorld LCFB1 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Pref%20Controller%20LCFB1.htm).

## Model Parameters

Symbol             | Units     | JSON                | Description                    | Typical Value | Note
-------------------|-----------|---------------------|--------------------------------|---------------|----------------------------------------------
$S^\mathrm{rate}$  | [MVA]     | `mva`               | Turbine power base             | 100.0         | Rating of the governor
$s_T$              | [integer] | `Type`              | Governor reference type        | 0             | 0 = speed reference, 1 = load reference
$s_f$              | [boolean] | `FrequencyBiasFlag` | Frequency bias flag            | `false`       |
$s_P$              | [boolean] | `PowerControlFlag`  | Power controller flag          | `true`        |
$D_b$              | [p.u.]    | `db`                | Deadband half-width            | 0.0           |
$e^{\max}$         | [p.u.]    | `emax`              | Maximum control error          | 0.02          |
$F_b$              | [p.u.]    | `Fb`                | Frequency bias gain            | 0.0           |
$K_P$              | [p.u.]    | `Kp`                | Proportional gain              | 0.0           |
$K_I$              | [p.u./s]  | `Ki`                | Integral gain                  | 0.02          |
$T_\mathrm{pelec}$ | [s]       | `Tpelec`            | Power transducer time constant | 1.0           |
$L_R^{\max}$       | [p.u.]    | `Irmax`             | Maximum reference bias         | 0.2           |
$K_\mathrm{drp}$   | [p.u.]    | `Kdrp`              | Output scaling                 | 0.0           | Used with `Type` = 1; zero or less selects 25

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{pelec}\} \\
  S^\mathrm{rate} &> 0 \\
  D_b, K_P, K_I &\ge 0 \\
  s_f, s_P &\in \{0, 1\} \\
  s_T &\in \{0, 1\} \\
  e^{\max} &> 0 \\
  L_R^{\max} &> 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{rate}} \\
  K_\mathrm{out} &= \begin{cases} 1 & s_T = 0 \\
  25 & s_T = 1, \; K_\mathrm{drp} \le 0 \\
  K_\mathrm{drp} & s_T = 1, \; K_\mathrm{drp} > 0 \end{cases}
\end{aligned}
```

## Model Ports

Name     | Port   | Init  | Description
---------|--------|-------|-------------------------------------
`pelec`  | Input  | Known | Generator electrical power; required
`freq`   | Input  | Known | Bus frequency, absolute per unit
`pmwset` | Input  | Known | Generator power setpoint
`pref`   | Output | Known | Governor reference output; required

## Model Variables

### Internal Variables

#### Differential

Symbol         | Units  | Description              | Note
---------------|--------|--------------------------|----------------------------------
$P_\mathrm{f}$ | [p.u.] | Filtered generator power | State 1 in Fig. 1; component base
$x_I$          | [p.u.] | Load-control integrator  | State 2 in Fig. 1

#### Algebraic

Symbol           | Units  | Description           | Note
-----------------|--------|-----------------------|--------------------------------------
$e$              | [p.u.] | Limited control error | Component base
$P^\mathrm{ref}$ | [p.u.] | Governor reference    | System base; published through `pref`

### External Variables

#### Differential

None.

#### Algebraic

Symbol             | Units  | Description                      | Note
-------------------|--------|----------------------------------|----------------------------------
$P_\mathrm{e}$     | [p.u.] | Generator electrical power       | Signal port `pelec`; system base
$f$                | [p.u.] | Bus frequency, absolute per unit | Signal port `freq`
$P_\mathrm{mwset}$ | [p.u.] | Generator power setpoint         | Signal port `pmwset`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband).

```math
\begin{aligned}
  e_P &= s_P\left[k_\mathrm{base}P_\mathrm{mwset} - s_f F_b(1 - f) - P_\mathrm{f}\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{P}_\mathrm{f} + \dfrac{1}{T_\mathrm{pelec}}(k_\mathrm{base}P_\mathrm{e} - P_\mathrm{f}) \\
  0 &= -\dot{x}_I + K_I e^{\max}\,\text{antiwindup}\left(\dfrac{x_I}{L_R^{\max}}, \dfrac{e}{e^{\max}};\, -1, 1\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e + e^{\max}\,\text{clamp}\left(\text{deadband2}\left(\dfrac{e_P}{e^{\max}};\, -\dfrac{D_b}{e^{\max}}, \dfrac{D_b}{e^{\max}}\right);\, -1, 1\right) \\
  0 &= -k_\mathrm{base} P^\mathrm{ref} + K_\mathrm{out}\left[P_\mathrm{ref0} + L_R^{\max}\,\text{clamp}\left(\dfrac{x_I + K_P e}{L_R^{\max}};\, -1, 1\right)\right]
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol             | Units  | JSON     | Description                      | Default
-------------------|--------|----------|----------------------------------|--------
$P^\mathrm{ref}$   | [p.u.] | `pref`   | Governor reference output        |
$P_\mathrm{e}$     | [p.u.] | `pelec`  | Generator electrical power       | 0.0
$f$                | [p.u.] | `freq`   | Bus frequency, absolute per unit | 1.0
$P_\mathrm{mwset}$ | [p.u.] | `pmwset` | Generator power setpoint         | 0.0

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  P_\mathrm{f} &\leftarrow k_\mathrm{base}P_\mathrm{e} \\
  e_P &\leftarrow s_P\left[k_\mathrm{base}P_\mathrm{mwset} - s_f F_b(1 - f) - P_\mathrm{f}\right] \\
  e &\leftarrow e^{\max}\,\text{clamp}\left(\text{deadband2}\left(\dfrac{e_P}{e^{\max}};\, -\dfrac{D_b}{e^{\max}}, \dfrac{D_b}{e^{\max}}\right);\, -1, 1\right) \\
  P_\mathrm{ref0} &\leftarrow \dfrac{k_\mathrm{base}P^\mathrm{ref}}{K_\mathrm{out}} \\
  x_I &\leftarrow 0
\end{aligned}
```

## Monitors

Monitor | Units  | Description               | Note
--------|--------|---------------------------|-------------------------------
`pref`  | [p.u.] | Governor reference output | $P^\mathrm{ref}$ (system base)
`error` | [p.u.] | Limited control error     | $e$ (component base)
`bias`  | [p.u.] | Load-control integrator   | $x_I$
