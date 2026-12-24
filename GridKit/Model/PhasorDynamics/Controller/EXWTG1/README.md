# EXWTG1

EXWTG1 is the excitation model of a wound-rotor induction wind generator. It
sets the external rotor resistance of GENWRI from a speed regulator and the
rate of change of the electrical power.

## Notes

- Rotor speed and speed reference are deviations, 0 at synchronous speed.
- A speed above the reference lowers the resistance, which raises the
  electrical power.
- The rating `mva` is not inherited from the generator.

## Block Diagram

![EXWTG1 rotor-resistance control block diagram](../../../../../docs/Figures/PhasorDynamics/EXWTG1/diagram.png)

Figure 1: EXWTG1 rotor-resistance control model. Figure courtesy of the
[PowerWorld EXWTG1 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20EXWTG1.htm).

## Model Parameters

Symbol            | Units  | JSON   | Description                               | Typical Value | Note
------------------|--------|--------|-------------------------------------------|---------------|-----
$S^\mathrm{base}$ | [MVA]  | `mva`  | Component power base                      | 100.0         |
$T_A$             | [s]    | `Ta`   | Voltage regulator time constant           | 0.05          |
$K_\mathrm{DP}$   | [s]    | `Kdp`  | Power derivative gain                     | 0.01          |
$T_\mathrm{DP}$   | [s]    | `Tdp`  | Power derivative washout time constant    | 0.1           |
$K_W$             | [p.u.] | `Kw`   | Speed regulator gain                      | 1.0           |
$T_{W1}$          | [s]    | `Tw1`  | Speed regulator numerator time constant   | 1.0           |
$T_{W2}$          | [s]    | `Tw2`  | Speed regulator denominator time constant | 5.0           |
$R^{\max}$        | [p.u.] | `Rmax` | Maximum external rotor resistance         | 0.1           |
$R^{\min}$        | [p.u.] | `Rmin` | Minimum external rotor resistance         | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_A, T_\mathrm{DP}, T_{W2}\} \\
  S^\mathrm{base} &> 0 \\
  K_\mathrm{DP}, T_{W1}, R^{\min} &\ge 0 \\
  R^{\min} &< R^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  \Delta R &= R^{\max} - R^{\min}
\end{aligned}
```

## Model Ports

Name    | Port   | Init  | Description
--------|--------|-------|--------------------------------------------------
`speed` | Input  | Known | Rotor speed deviation; required
`pelec` | Input  | Known | Electrical power; required
`wref`  | Input  | Known | Speed reference, deviation from synchronous speed
`rref`  | Input  | Known | External rotor resistance reference
`rext`  | Output | Known | External rotor resistance output; required

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description           | Note
----------------|--------|-----------------------|-------------------------------------------------------------------------
$x_R$           | [p.u.] | Resistance state      | State 1 in Fig. 1 as a fraction of the range $\Delta R$ above $R^{\min}$
$x_W$           | [p.u.] | Speed regulator state | State 2 in Fig. 1
$x_\mathrm{DP}$ | [p.u.] | Washout state         | State 3 in Fig. 1; component base

#### Algebraic

Symbol           | Units  | Description               | Note
-----------------|--------|---------------------------|-----------------------------------------
$R_\mathrm{ext}$ | [p.u.] | External rotor resistance | Component base; published through `rext`

### External Variables

#### Differential

None.

#### Algebraic

Symbol                | Units  | Description                                       | Note
----------------------|--------|---------------------------------------------------|--------------------------------------------------------------------------
$\omega$              | [p.u.] | Rotor speed deviation                             | Signal port `speed`
$P_\mathrm{e}$        | [p.u.] | Electrical power                                  | Signal port `pelec`; system base
$\omega_\mathrm{ref}$ | [p.u.] | Speed reference, deviation from synchronous speed | Signal port `wref`
$R_\mathrm{ref}$      | [p.u.] | External rotor resistance reference               | Signal port `rref`; Component base; $R_\mathrm{EXT}$ at the sum in Fig. 1

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  e_\omega &= \omega_\mathrm{ref} - \omega \\
  u &= R_\mathrm{ref} + K_W\,\text{leadlag}(e_\omega, x_W; T_{W1}, T_{W2}) + \dfrac{K_\mathrm{DP}}{T_\mathrm{DP}}(k_\mathrm{base}P_\mathrm{e} - x_\mathrm{DP})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_R + \text{antiwindup}\left(x_R, \dfrac{1}{T_A}\left(\dfrac{u - R^{\min}}{\Delta R} - x_R\right);\, 0, 1\right) \\
  0 &= -\dot{x}_W + \dfrac{1}{T_{W2}}(e_\omega - x_W) \\
  0 &= -\dot{x}_\mathrm{DP} + \dfrac{1}{T_\mathrm{DP}}(k_\mathrm{base}P_\mathrm{e} - x_\mathrm{DP})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -R_\mathrm{ext} + R^{\min} + \Delta R\,\text{clamp}(x_R;\, 0, 1)
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol                | Units  | JSON    | Description                                       | Default
----------------------|--------|---------|---------------------------------------------------|--------
$R_\mathrm{ext}$      | [p.u.] | `rext`  | External rotor resistance output                  |
$\omega$              | [p.u.] | `speed` | Rotor speed deviation                             | 0.0
$P_\mathrm{e}$        | [p.u.] | `pelec` | Electrical power                                  | 0.0
$\omega_\mathrm{ref}$ | [p.u.] | `wref`  | Speed reference, deviation from synchronous speed | 0.0
$R_\mathrm{ref}$      | [p.u.] | `rref`  | External rotor resistance reference               | 0.0

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  e_\omega &\leftarrow \omega_\mathrm{ref} - \omega \\
  x_\mathrm{DP} &\leftarrow k_\mathrm{base}P_\mathrm{e} \\
  x_W &\leftarrow e_\omega \\
  u &\leftarrow R_\mathrm{ref} + K_W\,x_W + \dfrac{K_\mathrm{DP}}{T_\mathrm{DP}}(k_\mathrm{base}P_\mathrm{e} - x_\mathrm{DP}) \\
  x_R &\leftarrow \min\left(\max\left(\dfrac{u - R^{\min}}{\Delta R}, -0.15\right), 1.15\right)
\end{aligned}
```

## Monitors

Monitor | Units  | Description                      | Note
--------|--------|----------------------------------|----------------------------------
`rext`  | [p.u.] | External rotor resistance output | $R_\mathrm{ext}$ (component base)
