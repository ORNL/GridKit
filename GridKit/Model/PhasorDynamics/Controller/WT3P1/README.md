# WT3P1

WT3P1 is the pitch controller of a type 3 wind turbine. It sets the blade pitch
from a turbine-speed error and from the power order above a setpoint.

## Notes

- Turbine speed and speed reference are absolute per unit, not deviations.
- Pitch angles are in degrees.
- `theta` is solved by WT3T1, which must initialize first.
- `pord` and `wref` are outputs of WT3E1.
- The rating `mva` is not inherited from the converter.

## Block Diagram

![WT3P1 pitch-control block diagram](../../../../../docs/Figures/PhasorDynamics/WT3P1/diagram.png)

Figure 1: WT3P1 pitch-control model. Figure courtesy of the
[PowerWorld WT3P1 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Stabilizer%20WT3P%20and%20WT3P1.htm).

## Model Parameters

Symbol            | Units        | JSON        | Description                          | Typical Value | Note
------------------|--------------|-------------|--------------------------------------|---------------|------------------------
$S^\mathrm{base}$ | [MVA]        | `mva`       | Component power base                 | 100.0         | Total turbine MW rating
$T_\theta$        | [s]          | `Tp`        | Blade response time constant         | 0.3           |
$K_\mathrm{pp}$   | [deg/p.u.]   | `Kpp`       | Pitch-control proportional gain      | 150.0         |
$K_\mathrm{ip}$   | [deg/p.u./s] | `Kip`       | Pitch-control integral gain          | 25.0          |
$K_\mathrm{pc}$   | [deg/p.u.]   | `Kpc`       | Pitch-compensation proportional gain | 3.0           |
$K_\mathrm{ic}$   | [deg/p.u./s] | `Kic`       | Pitch-compensation integral gain     | 30.0          |
$\theta^{\min}$   | [deg]        | `ThetaMin`  | Minimum pitch                        | 0.0           |
$\theta^{\max}$   | [deg]        | `ThetaMax`  | Maximum pitch                        | 27.0          |
$R_\theta^{\max}$ | [deg/s]      | `RThetaMax` | Pitch rate limit                     | 10.0          |
$P_\mathrm{set}$  | [p.u.]       | `Pset`      | Power setpoint                       | 1.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\theta\} \\
  S^\mathrm{base} &> 0 \\
  K_\mathrm{pp}, K_\mathrm{ip}, K_\mathrm{pc}, K_\mathrm{ic} &\ge 0 \\
  \theta^{\min} &< \theta^{\max} \\
  R_\theta^{\max} &> 0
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

Name     | Port   | Init  | Description
---------|--------|-------|-----------------------------------
`speedt` | Input  | Known | Turbine speed, absolute per unit
`wref`   | Input  | Known | Speed reference, absolute per unit
`pord`   | Input  | Known | Active-power order
`theta`  | Output | Known | Blade pitch angle output; required

## Model Variables

### Internal Variables

#### Differential

Symbol     | Units | Description                   | Note
-----------|-------|-------------------------------|---------------------------------------------
$\theta$   | [deg] | Blade pitch angle             | State 1 in Fig. 1; published through `theta`
$x_\omega$ | [deg] | Pitch-control integrator      | State 2 in Fig. 1
$x_c$      | [deg] | Pitch-compensation integrator | State 3 in Fig. 1

#### Algebraic

Symbol                | Units  | Description       | Note
----------------------|--------|-------------------|---------------
$e_\omega$            | [p.u.] | Speed error       |
$e_P$                 | [p.u.] | Power-order error | Component base
$\theta_\mathrm{ref}$ | [deg]  | Pitch command     |

### External Variables

#### Differential

None.

#### Algebraic

Symbol                | Units  | Description                        | Note
----------------------|--------|------------------------------------|--------------------------------
$\omega_t$            | [p.u.] | Turbine speed, absolute per unit   | Signal port `speedt`
$\omega_\mathrm{ref}$ | [p.u.] | Speed reference, absolute per unit | Signal port `wref`
$P_\mathrm{ord}$      | [p.u.] | Active-power order                 | Signal port `pord`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`ramp`](../../../../CommonMath.md#ramp), [`slew`](../../../../CommonMath.md#slew).

The lower-limit rule $\text{awmin}$ is defined in
[Appendix A](#appendix-a-lower-limit-antiwindup).

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{\theta} + \text{antiwindup}\left(\theta, \text{slew}\left(\dfrac{1}{T_\theta}(\theta_\mathrm{ref} - \theta);\, R_\theta^{\max}\right);\, \theta^{\min}, \theta^{\max}\right) \\
  0 &= -\dot{x}_\omega + \text{antiwindup}(x_\omega, K_\mathrm{ip}e_\omega;\, \theta^{\min}, \theta^{\max}) \\
  0 &= -\dot{x}_c + \text{awmin}(x_c, K_\mathrm{ic}e_P;\, 0)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_\omega + \omega_t - \omega_\mathrm{ref} \\
  0 &= -e_P + k_\mathrm{base}P_\mathrm{ord} - P_\mathrm{set} \\
  0 &= -\theta_\mathrm{ref} + \text{clamp}(x_\omega + K_\mathrm{pp}e_\omega;\, \theta^{\min}, \theta^{\max}) + \text{ramp}(x_c + K_\mathrm{pc}e_P)
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  \theta &\leftarrow \text{blade pitch angle} \\
  \omega_t &\leftarrow \text{turbine speed, absolute per unit or 1.0} \\
  \omega_\mathrm{ref} &\leftarrow \text{speed reference, absolute per unit or 1.0} \\
  P_\mathrm{ord} &\leftarrow \text{active-power order or 0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  e_\omega &\leftarrow \omega_t - \omega_\mathrm{ref} \\
  e_P &\leftarrow k_\mathrm{base}P_\mathrm{ord} - P_\mathrm{set} \\
  x_c &\leftarrow -0.15 \\
  \theta_\mathrm{ref} &\leftarrow \theta \\
  x_\omega &\leftarrow \text{clamp}^{-1}\left(\theta_\mathrm{ref} - \text{ramp}(x_c + K_\mathrm{pc}e_P);\, \theta^{\min}, \theta^{\max}\right) - K_\mathrm{pp}e_\omega
\end{aligned}
```

The offset $-0.15$ closes the smooth limit, so $x_c$ starts at rest at its
lower limit. A pitch at a limit is inverted $10^{-12}$ inside it.

Initialization rejects $\theta$ outside $[\theta^{\min}, \theta^{\max}]$, $e_P
> 10^{-5}$, and $|e_\omega| > 10^{-5}$ with nonzero $K_\mathrm{ip}$.

### Output Initialization

None.

## Monitors

Monitor        | Units | Description                   | Note
---------------|-------|-------------------------------|-----------
`theta`        | [deg] | Blade pitch angle output      | $\theta$
`pitchcontrol` | [deg] | Pitch-control integrator      | $x_\omega$
`pitchcomp`    | [deg] | Pitch-compensation integrator | $x_c$

## Appendix A: Lower-Limit Antiwindup

```math
\begin{aligned}
  \text{awmin}(x, f; \ell) =
    \begin{cases}
      f & x > \ell \\
      \text{max}(f, 0) & x \le \ell
    \end{cases}
\end{aligned}
```

The model evaluates this rule as
$\left[\text{above}(x; \ell) + (1 - \text{above}(x; \ell))\,\sigma(f)\right] f$ with the
smooth [`above`](../../../../CommonMath.md#above) and
[$\sigma$](../../../../CommonMath.md#logistic-function).
