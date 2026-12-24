# WTGPTB

WTGPTB is the WECC wind-turbine pitch controller that sets the blade pitch from
a turbine-speed error and a power-order error, with separate limits of the two
control paths.

## Notes

- Turbine speed and speed reference are absolute per unit, not deviations.
- Pitch angles are in degrees.
- With WTGTRQA, `pord` is its `pref` output and `pref` is its `pref0`
  reference.
- Both integrators stop while the pitch is at a limit and its rate points
  beyond the limit.
- The rating `MVABase` is not inherited from the converter.

## Block Diagram

![WTGPTB pitch-control block diagram](../../../../../docs/Figures/PhasorDynamics/WTGPTB/diagram.png)

Figure 1: WTGPTB pitch-control model. Figure courtesy of the
[PowerWorld WTGPTB model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Stabilizer%20WTGPT_B.htm).

## Model Parameters

Symbol                 | Units        | JSON        | Description                                         | Typical Value | Note
-----------------------|--------------|-------------|-----------------------------------------------------|---------------|-----
$T_\theta$             | [s]          | `Tp`        | Blade response time constant                        | 0.3           |
$K_\mathrm{pw}$        | [deg/p.u.]   | `Kpp`       | Pitch-control proportional gain                     | 150.0         |
$K_\mathrm{iw}$        | [deg/p.u./s] | `Kip`       | Pitch-control integral gain                         | 25.0          |
$K_\mathrm{pc}$        | [deg/p.u.]   | `Kpc`       | Pitch-compensation proportional gain                | 3.0           |
$K_\mathrm{ic}$        | [deg/p.u./s] | `Kic`       | Pitch-compensation integral gain                    | 30.0          |
$\theta^{\min}$        | [deg]        | `ThetaMin`  | Minimum pitch                                       | 0.0           |
$\theta^{\max}$        | [deg]        | `ThetaMax`  | Maximum pitch                                       | 27.0          |
$R_\theta^{\min}$      | [deg/s]      | `RThetaMin` | Minimum pitch rate                                  | -10.0         |
$R_\theta^{\max}$      | [deg/s]      | `RThetaMax` | Maximum pitch rate                                  | 10.0          |
$K_\mathrm{cc}$        | [p.u.]       | `Kcc`       | Cross proportional gain                             | 0.0           |
$S^\mathrm{base}$      | [MVA]        | `MVABase`   | Component power base                                | 100.0         |
$\theta_\omega^{\min}$ | [deg]        | `ThetaWMin` | Minimum output of the speed controller              | 0.0           |
$\theta_\omega^{\max}$ | [deg]        | `ThetaWMax` | Maximum output of the speed controller              | 27.0          |
$\theta_c^{\min}$      | [deg]        | `ThetaCMin` | Minimum output of the pitch-compensation controller | 0.0           |
$\theta_c^{\max}$      | [deg]        | `ThetaCMax` | Maximum output of the pitch-compensation controller | 27.0          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\theta\} \\
  S^\mathrm{base} &> 0 \\
  K_\mathrm{pw}, K_\mathrm{iw}, K_\mathrm{pc}, K_\mathrm{ic} &\ge 0 \\
  \theta^{\min} &< \theta^{\max} \\
  \theta_\omega^{\min} &< \theta_\omega^{\max} \\
  \theta_c^{\min} &< \theta_c^{\max} \\
  R_\theta^{\min} < 0 &< R_\theta^{\max}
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
`pref`   | Input  | Known | Active-power reference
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
$e_P$                 | [p.u.] | Power-order error | Component base
$e_\omega$            | [p.u.] | Speed error       |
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
$P_\mathrm{ref}$      | [p.u.] | Active-power reference             | Signal port `pref`; system base

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`below`](../../../../CommonMath.md#below), [`clamp`](../../../../CommonMath.md#clamp).

```math
\begin{aligned}
  e_\theta &= \theta_\mathrm{ref} - \theta \\
  s_\theta &= 1 - \text{above}(\theta;\, \theta^{\max})\,\text{above}(e_\theta;\, 0) - \text{below}(\theta;\, \theta^{\min})\,\text{below}(e_\theta;\, 0)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{\theta} + \text{antiwindup}\left(\theta, \text{clamp}\left(\dfrac{e_\theta}{T_\theta};\, R_\theta^{\min}, R_\theta^{\max}\right);\, \theta^{\min}, \theta^{\max}\right) \\
  0 &= -\dot{x}_\omega + s_\theta\,\text{antiwindup}(x_\omega, K_\mathrm{iw}e_\omega;\, \theta_\omega^{\min}, \theta_\omega^{\max}) \\
  0 &= -\dot{x}_c + s_\theta\,\text{antiwindup}(x_c, K_\mathrm{ic}e_P;\, \theta_c^{\min}, \theta_c^{\max})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_P + k_\mathrm{base}(P_\mathrm{ord} - P_\mathrm{ref}) \\
  0 &= -e_\omega + \omega_t - \omega_\mathrm{ref} + K_\mathrm{cc}e_P \\
  0 &= -\theta_\mathrm{ref} + \text{clamp}(x_\omega + K_\mathrm{pw}e_\omega;\, \theta_\omega^{\min}, \theta_\omega^{\max}) + \text{clamp}(x_c + K_\mathrm{pc}e_P;\, \theta_c^{\min}, \theta_c^{\max})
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
  P_\mathrm{ord} &\leftarrow \text{active-power order or 0} \\
  P_\mathrm{ref} &\leftarrow \text{active-power reference or 0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  e_P &\leftarrow k_\mathrm{base}(P_\mathrm{ord} - P_\mathrm{ref}) \\
  e_\omega &\leftarrow \omega_t - \omega_\mathrm{ref} + K_\mathrm{cc}e_P \\
  \theta_\mathrm{ref} &\leftarrow \theta + T_\theta\,\text{clamp}^{-1}(0;\, R_\theta^{\min}, R_\theta^{\max}) \\
  \theta_c &\leftarrow \min(\max(0, \theta_c^{\min}), \theta_c^{\max}) \\
  \theta_\omega &\leftarrow \theta_\mathrm{ref} - \theta_c \\
  x_\omega &\leftarrow \text{clamp}^{-1}(\theta_\omega;\, \theta_\omega^{\min}, \theta_\omega^{\max}) - K_\mathrm{pw}e_\omega \\
  x_c &\leftarrow \text{clamp}^{-1}(\theta_c;\, \theta_c^{\min}, \theta_c^{\max}) - K_\mathrm{pc}e_P
\end{aligned}
```

A controller output at a limit is inverted $10^{-12}$ inside it.

Initialization rejects $\theta$ outside $[\theta^{\min}, \theta^{\max}]$,
$\theta_\omega$ outside $[\theta_\omega^{\min}, \theta_\omega^{\max}]$, $|e_P|
> 10^{-5}$ with nonzero $K_\mathrm{ic}$, and $|e_\omega| > 10^{-5}$ with
nonzero $K_\mathrm{iw}$.

### Output Initialization

None.

## Monitors

Monitor        | Units | Description                   | Note
---------------|-------|-------------------------------|-----------
`theta`        | [deg] | Blade pitch angle output      | $\theta$
`pitchcontrol` | [deg] | Pitch-control integrator      | $x_\omega$
`pitchcomp`    | [deg] | Pitch-compensation integrator | $x_c$
