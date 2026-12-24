# GAST2AAIR

GAST2AAIR is a gas turbine-governor model with a droop or isochronous speed
governor, a low-value select with an exhaust-temperature control, a valve
positioner, and a fuel system. It extends GAST2A with a correction for the
ambient air temperature.

## Notes

- The transport delays `T`, `Ecr` and `Etd` are not modeled and must be zero.
- The figure of GAST2A draws $f_2$ with $-B_{f2}w_{f2}$. The initialization
  rules of PowerWorld take $P_\mathrm{m} = A_{f2} + B_{f2}w_{f2}$ with positive
  $B_{f2}$, which is used here.
- The temperature control uses the non-windup form of IEEE 421.5-2016 Fig.
  E.8(b). Its state follows the selected fuel demand while the speed governor
  is in control, so the output starts from the governor output when its input
  turns negative, as the figure of GAST2A requires.
- The low-value select applies `MaxLimit` to both controls.
- The state numbers are those of the GAST2A figure.

## Block Diagram

![GAST2AAIR governor block diagram](../../../../../docs/Figures/PhasorDynamics/GAST2AAIR/diagram.png)

Figure 1: GAST2AAIR governor model. Figure courtesy of the
[PowerWorld GAST2AAIR model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20GAST2A_AIR.htm).

## Model Parameters

Symbol                        | Units     | JSON         | Description                                              | Typical Value | Note
------------------------------|-----------|--------------|----------------------------------------------------------|---------------|----------------------------
$W$                           | [p.u.]    | `W`          | Governor gain                                            | 25.0          | Inverse of the droop
$X$                           | [s]       | `X`          | Governor lead time constant                              | 0.0           |
$Y$                           | [s]       | `Y`          | Governor lag time constant                               | 0.05          |
$Z$                           | [integer] | `Z`          | Governor mode                                            | 1             | 0 isochronous; 1 droop
$E_\mathrm{TD}$               | [s]       | `Etd`        | Turbine and exhaust transport delay                      | 0.0           | Nonzero values are rejected
$T_\mathrm{CD}$               | [s]       | `Tcd`        | Turbine discharge time constant                          | 0.2           |
$T^\mathrm{rate}$             | [MW]      | `Trate`      | Turbine-rating power base                                | 100.0         | Required
$T$                           | [s]       | `T`          | Fuel control transport delay                             | 0.0           | Nonzero values are rejected
$V^{\max}$                    | [p.u.]    | `MaxLimit`   | Maximum fuel demand                                      | 1.5           |
$V^{\min}$                    | [p.u.]    | `MinLimit`   | Minimum fuel demand                                      | -0.1          |
$E_\mathrm{CR}$               | [s]       | `Ecr`        | Combustor transport delay                                | 0.0           | Nonzero values are rejected
$K_3$                         | [p.u.]    | `K3`         | Fuel demand gain                                         | 0.77          |
$A$                           | [p.u.]    | `A`          | Valve positioner gain                                    | 1.0           |
$B$                           | [s]       | `B`          | Valve positioner time constant                           | 0.05          |
$C$                           | [p.u.]    | `C`          | Valve positioner constant                                | 1.0           |
$\tau_F$                      | [s]       | `TauF`       | Fuel system time constant                                | 0.4           |
$K_F$                         | [p.u.]    | `Kf`         | Fuel system feedback gain                                | 0.0           |
$K_5$                         | [p.u.]    | `K5`         | Lagged radiation-shield gain                             | 0.2           |
$K_4$                         | [p.u.]    | `K4`         | Direct radiation-shield gain                             | 0.8           |
$T_3$                         | [s]       | `T3`         | Radiation-shield time constant                           | 15.0          |
$T_4$                         | [s]       | `T4`         | Thermocouple time constant                               | 2.5           |
$\tau_T$                      | [deg s]   | `TauT`       | Temperature control integration constant                 | 450.0         |
$T_5$                         | [s]       | `T5`         | Temperature control time constant                        | 3.3           |
$A_{f1}$                      | [deg]     | `Af1`        | Exhaust temperature change per unit fuel flow            | 700.0         |
$B_{f1}$                      | [deg]     | `Bf1`        | Exhaust temperature change per unit speed                | 550.0         |
$A_{f2}$                      | [p.u.]    | `Af2`        | Turbine torque at zero fuel flow                         | -0.3          |
$B_{f2}$                      | [p.u.]    | `Bf2`        | Turbine torque change per unit fuel flow                 | 1.3           |
$C_{f2}$                      | [p.u.]    | `Cf2`        | Turbine torque change per unit speed                     | 0.5           |
$T_R$                         | [deg]     | `Tr`         | Rated exhaust temperature                                | 950.0         |
$K_6$                         | [p.u.]    | `K6`         | Minimum fuel flow                                        | 0.23          |
$T_C$                         | [deg]     | `Tc`         | Temperature control setpoint                             | 950.0         |
$C_{f1}$                      | [-]       | `Cf1`        | Exhaust temperature change per degree of air temperature | 0.6           |
$T_\mathrm{air}$              | [deg]     | `AirTemp`    | Ambient air temperature                                  | 59.0          |
$T_\mathrm{air}^\mathrm{nom}$ | [deg]     | `AirTempNom` | Nominal ambient air temperature                          | 59.0          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{Y, T_\mathrm{CD}, B, \tau_F, T_3, T_4\} \\
  T^\mathrm{rate} &> 0 \\
  X, C, K_F, K_5, K_4 &\ge 0 \\
  W &> 0 \\
  Z &\in \{0, 1\} \\
  T, E_\mathrm{CR}, E_\mathrm{TD} &= 0 \\
  V^{\min} &< V^{\max} \\
  K_3, A, B_{f2} &> 0 \\
  C + K_F &> 0 \\
  \tau_T, T_5 &> 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{T^\mathrm{rate}} \\
  \Delta T_\mathrm{air} &= C_{f1}(T_\mathrm{air}^\mathrm{nom} - T_\mathrm{air})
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

Symbol          | Units  | Description                  | Note
----------------|--------|------------------------------|---------------------------------------------
$x_G$           | [p.u.] | Speed governor state         | State 1 in the GAST2A figure; component base
$x_V$           | [p.u.] | Valve position               | State 2 in the GAST2A figure; component base
$W_f$           | [p.u.] | Fuel flow                    | State 3 in the GAST2A figure; component base
$x_\mathrm{rs}$ | [deg]  | Radiation-shield temperature | State 4 in the GAST2A figure
$T_\mathrm{ex}$ | [deg]  | Measured exhaust temperature | State 5 in the GAST2A figure
$x_T$           | [p.u.] | Temperature control state    | State 6 in the GAST2A figure; component base
$w_{f2}$        | [p.u.] | Turbine fuel flow            | State 7 in the GAST2A figure; component base

#### Algebraic

Symbol          | Units  | Description          | Note
----------------|--------|----------------------|---------------------------------------
$V_\mathrm{ce}$ | [p.u.] | Selected fuel demand | Component base
$P_\mathrm{m}$  | [p.u.] | Mechanical power     | System base; published through `pmech`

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

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`min`](../../../../CommonMath.md#minimum).

```math
\begin{aligned}
  e &= k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - \omega \\
  V_\mathrm{gov} &= x_G + \dfrac{W X}{Y}e \\
  f_1 &= T_R - A_{f1}(1 - W_f) - B_{f1}\omega - \Delta T_\mathrm{air} \\
  V_\mathrm{temp} &= x_T + \dfrac{T_5}{\tau_T}(T_C - T_\mathrm{ex}) \\
  u_f &= K_3(1 + \omega)V_\mathrm{ce} + K_6
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_G + \text{antiwindup}\left(V_\mathrm{gov}, \dfrac{1}{Y}(W e - Z V_\mathrm{gov});\, V^{\min}, V^{\max}\right) \\
  0 &= -\dot{x}_V + \dfrac{1}{B}\left[A(u_f - K_F W_f) - C x_V\right] \\
  0 &= -\dot{W}_f + \dfrac{1}{\tau_F}(x_V - W_f) \\
  0 &= -\dot{x}_\mathrm{rs} + \dfrac{1}{T_3}(f_1 - x_\mathrm{rs}) \\
  0 &= -\dot{T}_\mathrm{ex} + \dfrac{1}{T_4}(K_4 f_1 + K_5 x_\mathrm{rs} - T_\mathrm{ex}) \\
  0 &= -\dot{x}_T + \dfrac{1}{T_5}(V_\mathrm{ce} - x_T) \\
  0 &= -\dot{w}_{f2} + \dfrac{1}{T_\mathrm{CD}}(W_f - w_{f2})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_\mathrm{ce} + \text{min}\left(\text{clamp}(V_\mathrm{gov};\, V^{\min}, V^{\max}), V_\mathrm{temp}\right) \\
  0 &= -k_\mathrm{base} P_\mathrm{m} + (1 + \omega)(A_{f2} + B_{f2}w_{f2} - C_{f2}\omega)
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
  w_{f2} &\leftarrow \dfrac{1}{B_{f2}}\left(\dfrac{k_\mathrm{base}P_\mathrm{m}}{1 + \omega} - A_{f2} + C_{f2}\omega\right) \\
  W_f &\leftarrow w_{f2} \\
  x_V &\leftarrow W_f \\
  V_\mathrm{ce} &\leftarrow \dfrac{1}{K_3(1 + \omega)}\left[\left(\dfrac{C}{A} + K_F\right)W_f - K_6\right] \\
  x_\mathrm{rs} &\leftarrow T_R - A_{f1}(1 - W_f) - B_{f1}\omega - \Delta T_\mathrm{air} \\
  T_\mathrm{ex} &\leftarrow (K_4 + K_5)x_\mathrm{rs} \\
  x_T &\leftarrow V_\mathrm{ce} \\
  V_\mathrm{temp} &\leftarrow x_T + \dfrac{T_5}{\tau_T}(T_C - T_\mathrm{ex}) \\
  V_\mathrm{lim} &\leftarrow \text{min}^{-1}(V_\mathrm{ce};\, V_\mathrm{temp}) \\
  V_\mathrm{gov} &\leftarrow \text{clamp}^{-1}(V_\mathrm{lim};\, V^{\min}, V^{\max}) \\
  e &\leftarrow \dfrac{Z V_\mathrm{gov}}{W} \\
  x_G &\leftarrow V_\mathrm{gov} - \dfrac{W X}{Y}e
\end{aligned}
```

Initialization rejects an active temperature control and $V_\mathrm{lim}$
outside $(V^{\min}, V^{\max})$.

### Output Initialization

```math
\begin{aligned}
  P^\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}(e + \omega) - P^\mathrm{aux}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor       | Units  | Description                  | Note
--------------|--------|------------------------------|---------------------------------
`pmech`       | [p.u.] | Mechanical power output      | $P_\mathrm{m}$ (system base)
`fueldemand`  | [p.u.] | Selected fuel demand         | $V_\mathrm{ce}$ (component base)
`fuel`        | [p.u.] | Fuel flow                    | $W_f$ (component base)
`temperature` | [deg]  | Measured exhaust temperature | $T_\mathrm{ex}$
