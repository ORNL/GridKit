# GGOV1

GGOV1 is a general turbine-governor model with PID speed control, selectable
droop feedback, supervisory load control, load and acceleration limiters,
actuator rate limits, and a turbine lead-lag stage.

## Notes

- PowerWorld uses the machine base when $T^\mathrm{rate}=0$. GridKit requires
  $T^\mathrm{rate}>0$.
- PowerWorld's Governor Response Limits modes `Down Only` and `Fixed` are not
  modeled.
- PowerWorld delays the turbine path by $T_\mathrm{eng}$. GridKit requires
  $T_\mathrm{eng}=0$.
- PowerWorld's acceleration limiter adds $K_A\Delta t$ times the acceleration
  error to the fuel command of the previous time step. GridKit limits the rate
  of $x_\mathrm{fsr}$, which follows $f_\mathrm{srd}$ with a lag of
  $\epsilon_T$, to $f_A$.
- PowerWorld limits $f_\mathrm{srt}$ to 1.0. GridKit limits only the lesser of
  the two fuel requests, to $V^{\max}$.
- The `dbL` and `dbH` deadband of GGOV1D is not part of GGOV1.

## Block Diagram

![](../../../../docs/Figures/PhasorDynamics/GGOV1_diagram.png)

Figure 1: Governor GGOV1 model. Figure courtesy of [PowerWorld](https://www.powerworld.com/WebHelp/)

## Model Parameters

Symbol             | Units     | JSON      | Description                                                                  | Typical Value | Note
-------------------|-----------|-----------|------------------------------------------------------------------------------|---------------|-----
$T^\mathrm{rate}$  | [MW]      | `Trate`   | Turbine rating                                                               | Required      |
$I_R$              | [-]       | `Rselect` | Droop feedback: 1 electrical power, -1 valve stroke, -2 fuel command, 0 none | 1.0           |
$s_\omega$         | [boolean] | `Flag`    | Fuel flow proportional to speed                                              | `true`        |
$R$                | [p.u.]    | `R`       | Permanent droop                                                              | 0.04          |
$T_\mathrm{pelec}$ | [s]       | `Tpelec`  | Electrical power measurement time constant                                   | 1.0           |
$e^{\max}$         | [p.u.]    | `Maxerr`  | Maximum governor error                                                       | 0.05          |
$e^{\min}$         | [p.u.]    | `Minerr`  | Minimum governor error                                                       | -0.05         |
$K_\mathrm{pgov}$  | [p.u.]    | `Kpgov`   | Governor proportional gain                                                   | 10.0          |
$K_\mathrm{igov}$  | [p.u./s]  | `Kigov`   | Governor integral gain                                                       | 2.0           |
$K_\mathrm{dgov}$  | [p.u.]    | `Kdgov`   | Governor derivative gain                                                     | 0.0           |
$T_\mathrm{dgov}$  | [s]       | `Tdgov`   | Governor derivative time constant                                            | 1.0           |
$V^{\max}$         | [p.u.]    | `Vmax`    | Maximum fuel command                                                         | 1.0           |
$V^{\min}$         | [p.u.]    | `Vmin`    | Minimum fuel command                                                         | 0.15          |
$T_\mathrm{act}$   | [s]       | `Tact`    | Actuator time constant                                                       | 0.5           |
$K_\mathrm{turb}$  | [p.u.]    | `Kturb`   | Turbine gain                                                                 | 1.5           |
$W_\mathrm{fnl}$   | [p.u.]    | `Wfnl`    | No-load fuel flow                                                            | 0.2           |
$T_B$              | [s]       | `Tb`      | Turbine lag time constant                                                    | 0.1           |
$T_C$              | [s]       | `Tc`      | Turbine lead time constant                                                   | 0.0           |
$T_\mathrm{eng}$   | [s]       | `Teng`    | Engine transport delay, which is not supported                               | 0.0           |
$T_\mathrm{fload}$ | [s]       | `Tfload`  | Load limiter time constant                                                   | 3.0           |
$K_\mathrm{pload}$ | [p.u.]    | `Kpload`  | Load limiter proportional gain                                               | 2.0           |
$K_\mathrm{iload}$ | [p.u./s]  | `Kiload`  | Load limiter integral gain                                                   | 0.67          |
$L_\mathrm{dref}$  | [p.u.]    | `Ldref`   | Load limiter reference                                                       | 1.0           |
$D_\mathrm{m}$     | [p.u.]    | `Dm`      | Speed sensitivity coefficient                                                | 0.0           |
$R_\mathrm{open}$  | [p.u./s]  | `Ropen`   | Maximum valve opening rate                                                   | 0.1           |
$R_\mathrm{close}$ | [p.u./s]  | `Rclose`  | Maximum valve closing rate                                                   | -0.1          |
$K_\mathrm{imw}$   | [p.u./s]  | `Kimw`    | Supervisory load controller integral gain                                    | 0.0           |
$A_\mathrm{set}$   | [p.u./s]  | `Aset`    | Acceleration limiter setpoint                                                | 0.01          |
$K_A$              | [p.u.]    | `Ka`      | Acceleration limiter gain                                                    | 10.0          |
$T_A$              | [s]       | `Ta`      | Acceleration limiter time constant                                           | 0.1           |
$D_\mathrm{b}$     | [p.u.]    | `Db`      | Speed governor deadband                                                      | 0.0           |
$T_\mathrm{sa}$    | [s]       | `Tsa`     | Temperature detection lead time constant                                     | 4.0           |
$T_\mathrm{sb}$    | [s]       | `Tsb`     | Temperature detection lag time constant                                      | 5.0           |

### Parameter Validation

A valid GGOV1 parameter set must satisfy the following conditions:

```math
\begin{aligned}
  T^\mathrm{rate} &> 0 \\
  I_R &\in \{-2, -1, 0, 1\} \\
  R, D_\mathrm{b} &\ge 0 \\
  T_\mathrm{pelec}, T_\mathrm{dgov}, T_\mathrm{act}, T_B, T_C, T_\mathrm{fload}, T_A, T_\mathrm{sa}, T_\mathrm{sb} &\ge 0 \\
  T_\mathrm{eng} &= 0 \\
  K_\mathrm{pgov}, K_\mathrm{igov}, K_\mathrm{pload}, K_\mathrm{iload}, K_A &\ge 0 \\
  K_\mathrm{pload} + K_\mathrm{iload} &> 0 \\
  K_\mathrm{turb} &> 0 \\
  e^{\min} &\le e^{\max} \\
  V^{\min} &\le V^{\max} \\
  R_\mathrm{close} &< 0 < R_\mathrm{open}
\end{aligned}
```

### Model Derived Parameters

Let $\epsilon_T = 10^{-3}\ \mathrm{s}$. A time constant below $\epsilon_T$ is
raised to that floor in place, so every equation below uses the raised value:

```math
\begin{aligned}
  T_x &\leftarrow \text{max}(T_x, \epsilon_T), \quad x \in \{\mathrm{pelec}, \mathrm{dgov}, \mathrm{act}, B, \mathrm{fload}, A, \mathrm{sb}\} \\
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{10^6 T^\mathrm{rate}} \\
  (s_\mathrm{pe}, s_\mathrm{valve}, s_\mathrm{fuel}) &= \begin{cases}
    (1, 0, 0) & I_R = 1 \\
    (0, 0, 0) & I_R = 0 \\
    (0, 1, 0) & I_R = -1 \\
    (0, 0, 1) & I_R = -2
  \end{cases} \\
  s_\mathrm{meas} &= \begin{cases}
    1 & I_R = 1 \text{ or } K_\mathrm{imw} \ne 0 \\
    0 & \text{otherwise}
  \end{cases} \\
  s_A &= \begin{cases}
    1 & K_A > 0 \\
    0 & K_A = 0
  \end{cases} \\
  (k_\mathrm{gov}, s_\mathrm{gov}) &= \begin{cases}
    \left(\dfrac{K_\mathrm{igov}}{K_\mathrm{pgov}}, 0\right) & K_\mathrm{pgov} > 0 \\
    (0, 1) & K_\mathrm{pgov} = 0
  \end{cases} \\
  (k_\mathrm{load}, s_\mathrm{load}) &= \begin{cases}
    \left(\dfrac{K_\mathrm{iload}}{K_\mathrm{pload}}, 0\right) & K_\mathrm{pload} > 0 \\
    (0, 1) & K_\mathrm{pload} = 0
  \end{cases} \\
  D_\mathrm{exh} &= \text{min}(D_\mathrm{m}, 0) \\
  D_\mathrm{turb} &= \text{max}(D_\mathrm{m}, 0)
\end{aligned}
```

Multiplying by $k_\mathrm{base}$ converts a power from the system base to the
component base. $S^\mathrm{sys}$ is the system power base in VA.

## Model Ports

Name     | Port   | Init  | Description
---------|--------|-------|-------------------------------------------
`speed`  | Input  | Known | Machine speed deviation
`pelec`  | Input  | Known | Electrical power on system base
`pref`   | Input  | Known | Load reference on system base
`paux`   | Input  | Known | Auxiliary power on system base
`pmwset` | Input  | Known | Supervisory power reference on system base
`pmech`  | Output | Known | Mechanical power on system base

## Model Variables

### Internal Variables

#### Differential

Symbol                          | Units  | Description                                 | Note
--------------------------------|--------|---------------------------------------------|-------------------------------------------------------------------------
$P_\mathrm{elec}^\mathrm{meas}$ | [p.u.] | Measured electrical power                   | State 1 in Fig. 1
$x_D$                           | [p.u.] | Governor derivative state                   | State 2 in Fig. 1
$x_I$                           | [p.u.] | Governor integral state                     | State 3 in Fig. 1
$x_\mathrm{act}$                | [p.u.] | Valve stroke                                | State 4 in Fig. 1
$x_\mathrm{turb}$               | [p.u.] | Turbine lead-lag state                      | State 5 in Fig. 1 is $K_\mathrm{turb}(x_\mathrm{turb} - W_\mathrm{fnl})$
$x_\mathrm{temp}$               | [p.u.] | Temperature detection lead-lag state        | State 10 in Fig. 1
$x_\mathrm{load}$               | [p.u.] | Load limiter lag state                      | State 6 in Fig. 1
$x_\mathrm{ldint}$              | [p.u.] | Load limiter integral state                 | State 7 in Fig. 1
$x_\mathrm{mw}$                 | [p.u.] | Supervisory load control state              | State 8 in Fig. 1
$x_\mathrm{acc}$                | [p.u.] | Acceleration limiter speed lag state        | State 9 in Fig. 1
$x_\mathrm{fsr}$                | [p.u.] | Fuel command after the acceleration limiter |

#### Algebraic

Symbol           | Units  | Description                             | Note
-----------------|--------|-----------------------------------------|--------------------------
$e_G$            | [p.u.] | Limited governor error                  |
$f_\mathrm{srn}$ | [p.u.] | Governor fuel request                   |
$f_\mathrm{srt}$ | [p.u.] | Load limiter fuel request               |
$f_\mathrm{srd}$ | [p.u.] | Limited lesser of the two fuel requests |
$f_\mathrm{sr}$  | [p.u.] | Fuel command                            |
$P_\mathrm{m}$   | [p.u.] | Mechanical power on system base         | Published through `pmech`

### External Variables

#### Differential

None.

#### Algebraic

Symbol             | Units  | Description                                | Note
-------------------|--------|--------------------------------------------|---------------------
$\omega$           | [p.u.] | Machine speed deviation                    | Signal port `speed`
$P_\mathrm{elec}$  | [p.u.] | Electrical power on system base            | Signal port `pelec`
$P_\mathrm{ref}$   | [p.u.] | Load reference on system base              | Signal port `pref`
$P_\mathrm{aux}$   | [p.u.] | Auxiliary power on system base             | Signal port `paux`
$P_\mathrm{mwset}$ | [p.u.] | Supervisory power reference on system base | Signal port `pmwset`

## Model Equations

Smooth functions: [`antiwindup`](../../../CommonMath.md#antiwindup), [`clamp`](../../../CommonMath.md#clamp), [`deadband2`](../../../CommonMath.md#type-ii-deadband), [`leadlag`](../../../CommonMath.md#lead-lag), [`max`](../../../CommonMath.md#maximum), [`min`](../../../CommonMath.md#minimum).

Define the droop feedback $y_R$, the fuel flow $W_\mathrm{f}$, the exhaust
temperature $\theta_\mathrm{exh}$ with $\epsilon_\omega=0.01$, the error of the
load limiter $e_L$, and the rate of the acceleration limiter $f_A$:

```math
\begin{aligned}
  y_R &= s_\mathrm{pe}P_\mathrm{elec}^\mathrm{meas} + s_\mathrm{valve}x_\mathrm{act} + s_\mathrm{fuel}f_\mathrm{sr} \\
  W_\mathrm{f} &= x_\mathrm{act}(1 + s_\omega\omega) \\
  \theta_\mathrm{exh} &= W_\mathrm{f}\,\text{max}(1 + \omega, \epsilon_\omega)^{D_\mathrm{exh}} \\
  e_L &= \dfrac{1}{K_\mathrm{turb}}(L_\mathrm{dref} + k_\mathrm{base}P_\mathrm{aux}) + W_\mathrm{fnl} - x_\mathrm{load} \\
  f_A &= K_A A_\mathrm{set} - \dfrac{K_A}{T_A}(\omega - x_\mathrm{acc})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{P}_\mathrm{elec}^\mathrm{meas} + \dfrac{1}{T_\mathrm{pelec}}s_\mathrm{meas}(k_\mathrm{base}P_\mathrm{elec} - P_\mathrm{elec}^\mathrm{meas}) \\
  0 &= -\dot{x}_D + \dfrac{1}{T_\mathrm{dgov}}(e_G - x_D) \\
  0 &= -\dot{x}_I + k_\mathrm{gov}(f_\mathrm{sr} - x_I) + s_\mathrm{gov}K_\mathrm{igov}e_G \\
  0 &= -\dot{x}_\mathrm{act} + \text{clamp}\left(\dfrac{1}{T_\mathrm{act}}(f_\mathrm{sr} - x_\mathrm{act}); R_\mathrm{close}, R_\mathrm{open}\right) \\
  0 &= -\dot{x}_\mathrm{turb} + \dfrac{1}{T_B}(W_\mathrm{f} - x_\mathrm{turb}) \\
  0 &= -\dot{x}_\mathrm{temp} + \dfrac{1}{T_\mathrm{sb}}(\theta_\mathrm{exh} - x_\mathrm{temp}) \\
  0 &= -\dot{x}_\mathrm{load} + \dfrac{1}{T_\mathrm{fload}}(\text{leadlag}(\theta_\mathrm{exh}, x_\mathrm{temp}; T_\mathrm{sa}, T_\mathrm{sb}) - x_\mathrm{load}) \\
  0 &= -\dot{x}_\mathrm{ldint} + k_\mathrm{load}(f_\mathrm{sr} - x_\mathrm{ldint}) + s_\mathrm{load}K_\mathrm{iload}e_L \\
  0 &= -\dot{x}_\mathrm{mw} + \text{antiwindup}(x_\mathrm{mw}, K_\mathrm{imw}(k_\mathrm{base}P_\mathrm{mwset} - P_\mathrm{elec}^\mathrm{meas}); -1.1R, 1.1R) \\
  0 &= -\dot{x}_\mathrm{acc} + \dfrac{1}{T_A}s_A(\omega - x_\mathrm{acc}) \\
  0 &= -\dot{x}_\mathrm{fsr} + s_A\,\text{min}\left(\dfrac{1}{\epsilon_T}(f_\mathrm{srd} - x_\mathrm{fsr}), f_A\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_G + \text{clamp}(\text{deadband2}(k_\mathrm{base}(P_\mathrm{ref} + P_\mathrm{aux}) + x_\mathrm{mw} - \omega - Ry_R; -D_\mathrm{b}, D_\mathrm{b}); e^{\min}, e^{\max}) \\
  0 &= -f_\mathrm{srn} + K_\mathrm{pgov}e_G + x_I + \dfrac{K_\mathrm{dgov}}{T_\mathrm{dgov}}(e_G - x_D) \\
  0 &= -f_\mathrm{srt} + K_\mathrm{pload}e_L + x_\mathrm{ldint} \\
  0 &= -f_\mathrm{srd} + \text{clamp}(\text{min}(f_\mathrm{srn}, f_\mathrm{srt}); V^{\min}, V^{\max}) \\
  0 &= -f_\mathrm{sr} + \text{clamp}(s_A x_\mathrm{fsr} + (1 - s_A)f_\mathrm{srd}; V^{\min}, V^{\max}) \\
  0 &= -P_\mathrm{m} + \dfrac{1}{k_\mathrm{base}}\left[K_\mathrm{turb}(\text{leadlag}(W_\mathrm{f}, x_\mathrm{turb}; T_C, T_B) - W_\mathrm{fnl}) - D_\mathrm{turb}\omega\right]
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  \omega &\leftarrow \text{machine speed deviation} \\
  P_\mathrm{elec} &\leftarrow \text{electrical power on system base} \\
  P_\mathrm{ref} &\leftarrow \text{load reference on system base} \\
  P_\mathrm{aux} &\leftarrow \text{auxiliary power on system base} \\
  P_\mathrm{mwset} &\leftarrow \text{supervisory power reference on system base} \\
  P_\mathrm{m} &\leftarrow \text{mechanical power on system base}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero. `inverseClamp` inverts the smooth
[`clamp`](../../../CommonMath.md#clamp) and is zero here for equal rate limits.

```math
\begin{aligned}
  P_\mathrm{elec}^\mathrm{meas} &\leftarrow k_\mathrm{base}P_\mathrm{elec} \\
  W_\mathrm{f}, x_\mathrm{turb} &\leftarrow \dfrac{1}{K_\mathrm{turb}}(k_\mathrm{base}P_\mathrm{m} + D_\mathrm{turb}\omega) + W_\mathrm{fnl} \\
  x_\mathrm{act} &\leftarrow \dfrac{1}{1 + s_\omega\omega}W_\mathrm{f} \\
  f_\mathrm{sr}, x_I, x_\mathrm{ldint} &\leftarrow x_\mathrm{act} + T_\mathrm{act}\,\text{inverseClamp}(0; R_\mathrm{close}, R_\mathrm{open}) \\
  x_\mathrm{temp}, x_\mathrm{load} &\leftarrow \theta_\mathrm{exh} \\
  x_\mathrm{mw} &\leftarrow 0 \\
  x_\mathrm{acc} &\leftarrow \omega \\
  e_G, x_D &\leftarrow \text{clamp}(\text{deadband2}(k_\mathrm{base}(P_\mathrm{ref} + P_\mathrm{aux}) - \omega - Ry_R; -D_\mathrm{b}, D_\mathrm{b}); e^{\min}, e^{\max}) \\
  f_\mathrm{srn} &\leftarrow K_\mathrm{pgov}e_G + x_I \\
  f_\mathrm{srt} &\leftarrow K_\mathrm{pload}e_L + x_\mathrm{ldint} \\
  f_\mathrm{srd}, x_\mathrm{fsr} &\leftarrow \text{clamp}(\text{min}(f_\mathrm{srn}, f_\mathrm{srt}); V^{\min}, V^{\max})
\end{aligned}
```

Initialization rejects values that do not satisfy

```math
\begin{aligned}
  f_\mathrm{sr} &= \text{clamp}(f_\mathrm{srd}; V^{\min}, V^{\max}) \\
  s_\mathrm{gov}K_\mathrm{igov}e_G &= 0 \\
  s_\mathrm{load}K_\mathrm{iload}e_L &= 0 \\
  K_\mathrm{imw}(k_\mathrm{base}P_\mathrm{mwset} - P_\mathrm{elec}^\mathrm{meas}) &= 0 \\
  s_A\,\text{min}(0, K_A A_\mathrm{set}) &= 0
\end{aligned}
```

## Monitors

Monitor         | Units  | Description                                 | Note
----------------|--------|---------------------------------------------|--------------------------------
`pmech`         | [p.u.] | Mechanical power on system base             | $P_\mathrm{m}$
`pelec_meas`    | [p.u.] | Measured electrical power on component base | $P_\mathrm{elec}^\mathrm{meas}$
`xd`            | [p.u.] | Governor derivative state                   | $x_D$
`xi`            | [p.u.] | Governor integral state                     | $x_I$
`valve`         | [p.u.] | Valve stroke                                | $x_\mathrm{act}$
`turbine_ll`    | [p.u.] | Turbine lead-lag state                      | $x_\mathrm{turb}$
`load_limiter`  | [p.u.] | Load limiter lag state                      | $x_\mathrm{load}$
`load_int`      | [p.u.] | Load limiter integral state                 | $x_\mathrm{ldint}$
`mw_control`    | [p.u.] | Supervisory load control state              | $x_\mathrm{mw}$
`accel_control` | [p.u.] | Acceleration limiter speed lag state        | $x_\mathrm{acc}$
`temp_ll`       | [p.u.] | Temperature detection lead-lag state        | $x_\mathrm{temp}$
`fsrn`          | [p.u.] | Governor fuel request                       | $f_\mathrm{srn}$
`fsrt`          | [p.u.] | Load limiter fuel request                   | $f_\mathrm{srt}$
`fsr`           | [p.u.] | Fuel command                                | $f_\mathrm{sr}$
