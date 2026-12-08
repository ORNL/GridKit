# GGOV1

GGOV1 is a general governor-turbine model with PID speed control, selectable
droop feedback, supervisory load control, load and acceleration limiters,
actuator rate limits, and turbine lead-lag dynamics.

> [!WARNING]
> GridKit does not yet apply the associated generator's Governor Response Limits
> modes `Down Only` and `Fixed` to GGOV1. Normal response is always used.

## Notes

- PowerWorld delays the turbine path by $T_\mathrm{eng}$; GridKit requires
  $T_\mathrm{eng}=0$.
- PowerWorld's acceleration limiter adds $K_A\Delta t$ times the acceleration
  error to the previous time step's $f_\mathrm{sr}$; GridKit bounds by $f_A$ the
  rate of $x_\mathrm{fsr}$, which follows $f_\mathrm{srd}$ with a lag of
  $\epsilon_T$.
- The GGOV1D-only `dbL`/`dbH` speed deadband is not part of GGOV1.

## Block Diagram

![](../../../../../docs/Figures/PhasorDynamics/GGOV1_diagram.png)

Figure 1: Governor GGOV1 model. Figure courtesy of [PowerWorld](https://www.powerworld.com/WebHelp/)

## Model Parameters

Symbol             | Units      | JSON      | Description                                | Typical Value | Note
-------------------|------------|-----------|--------------------------------------------|---------------|-----------------------------------------------------
$T^\mathrm{rate}$  | [MW]       | `Trate`   | Turbine rating                             | Required      |
$I_R$              | [integer]  | `Rselect` | Droop feedback selector                    | 1             | 1 electrical power, -1 valve stroke, -2 fuel command, 0 none
$s_\omega$         | [boolean]  | `Flag`    | Fuel flow proportional to speed            | `true`        |
$R$                | [p.u.]     | `R`       | Permanent droop                            | 0.04          | Source label: `r`
$T_\mathrm{pelec}$ | [sec]      | `Tpelec`  | Electrical power measurement time constant | 1.0           |
$e^{\max}$         | [p.u.]     | `Maxerr`  | Maximum governor error                     | 0.05          | Source label: `maxerr`
$e^{\min}$         | [p.u.]     | `Minerr`  | Minimum governor error                     | -0.05         | Source label: `minerr`
$K_\mathrm{pgov}$  | [p.u.]     | `Kpgov`   | Governor proportional gain                 | 10.0          |
$K_\mathrm{igov}$  | [p.u./sec] | `Kigov`   | Governor integral gain                     | 2.0           |
$K_\mathrm{dgov}$  | [p.u.]     | `Kdgov`   | Governor derivative gain                   | 0.0           |
$T_\mathrm{dgov}$  | [sec]      | `Tdgov`   | Governor derivative time constant          | 1.0           |
$V^{\max}$         | [p.u.]     | `Vmax`    | Maximum fuel command                       | 1.0           |
$V^{\min}$         | [p.u.]     | `Vmin`    | Minimum fuel command                       | 0.15          |
$T_\mathrm{act}$   | [sec]      | `Tact`    | Actuator time constant                     | 0.5           |
$K_\mathrm{turb}$  | [p.u.]     | `Kturb`   | Turbine gain                               | 1.5           |
$W_\mathrm{fnl}$   | [p.u.]     | `Wfnl`    | No-load fuel flow                          | 0.2           |
$T_B$              | [sec]      | `Tb`      | Turbine lag time constant                  | 0.1           |
$T_C$              | [sec]      | `Tc`      | Turbine lead time constant                 | 0.0           |
$T_\mathrm{eng}$   | [sec]      | `Teng`    | Engine transport delay                     | 0.0           |
$T_\mathrm{fload}$ | [sec]      | `Tfload`  | Load limiter time constant                 | 3.0           |
$K_\mathrm{pload}$ | [p.u.]     | `Kpload`  | Load limiter proportional gain             | 2.0           |
$K_\mathrm{iload}$ | [p.u./sec] | `Kiload`  | Load limiter integral gain                 | 0.67          |
$L_\mathrm{dref}$  | [p.u.]     | `Ldref`   | Load limiter reference                     | 1.0           |
$D_\mathrm{m}$     | [p.u.]     | `Dm`      | Speed sensitivity coefficient              | 0.0           |
$R_\mathrm{open}$  | [p.u./sec] | `Ropen`   | Maximum valve opening rate                 | 0.1           |
$R_\mathrm{close}$ | [p.u./sec] | `Rclose`  | Maximum valve closing rate                 | -0.1          |
$K_\mathrm{imw}$   | [p.u./sec] | `Kimw`    | Supervisory load controller integral gain  | 0.0           |
$A_\mathrm{set}$   | [p.u./sec] | `Aset`    | Acceleration limiter setpoint              | 0.01          | Source label: `aset`
$K_A$              | [p.u.]     | `Ka`      | Acceleration limiter gain                  | 10.0          |
$T_A$              | [sec]      | `Ta`      | Acceleration limiter time constant         | 0.1           |
$D_\mathrm{b}$     | [p.u.]     | `Db`      | Speed governor deadband                    | 0.0           |
$T_\mathrm{sa}$    | [sec]      | `Tsa`     | Temperature detection lead time constant   | 4.0           |
$T_\mathrm{sb}$    | [sec]      | `Tsb`     | Temperature detection lag time constant    | 5.0           |

### Parameter Validation

A valid GGOV1 parameter set must satisfy the following conditions:

```math
\begin{aligned}
  T^\mathrm{rate} &> 0 \\
  I_R &\in \{-2,-1,0,1\} \\
  R &\ge 0 \\
  K_\mathrm{pgov},K_\mathrm{igov},K_\mathrm{pload},K_\mathrm{iload} &\ge 0 \\
  K_\mathrm{turb} &> 0 \\
  T_C,T_\mathrm{sa} &\ge 0 \\
  T_\mathrm{eng} &= 0 \\
  K_A &\ge 0 \\
  e^{\min} &\le e^{\max} \\
  V^{\min} &\le V^{\max} \\
  R_\mathrm{close} &< 0 < R_\mathrm{open} \\
  D_\mathrm{b} &\ge 0
\end{aligned}
```

### Model Derived Parameters

Let $\epsilon_T=10^{-3}\ \mathrm{sec}$ and $\epsilon_\omega=0.01$. A time
constant below $\epsilon_T$ is raised to that floor in place, so every equation
below uses the raised value:

```math
\begin{aligned}
  T_x &\leftarrow \max(T_x,\epsilon_T), && x\in\{\mathrm{pelec},\mathrm{dgov},\mathrm{act},B,\mathrm{fload},A,\mathrm{sb}\} \\
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{10^6\,T^\mathrm{rate}} \\
  (s_\mathrm{pe},s_\mathrm{valve},s_\mathrm{fuel}) &=
    \begin{cases}
      (1,0,0) & I_R = 1 \\
      (0,1,0) & I_R = -1 \\
      (0,0,1) & I_R = -2 \\
      (0,0,0) & I_R = 0
    \end{cases} \\
  s_\mathrm{meas} &=
    \begin{cases}
      1 & I_R = 1 \lor K_\mathrm{imw} \ne 0 \\
      0 & \text{otherwise}
    \end{cases} \\
  s_A &=
    \begin{cases}
      1 & K_A > 0 \\
      0 & K_A = 0
    \end{cases} \\
  (k_\mathrm{gov},s_\mathrm{gov}) &=
    \begin{cases}
      (K_\mathrm{igov}/K_\mathrm{pgov},0) & K_\mathrm{pgov} > 0 \\
      (0,1) & K_\mathrm{pgov} = 0
    \end{cases} \\
  (k_\mathrm{load},s_\mathrm{load}) &=
    \begin{cases}
      (K_\mathrm{iload}/K_\mathrm{pload},0) & K_\mathrm{pload} > 0 \\
      (0,1) & K_\mathrm{pload} = 0
    \end{cases} \\
  D_\mathrm{exh} &= \min(D_\mathrm{m},0) \\
  D_\mathrm{turb} &= \max(D_\mathrm{m},0)
\end{aligned}
```

Multiplying by $k_\mathrm{base}$ converts system base to component base;
$S^\mathrm{sys}$ is the system power base in VA.

## Model Ports

Name     | Port   | Init    | Description
---------|--------|---------|------------
`speed`  | Input  | Known   | Machine speed deviation
`pelec`  | Input  | Known   | Electrical active power
`pref`   | Input  | Unknown | Load reference
`paux`   | Input  | Known   | Auxiliary reference
`pmwset` | Input  | Unknown | Supervisory power reference
`pmech`  | Output | Known   | Mechanical power output

## Model Variables

### Internal Variables

#### Differential

Symbol                          | Units  | Description                                     | Note
--------------------------------|--------|-------------------------------------------------|---------------------------------------------------------------
$P_\mathrm{elec}^\mathrm{meas}$ | [p.u.] | Measured electrical power                       | State 1 in Fig. 1
$x_D$                           | [p.u.] | Governor derivative state                       | State 2 in Fig. 1
$x_I$                           | [p.u.] | Governor integral state                         | State 3 in Fig. 1
$x_\mathrm{act}$                | [p.u.] | Valve stroke                                    | State 4 in Fig. 1
$x_\mathrm{turb}$               | [p.u.] | Turbine lead-lag state                          | State 5 in Fig. 1 is $K_\mathrm{turb}(x_\mathrm{turb}-W_\mathrm{fnl})$
$x_\mathrm{temp}$               | [p.u.] | Temperature detection lead-lag state            | State 10 in Fig. 1
$x_\mathrm{load}$               | [p.u.] | Load limiter lag state                          | State 6 in Fig. 1
$x_\mathrm{ldint}$              | [p.u.] | Load limiter integral state                     | State 7 in Fig. 1
$x_\mathrm{mw}$                 | [p.u.] | Supervisory load control state                  | State 8 in Fig. 1
$x_\mathrm{acc}$                | [p.u.] | Acceleration limiter speed lag state            | State 9 in Fig. 1
$x_\mathrm{fsr}$                | [p.u.] | Fuel command after the acceleration limiter     |

#### Algebraic

Symbol           | Units  | Description                                              | Note
-----------------|--------|----------------------------------------------------------|---------------------
$e_G$            | [p.u.] | Limited governor error                                   |
$f_\mathrm{srn}$ | [p.u.] | Governor fuel request                                    | Source label: `fsrn`
$f_\mathrm{srt}$ | [p.u.] | Load limiter fuel request                                | Source label: `fsrt`
$f_\mathrm{srd}$ | [p.u.] | Limited lesser of the governor and load limiter requests |
$f_\mathrm{sr}$  | [p.u.] | Fuel command                                             | Source label: `fsr`
$P_\mathrm{m}$   | [p.u.] | Mechanical power                                         | System base

### External Variables

#### Differential

None.

#### Algebraic

Symbol             | Units  | Description                 | Note
-------------------|--------|-----------------------------|------------------------------------
$\omega$           | [p.u.] | Machine speed deviation     | Signal port `speed`
$P_\mathrm{elec}$  | [p.u.] | Electrical active power     | Signal port `pelec`; system base
$P_\mathrm{ref}$   | [p.u.] | Load reference              | Signal port `pref`; system base
$P_\mathrm{aux}$   | [p.u.] | Auxiliary reference         | Signal port `paux`; system base
$P_\mathrm{mwset}$ | [p.u.] | Supervisory power reference | Signal port `pmwset`; system base

## Model Equations

Smooth functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum).

Define the droop feedback $y_R$, fuel flow $W_\mathrm{f}$, exhaust temperature
$\theta_\mathrm{exh}$ and its measurement $\theta_\mathrm{exh}^\mathrm{meas}$,
load limiter error $e_L$, acceleration limiter rate $f_A$, and fuel command
rate $f_\mathrm{fsr}$:

```math
\begin{aligned}
  y_R &= s_\mathrm{pe}P_\mathrm{elec}^\mathrm{meas} + s_\mathrm{valve}x_\mathrm{act} + s_\mathrm{fuel}f_\mathrm{sr} \\
  W_\mathrm{f} &= x_\mathrm{act}(1 + s_\omega\omega) \\
  \theta_\mathrm{exh} &= W_\mathrm{f}\,\text{max}(1 + \omega, \epsilon_\omega)^{D_\mathrm{exh}} \\
  \theta_\mathrm{exh}^\mathrm{meas} &= x_\mathrm{temp} + \dfrac{T_\mathrm{sa}}{T_\mathrm{sb}}(\theta_\mathrm{exh} - x_\mathrm{temp}) \\
  e_L &= \dfrac{1}{K_\mathrm{turb}}(L_\mathrm{dref} + k_\mathrm{base}P_\mathrm{aux}) + W_\mathrm{fnl} - x_\mathrm{load} \\
  f_A &= K_A A_\mathrm{set} - \dfrac{K_A}{T_A}(\omega - x_\mathrm{acc}) \\
  f_\mathrm{fsr} &= \text{min}\left(\dfrac{1}{\epsilon_T}(f_\mathrm{srd} - x_\mathrm{fsr}), f_A\right)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{P}_\mathrm{elec}^\mathrm{meas} + \dfrac{1}{T_\mathrm{pelec}}s_\mathrm{meas}(k_\mathrm{base}P_\mathrm{elec} - P_\mathrm{elec}^\mathrm{meas}) \\
  0 &= -\dot{x}_D + \dfrac{1}{T_\mathrm{dgov}}(e_G - x_D) \\
  0 &= -\dot{x}_I + k_\mathrm{gov}(f_\mathrm{sr} - x_I) + s_\mathrm{gov}K_\mathrm{igov}e_G \\
  0 &= -\dot{x}_\mathrm{act} + \text{clamp}\left(\dfrac{1}{T_\mathrm{act}}(f_\mathrm{sr} - x_\mathrm{act});\,R_\mathrm{close},R_\mathrm{open}\right) \\
  0 &= -\dot{x}_\mathrm{turb} + \dfrac{1}{T_B}(W_\mathrm{f} - x_\mathrm{turb}) \\
  0 &= -\dot{x}_\mathrm{temp} + \dfrac{1}{T_\mathrm{sb}}(\theta_\mathrm{exh} - x_\mathrm{temp}) \\
  0 &= -\dot{x}_\mathrm{load} + \dfrac{1}{T_\mathrm{fload}}(\theta_\mathrm{exh}^\mathrm{meas} - x_\mathrm{load}) \\
  0 &= -\dot{x}_\mathrm{ldint} + k_\mathrm{load}(f_\mathrm{sr} - x_\mathrm{ldint}) + s_\mathrm{load}K_\mathrm{iload}e_L \\
  0 &= -\dot{x}_\mathrm{mw} + \text{antiwindup}(x_\mathrm{mw},K_\mathrm{imw}(k_\mathrm{base}P_\mathrm{mwset} - P_\mathrm{elec}^\mathrm{meas});\,-1.1R,1.1R) \\
  0 &= -\dot{x}_\mathrm{acc} + \dfrac{1}{T_A}s_A(\omega - x_\mathrm{acc}) \\
  0 &= -\dot{x}_\mathrm{fsr} + s_A f_\mathrm{fsr}
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_G + \text{clamp}(\text{deadband2}(k_\mathrm{base}P_\mathrm{ref} + x_\mathrm{mw} - \omega - Ry_R;\,-D_\mathrm{b},D_\mathrm{b});\,e^{\min},e^{\max}) \\
  0 &= -f_\mathrm{srn} + K_\mathrm{pgov}e_G + x_I + \dfrac{K_\mathrm{dgov}}{T_\mathrm{dgov}}(e_G - x_D) \\
  0 &= -f_\mathrm{srt} + K_\mathrm{pload}e_L + x_\mathrm{ldint} \\
  0 &= -f_\mathrm{srd} + \text{clamp}(\text{min}(f_\mathrm{srn},f_\mathrm{srt});\,V^{\min},V^{\max}) \\
  0 &= -f_\mathrm{sr} + \text{clamp}(s_A x_\mathrm{fsr} + (1 - s_A)f_\mathrm{srd};\,V^{\min},V^{\max}) \\
  0 &= -k_\mathrm{base}P_\mathrm{m} + K_\mathrm{turb}\left(x_\mathrm{turb} + \dfrac{T_C}{T_B}(W_\mathrm{f} - x_\mathrm{turb}) - W_\mathrm{fnl}\right) - D_\mathrm{turb}\omega
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  \omega &\leftarrow \text{machine speed deviation} \\
  P_\mathrm{elec} &\leftarrow \text{machine electrical power on system base} \\
  P_\mathrm{m} &\leftarrow \text{machine mechanical power on system base} \\
  P_\mathrm{aux} &\leftarrow \text{auxiliary reference on system base}
\end{aligned}
```

### Internal Initialization

All internal derivatives are set to zero.

```math
\begin{aligned}
  P_\mathrm{elec}^\mathrm{meas} &\leftarrow k_\mathrm{base}P_\mathrm{elec} \\
  x_\mathrm{acc} &\leftarrow \omega \\
  W_\mathrm{f} &\leftarrow \dfrac{1}{K_\mathrm{turb}}(k_\mathrm{base}P_\mathrm{m} + D_\mathrm{turb}\omega) + W_\mathrm{fnl} \\
  x_\mathrm{turb} &\leftarrow W_\mathrm{f} \\
  x_\mathrm{act} &\leftarrow \dfrac{1}{1 + s_\omega\omega}W_\mathrm{f} \\
  f_\mathrm{sr},f_\mathrm{srd},f_\mathrm{srn},x_I,x_\mathrm{fsr},x_\mathrm{ldint} &\leftarrow x_\mathrm{act} \\
  e_G,x_D,x_\mathrm{mw} &\leftarrow 0 \\
  x_\mathrm{temp},x_\mathrm{load} &\leftarrow \theta_\mathrm{exh} \\
  f_\mathrm{srt} &\leftarrow K_\mathrm{pload}e_L + x_\mathrm{ldint}
\end{aligned}
```

These values require $e^{\min}\le 0\le e^{\max}$,
$V^{\min}\le f_\mathrm{sr}\le V^{\max}$, $K_\mathrm{pload}e_L\ge 0$,
$s_\mathrm{load}K_\mathrm{iload}e_L=0$, and $s_A A_\mathrm{set}\ge 0$.

### Output Initialization

```math
\begin{aligned}
  P_\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}(\omega + Ry_R) \\
  P_\mathrm{mwset} &\leftarrow P_\mathrm{elec}
\end{aligned}
```

## Monitors

Monitor | Units  | Description             | Note
--------|--------|-------------------------|----------------------------
`pmech` | [p.u.] | Mechanical power output | $P_\mathrm{m}$; system base
