# GGOV2

GGOV2 is a general governor-turbine model with electrical-power measurement,
speed/load reference selection, proportional-integral-derivative governor
control, load limiting from the exhaust temperature, acceleration limiting,
actuator rate limits, turbine lead-lag dynamics, and optional damping. It is
GGOV1 with a frequency-dependent upper valve limit.

## Notes

- Internal control, valve-stroke and turbine-power quantities are on the
  turbine rating unless otherwise stated.
- `Plim1` to `Plim10` are valve positions that replace `Vmax` below their
  threshold frequency. The limit in effect moves at the rate `Prate`.
- The thresholds must decrease and end at the first zero.
- The state numbers are those of the GGOV1 figure.
- The smooth deadbands and the limits in speed units are evaluated on the
  system frequency base $f^\mathrm{sys}$.
- The transport delay `Teng` of the engine is not modeled and must be zero.
- `Rup` and `Rdown` are not used, as in PowerWorld.
- The acceleration control of the GGOV1 figure adds $K_A \Delta t$ times its
  error to the fuel demand of the previous time step. The model replaces the
  time step by a tracking lag with $T_A$, which limits the rate of
  $f_\mathrm{sr}$ to the same $K_A(A_\mathrm{set} - a)$.
- With $K_\mathrm{pgov} = 0$ or $K_\mathrm{pload} = 0$ the controller is a
  plain integrator. The load integrator is then drawn back above 1 by its
  excess.
- $K_\mathrm{pload} = K_\mathrm{iload} = 0$ disables the load limiter.
- `pref` is a speed/load reference: at zero speed deviation it equals $R$ times
  the selected feedback.

## Block Diagram

![GGOV2 governor block diagram](../../../../../docs/Figures/PhasorDynamics/GGOV2/diagram.png)

Figure 1: GGOV2 governor model. Figure courtesy of the
[PowerWorld GGOV2 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20GGOV2.htm).

## Model Parameters

Symbol                  | Units     | JSON      | Description                                     | Typical Value | Note
------------------------|-----------|-----------|-------------------------------------------------|---------------|-----------------------------------------------------------------------
$P^\mathrm{rate}$       | [MW]      | `Trate`   | Turbine-rating power base                       | 100.0         | Required
$I_R$                   | [integer] | `Rselect` | Droop feedback selector                         | 1             | 1 electrical power; 0 none; -1 valve stroke; -2 governor output
$s_\mathrm{flag}$       | [integer] | `Flag`    | Turbine-speed multiplier selector               | 1             | 1 fuel flow proportional to $1 + \omega$; 0 independent of speed
$R$                     | [p.u.]    | `R`       | Permanent droop                                 | 0.04          |
$T_\mathrm{pelec}$      | [s]       | `Tpelec`  | Electrical-power measurement time constant      | 1.0           |
$e^{\max}$              | [p.u.]    | `Maxerr`  | Upper limit on the governor error               | 0.05          |
$e^{\min}$              | [p.u.]    | `Minerr`  | Lower limit on the governor error               | -0.05         |
$K_\mathrm{pgov}$       | [p.u.]    | `Kpgov`   | Governor proportional gain                      | 10.0          |
$K_\mathrm{igov}$       | [p.u./s]  | `Kigov`   | Governor integral gain                          | 2.0           |
$K_\mathrm{dgov}$       | [s]       | `Kdgov`   | Governor derivative gain                        | 0.0           |
$T_\mathrm{dgov}$       | [s]       | `Tdgov`   | Governor derivative time constant               | 1.0           |
$V^{\max}$              | [p.u.]    | `Vmax`    | Maximum governor output before actuator         | 1.0           |
$V^{\min}$              | [p.u.]    | `Vmin`    | Minimum governor output before actuator         | 0.15          |
$T_\mathrm{act}$        | [s]       | `Tact`    | Turbine actuator time constant                  | 0.5           |
$K_\mathrm{turb}$       | [p.u.]    | `Kturb`   | Turbine gain                                    | 1.5           |
$W_\mathrm{fnl}$        | [p.u.]    | `Wfnl`    | No-load fuel flow                               | 0.2           |
$T_B$                   | [s]       | `Tb`      | Turbine lead-lag denominator time constant      | 0.1           |
$T_C$                   | [s]       | `Tc`      | Turbine lead-lag numerator time constant        | 0.0           |
$T_\mathrm{eng}$        | [s]       | `Teng`    | Engine transport delay                          | 0.0           | Nonzero values are rejected
$T_\mathrm{fload}$      | [s]       | `Tfload`  | Load-limiter lag time constant                  | 3.0           |
$K_\mathrm{pload}$      | [p.u.]    | `Kpload`  | Load-limiter proportional gain                  | 2.0           |
$K_\mathrm{iload}$      | [p.u./s]  | `Kiload`  | Load-limiter integral gain                      | 0.67          |
$L_\mathrm{dref}$       | [p.u.]    | `Ldref`   | Load reference                                  | 1.0           | Used when `ldref` is unattached
$D_\mathrm{m}$          | [p.u.]    | `Dm`      | Speed sensitivity coefficient                   | 0.0           | Positive: power damping; negative: exponent of the exhaust temperature
$R_\mathrm{open}$       | [p.u./s]  | `Ropen`   | Maximum actuator opening rate                   | 0.1           |
$R_\mathrm{close}$      | [p.u./s]  | `Rclose`  | Maximum actuator closing rate                   | -0.1          |
$K_\mathrm{imw}$        | [p.u./s]  | `Kimw`    | Supervisory load-control integral gain          | 0.0           |
$A_\mathrm{set}$        | [p.u./s]  | `Aset`    | Acceleration-control reference                  | 0.01          |
$K_A$                   | [p.u.]    | `Ka`      | Acceleration-control gain                       | 10.0          | 0 disables the acceleration control
$T_A$                   | [s]       | `Ta`      | Acceleration-control time constant              | 0.1           |
$D_B$                   | [p.u.]    | `Db`      | Governor error deadband half-width              | 0.0           |
$T_\mathrm{sa}$         | [s]       | `Tsa`     | Temperature-detection numerator time constant   | 4.0           |
$T_\mathrm{sb}$         | [s]       | `Tsb`     | Temperature-detection denominator time constant | 5.0           |
$R_\mathrm{up}$         | [p.u./s]  | `Rup`     | Upward ramp of the load limit                   | 99.0          | Not used
$R_\mathrm{down}$       | [p.u./s]  | `Rdown`   | Downward ramp of the load limit                 | -99.0         | Not used
$R_\mathrm{P}$          | [p.u./s]  | `Prate`   | Ramp rate of the frequency-dependent limit      | 0.017         |
$F_\mathrm{lim}^{(1)}$  | [Hz]      | `Flim1`   | Frequency threshold 1                           | 59.0          | 0 disables the threshold
$P_\mathrm{lim}^{(1)}$  | [p.u.]    | `Plim1`   | Limit below threshold 1                         | 0.8325        | Replaces $V^{\max}$
$F_\mathrm{lim}^{(2)}$  | [Hz]      | `Flim2`   | Frequency threshold 2                           | 0.0           |
$P_\mathrm{lim}^{(2)}$  | [p.u.]    | `Plim2`   | Limit below threshold 2                         | 0.0           |
$F_\mathrm{lim}^{(3)}$  | [Hz]      | `Flim3`   | Frequency threshold 3                           | 0.0           |
$P_\mathrm{lim}^{(3)}$  | [p.u.]    | `Plim3`   | Limit below threshold 3                         | 0.0           |
$F_\mathrm{lim}^{(4)}$  | [Hz]      | `Flim4`   | Frequency threshold 4                           | 0.0           |
$P_\mathrm{lim}^{(4)}$  | [p.u.]    | `Plim4`   | Limit below threshold 4                         | 0.0           |
$F_\mathrm{lim}^{(5)}$  | [Hz]      | `Flim5`   | Frequency threshold 5                           | 0.0           |
$P_\mathrm{lim}^{(5)}$  | [p.u.]    | `Plim5`   | Limit below threshold 5                         | 0.0           |
$F_\mathrm{lim}^{(6)}$  | [Hz]      | `Flim6`   | Frequency threshold 6                           | 0.0           |
$P_\mathrm{lim}^{(6)}$  | [p.u.]    | `Plim6`   | Limit below threshold 6                         | 0.0           |
$F_\mathrm{lim}^{(7)}$  | [Hz]      | `Flim7`   | Frequency threshold 7                           | 0.0           |
$P_\mathrm{lim}^{(7)}$  | [p.u.]    | `Plim7`   | Limit below threshold 7                         | 0.0           |
$F_\mathrm{lim}^{(8)}$  | [Hz]      | `Flim8`   | Frequency threshold 8                           | 0.0           |
$P_\mathrm{lim}^{(8)}$  | [p.u.]    | `Plim8`   | Limit below threshold 8                         | 0.0           |
$F_\mathrm{lim}^{(9)}$  | [Hz]      | `Flim9`   | Frequency threshold 9                           | 0.0           |
$P_\mathrm{lim}^{(9)}$  | [p.u.]    | `Plim9`   | Limit below threshold 9                         | 0.0           |
$F_\mathrm{lim}^{(10)}$ | [Hz]      | `Flim10`  | Frequency threshold 10                          | 0.0           |
$P_\mathrm{lim}^{(10)}$ | [p.u.]    | `Plim10`  | Limit below threshold 10                        | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{pelec}, T_\mathrm{dgov}, T_\mathrm{act}, T_B, T_\mathrm{fload}, T_A, T_\mathrm{sb}\} \\
  P^\mathrm{rate} &> 0 \\
  R, K_\mathrm{pgov}, K_\mathrm{igov}, K_\mathrm{dgov}, T_C, K_\mathrm{pload}, K_\mathrm{iload}, K_\mathrm{imw}, K_A, D_B, T_\mathrm{sa}, F_\mathrm{lim}^{(1)}, F_\mathrm{lim}^{(2)}, F_\mathrm{lim}^{(3)}, F_\mathrm{lim}^{(4)}, F_\mathrm{lim}^{(5)}, F_\mathrm{lim}^{(6)}, F_\mathrm{lim}^{(7)}, F_\mathrm{lim}^{(8)}, F_\mathrm{lim}^{(9)}, F_\mathrm{lim}^{(10)} &\ge 0 \\
  I_R &\in \{-2, -1, 0, 1\} \\
  s_\mathrm{flag} &\in \{0, 1\} \\
  e^{\min} &< 0 < e^{\max} \\
  K_\mathrm{pgov} + K_\mathrm{igov} &> 0 \\
  V^{\min} &< V^{\max} \\
  R_\mathrm{close} &< 0 < R_\mathrm{open} \\
  K_\mathrm{turb} &> 0 \\
  T_B &> \epsilon_T \quad \text{when } T_C \ne 0 \\
  T_\mathrm{sb} &> \epsilon_T \quad \text{when } T_\mathrm{sa} \ne 0 \\
  T_\mathrm{eng} &= 0 \\
  A_\mathrm{set} &> 0 \quad \text{when } K_A > 0 \\
  R_\mathrm{P} &> 0 \quad \text{when } F_\mathrm{lim}^{(1)} > 0 \\
  F_\mathrm{lim}^{(k+1)} &< F_\mathrm{lim}^{(k)} \quad \text{or} \quad F_\mathrm{lim}^{(k+1)} = 0 \\
  P_\mathrm{lim}^{(k)} &> V^{\min} \quad \text{when } F_\mathrm{lim}^{(k)} > 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{P^\mathrm{rate}} \\
  r_G &= \begin{cases} \dfrac{K_\mathrm{igov}}{K_\mathrm{pgov}} & K_\mathrm{pgov} > 0 \\
  0 & K_\mathrm{pgov} = 0 \end{cases} \\
  k_G &= \begin{cases} 0 & K_\mathrm{pgov} > 0 \\
  K_\mathrm{igov} & K_\mathrm{pgov} = 0 \end{cases} \\
  r_L &= \begin{cases} \dfrac{K_\mathrm{iload}}{K_\mathrm{pload}} & K_\mathrm{pload} > 0 \\
  0 & K_\mathrm{pload} = 0 \end{cases} \\
  k_L &= \begin{cases} 0 & K_\mathrm{pload} > 0 \\
  K_\mathrm{iload} & K_\mathrm{pload} = 0 \end{cases} \\
  D^+ &= \max(D_\mathrm{m}, 0) \\
  D^- &= \min(D_\mathrm{m}, 0) \\
  s_\mathrm{ld} &= \begin{cases} 1 & \text{signal \texttt{ldref} attached} \\ 0 & \text{otherwise} \end{cases}
\end{aligned}
```

## Model Ports

Name     | Port   | Init    | Description
---------|--------|---------|----------------------------------
`pref`   | Input  | Unknown | Governor reference
`paux`   | Input  | Known   | Auxiliary power input
`pmwset` | Input  | Unknown | Supervisory MW setpoint
`pelec`  | Input  | Known   | Electrical active power
`ldref`  | Input  | Known   | External load reference
`speed`  | Input  | Known   | Machine speed deviation
`pmech`  | Output | Known   | Mechanical-power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol                          | Units  | Description                                     | Note
--------------------------------|--------|-------------------------------------------------|---------------------------------------------
$P_\mathrm{elec}^\mathrm{meas}$ | [p.u.] | Measured electrical power                       | State 1 in the GGOV1 figure; component base
$x_D$                           | [p.u.] | Governor differential control state             | State 2 in the GGOV1 figure
$x_I$                           | [p.u.] | Governor integral control state                 | State 3 in the GGOV1 figure; component base
$x_\mathrm{act}$                | [p.u.] | Turbine actuator or valve stroke                | State 4 in the GGOV1 figure; component base
$x_\mathrm{turb}$               | [p.u.] | Turbine lead-lag state                          | State 5 in the GGOV1 figure; component base
$x_\mathrm{load}$               | [p.u.] | Turbine load-limiter lag state                  | State 6 in the GGOV1 figure; component base
$x_\mathrm{ldint}$              | [p.u.] | Turbine load integral-control state             | State 7 in the GGOV1 figure; component base
$x_\mathrm{mw}$                 | [p.u.] | Supervisory load-control state                  | State 8 in the GGOV1 figure
$x_\mathrm{acc}$                | [p.u.] | Acceleration-control state                      | State 9 in the GGOV1 figure
$x_\mathrm{temp}$               | [p.u.] | Temperature-detection lead-lag state            | State 10 in the GGOV1 figure; component base
$x_\mathrm{sr}$                 | [p.u.] | Tracked fuel demand of the acceleration control | Component base
$V_\mathrm{lim}$                | [p.u.] | Frequency-dependent valve limit                 | Component base

#### Algebraic

Symbol           | Units  | Description                          | Note
-----------------|--------|--------------------------------------|-----------------------------------------------------------
$V_\mathrm{f}$   | [p.u.] | Valve limit at the present frequency | Component base; the limit in effect moves toward it
$e_G$            | [p.u.] | Limited governor error               | After $e^{\min}$ and $e^{\max}$
$f_\mathrm{srn}$ | [p.u.] | Normal governor request              | Low-value select input; component base
$f_\mathrm{sra}$ | [p.u.] | Acceleration-control request         | Low-value select input; component base
$f_\mathrm{srt}$ | [p.u.] | Temperature/load request             | Low-value select input; component base
$f_\mathrm{sr}$  | [p.u.] | Selected governor request            | Limited by $V^{\min}$ and $V_\mathrm{lim}$; component base
$P_\mathrm{m}$   | [p.u.] | Mechanical power                     | System base; published through `pmech`

### External Variables

#### Differential

None.

#### Algebraic

Symbol                         | Units  | Description             | Note
-------------------------------|--------|-------------------------|------------------------------------------------------------------------------------
$P_\mathrm{ref}$               | [p.u.] | Governor reference      | Signal port `pref`; system base
$P_\mathrm{aux}$               | [p.u.] | Auxiliary power input   | Signal port `paux`; system base
$P_\mathrm{mwset}$             | [p.u.] | Supervisory MW setpoint | Signal port `pmwset`; system base
$P_\mathrm{elec}$              | [p.u.] | Electrical active power | Signal port `pelec`; system base; Required when `Rselect` is 1 or `Kimw` is nonzero
$L_\mathrm{dref}^\mathrm{ext}$ | [p.u.] | External load reference | Signal port `ldref`; system base; Replaces `Ldref`
$\omega$                       | [p.u.] | Machine speed deviation | Signal port `speed`

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`below`](../../../../CommonMath.md#below), [`clamp`](../../../../CommonMath.md#clamp), [`inside`](../../../../CommonMath.md#inside), [`leadlag`](../../../../CommonMath.md#lead-lag), [`min`](../../../../CommonMath.md#minimum), [`ramp`](../../../../CommonMath.md#ramp).

```math
\begin{aligned}
  f &= f^\mathrm{sys}(1 + \omega) \\
  y_R &= \begin{cases} P_\mathrm{elec}^\mathrm{meas} & I_R = 1 \\ x_\mathrm{act} & I_R = -1 \\ f_\mathrm{sr} & I_R = -2 \\ 0 & I_R = 0 \end{cases} \\
  L &= \begin{cases} k_\mathrm{base}L_\mathrm{dref}^\mathrm{ext} & \text{signal \texttt{ldref} attached} \\ L_\mathrm{dref} & \text{otherwise} \end{cases} \\
  d_G &= \dfrac{K_\mathrm{dgov}}{T_\mathrm{dgov}}(e_G - x_D) \\
  a &= \dfrac{1}{T_A}(\omega - x_\mathrm{acc}) \\
  w_f &= x_\mathrm{act}(1 + s_\mathrm{flag}\omega) \\
  w_T &= w_f(1 + \omega)^{D^-} \\
  e_L &= \dfrac{L + k_\mathrm{base}P_\mathrm{aux}}{K_\mathrm{turb}} + W_\mathrm{fnl} - x_\mathrm{load} \\
  P_f &= K_\mathrm{turb}(w_f - W_\mathrm{fnl}) \\
  f_\mathrm{srl} &= \text{min}(f_\mathrm{srn}, f_\mathrm{srt})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{P}_\mathrm{elec}^\mathrm{meas} + \dfrac{1}{T_\mathrm{pelec}}(k_\mathrm{base}P_\mathrm{elec} - P_\mathrm{elec}^\mathrm{meas}) \\
  0 &= -\dot{x}_D + \dfrac{1}{T_\mathrm{dgov}}(e_G - x_D) \\
  0 &= -\dot{x}_I + r_G(f_\mathrm{sr} - x_I) + \text{antiwindup}(f_\mathrm{srn}, k_G e_G;\, V^{\min}, V^{\max}) \\
  0 &= -\dot{x}_\mathrm{act} + \text{clamp}\left(\dfrac{1}{T_\mathrm{act}}(f_\mathrm{sr} - x_\mathrm{act});\, R_\mathrm{close}, R_\mathrm{open}\right) \\
  0 &= -\dot{x}_\mathrm{turb} + \dfrac{1}{T_B}(P_f - x_\mathrm{turb}) \\
  0 &= -\dot{x}_\mathrm{load} + \dfrac{1}{T_\mathrm{fload}}\left[\text{leadlag}(w_T, x_\mathrm{temp}; T_\mathrm{sa}, T_\mathrm{sb}) - x_\mathrm{load}\right] \\
  0 &= -\dot{x}_\mathrm{ldint} + r_L(f_\mathrm{sr} - x_\mathrm{ldint}) + k_L\left[e_L - \text{ramp}(x_\mathrm{ldint} - 1)\right] \\
  0 &= -\dot{x}_\mathrm{mw} + \dfrac{1}{f^\mathrm{sys}}\text{antiwindup}\left(f^\mathrm{sys}x_\mathrm{mw}, f^\mathrm{sys}K_\mathrm{imw}(k_\mathrm{base}P_\mathrm{mwset} - P_\mathrm{elec}^\mathrm{meas});\, -1.1f^\mathrm{sys}R, 1.1f^\mathrm{sys}R\right) \\
  0 &= -\dot{x}_\mathrm{acc} + a \\
  0 &= -\dot{x}_\mathrm{temp} + \dfrac{1}{T_\mathrm{sb}}(w_T - x_\mathrm{temp}) \\
  0 &= -\dot{x}_\mathrm{sr} + \dfrac{1}{T_A}(f_\mathrm{sr} - x_\mathrm{sr}) \\
  0 &= -\dot{V}_\mathrm{lim} + R_\mathrm{P}\left[\text{above}(V_\mathrm{f} - V_\mathrm{lim};\, 0) - \text{below}(V_\mathrm{f} - V_\mathrm{lim};\, 0)\right]
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_\mathrm{f} + V^{\max}\,\text{above}(f;\, F_\mathrm{lim}^{(1)}) + \sum_{k=1}^{9} P_\mathrm{lim}^{(k)}\,\text{inside}(f;\, F_\mathrm{lim}^{(k+1)}, F_\mathrm{lim}^{(k)}) + P_\mathrm{lim}^{(10)}\,\text{below}(f;\, F_\mathrm{lim}^{(10)}) \\
  0 &= -e_G + N_E\left(k_\mathrm{base}(P_\mathrm{ref} + P_\mathrm{aux}) + x_\mathrm{mw} - \omega - R y_R\right) \\
  0 &= -f_\mathrm{srn} + K_\mathrm{pgov}e_G + x_I + d_G \\
  0 &= -f_\mathrm{sra} + x_\mathrm{sr} + K_A T_A(A_\mathrm{set} - a) \\
  0 &= -f_\mathrm{srt} + \text{min}(x_\mathrm{ldint} + K_\mathrm{pload}e_L, 1) \\
  0 &= -f_\mathrm{sr} + \text{clamp}\left(\begin{cases} \text{min}(f_\mathrm{srl}, f_\mathrm{sra}) & K_A > 0 \\ f_\mathrm{srl} & K_A = 0 \end{cases};\, V^{\min}, V_\mathrm{lim}\right) \\
  0 &= -k_\mathrm{base} P_\mathrm{m} + \text{leadlag}(P_f, x_\mathrm{turb}; T_C, T_B) - D^+\omega
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  P_\mathrm{m} &\leftarrow \text{mechanical power} \\
  P_\mathrm{aux} &\leftarrow \text{auxiliary power input or 0} \\
  P_\mathrm{elec} &\leftarrow \text{electrical active power or 0} \\
  L_\mathrm{dref}^\mathrm{ext} &\leftarrow \text{external load reference} \\
  \omega &\leftarrow \text{machine speed deviation or 0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  P_\mathrm{elec}^\mathrm{meas} &\leftarrow k_\mathrm{base}P_\mathrm{elec} \\
  x_\mathrm{acc} &\leftarrow \omega \\
  x_\mathrm{turb} &\leftarrow k_\mathrm{base}P_\mathrm{m} + D^+\omega \\
  x_\mathrm{act} &\leftarrow \dfrac{1}{1 + s_\mathrm{flag}\omega}\left(\dfrac{x_\mathrm{turb}}{K_\mathrm{turb}} + W_\mathrm{fnl}\right) \\
  f_\mathrm{sr} &\leftarrow x_\mathrm{act} + T_\mathrm{act}\,\text{clamp}^{-1}(0;\, R_\mathrm{close}, R_\mathrm{open}) \\
  f &\leftarrow f^\mathrm{sys}(1 + \omega) \\
  V_\mathrm{f} &\leftarrow V^{\max}\,\text{above}(f;\, F_\mathrm{lim}^{(1)}) + \sum_{k=1}^{9} P_\mathrm{lim}^{(k)}\,\text{inside}(f;\, F_\mathrm{lim}^{(k+1)}, F_\mathrm{lim}^{(k)}) + P_\mathrm{lim}^{(10)}\,\text{below}(f;\, F_\mathrm{lim}^{(10)}) \\
  V_\mathrm{lim} &\leftarrow V_\mathrm{f} \\
  f_\mathrm{low} &\leftarrow \text{clamp}^{-1}(f_\mathrm{sr};\, V^{\min}, V_\mathrm{lim}) \\
  x_\mathrm{sr} &\leftarrow f_\mathrm{sr} \\
  f_\mathrm{sra} &\leftarrow x_\mathrm{sr} + K_A T_A A_\mathrm{set} \\
  f_\mathrm{srl} &\leftarrow \begin{cases} \text{min}^{-1}(f_\mathrm{low};\, f_\mathrm{sra}) & K_A > 0 \\ f_\mathrm{low} & K_A = 0 \end{cases} \\
  x_\mathrm{temp} &\leftarrow w_T \\
  x_\mathrm{load} &\leftarrow x_\mathrm{temp} \\
  e_L &\leftarrow \dfrac{L + k_\mathrm{base}P_\mathrm{aux}}{K_\mathrm{turb}} + W_\mathrm{fnl} - x_\mathrm{load} \\
  x_\mathrm{ldint} &\leftarrow \begin{cases} f_\mathrm{sr} & K_\mathrm{pload} > 0 \\ 1 + \text{ramp}^{-1}(e_L) & K_\mathrm{pload} = 0,\ K_\mathrm{iload} > 0 \\ 1.15 & K_\mathrm{pload} = K_\mathrm{iload} = 0 \end{cases} \\
  f_\mathrm{srt} &\leftarrow \text{min}(x_\mathrm{ldint} + K_\mathrm{pload}e_L, 1) \\
  f_\mathrm{srn} &\leftarrow \text{min}^{-1}(f_\mathrm{srl};\, f_\mathrm{srt}) \\
  x_I &\leftarrow \begin{cases} f_\mathrm{sr} & K_\mathrm{pgov} > 0 \\ f_\mathrm{srn} & K_\mathrm{pgov} = 0 \end{cases} \\
  e_G &\leftarrow \begin{cases} \dfrac{f_\mathrm{srn} - x_I}{K_\mathrm{pgov}} & K_\mathrm{pgov} > 0 \\ 0 & K_\mathrm{pgov} = 0 \end{cases} \\
  x_D &\leftarrow e_G \\
  x_\mathrm{mw} &\leftarrow 0 \\
  y_R &\leftarrow \begin{cases} P_\mathrm{elec}^\mathrm{meas} & I_R = 1 \\ x_\mathrm{act} & I_R = -1 \\ f_\mathrm{sr} & I_R = -2 \\ 0 & I_R = 0 \end{cases}
\end{aligned}
```

The value $1.15$ closes the smooth limit at 1, so a disabled load limiter has
no effect.

Initialization rejects $f_\mathrm{sr}$ outside $(V^{\min}, V_\mathrm{lim})$, an
active acceleration control or load limit, and $e_G \ge e^{\max}$.

### Output Initialization

```math
\begin{aligned}
  P_\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}\left[N_E^{-1}(e_G) + \omega + R y_R - x_\mathrm{mw}\right] - P_\mathrm{aux} \\
  P_\mathrm{mwset} &\leftarrow \dfrac{1}{k_\mathrm{base}}P_\mathrm{elec}^\mathrm{meas}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor         | Units  | Description                          | Note
----------------|--------|--------------------------------------|-------------------------------------------------
`pmech`         | [p.u.] | Mechanical-power output              | $P_\mathrm{m}$ (system base)
`pelec_meas`    | [p.u.] | Measured electrical power            | $P_\mathrm{elec}^\mathrm{meas}$ (component base)
`xd`            | [p.u.] | Governor differential-control state  | $x_D$
`xi`            | [p.u.] | Governor integral-control state      | $x_I$ (component base)
`valve`         | [p.u.] | Turbine actuator or valve stroke     | $x_\mathrm{act}$ (component base)
`turbine_ll`    | [p.u.] | Turbine lead-lag state               | $x_\mathrm{turb}$ (component base)
`load_limiter`  | [p.u.] | Turbine load-limiter state           | $x_\mathrm{load}$ (component base)
`load_int`      | [p.u.] | Turbine load integral-control state  | $x_\mathrm{ldint}$ (component base)
`mw_control`    | [p.u.] | Supervisory load-control state       | $x_\mathrm{mw}$
`accel_control` | [p.u.] | Acceleration-control state           | $x_\mathrm{acc}$
`temp_ll`       | [p.u.] | Temperature-detection lead-lag state | $x_\mathrm{temp}$ (component base)
`fsrn`          | [p.u.] | Normal governor request              | $f_\mathrm{srn}$ (component base)
`fsra`          | [p.u.] | Acceleration-control request         | $f_\mathrm{sra}$ (component base)
`fsrt`          | [p.u.] | Temperature/load request             | $f_\mathrm{srt}$ (component base)
`fsr`           | [p.u.] | Selected governor request            | $f_\mathrm{sr}$ (component base)
`vlim`          | [p.u.] | Frequency-dependent valve limit      | $V_\mathrm{lim}$ (component base)

## Appendix A: Governor Error Limit

The deadband and the limits of the governor error use the smooth
[`deadband2`](../../../../CommonMath.md#type-ii-deadband) and
[`clamp`](../../../../CommonMath.md#clamp).

```math
\begin{aligned}
  N_E(e) &=
    \dfrac{1}{f^\mathrm{sys}}
    \text{clamp}\left(\text{deadband2}(f^\mathrm{sys}e;\, -f^\mathrm{sys}D_B, f^\mathrm{sys}D_B);\, f^\mathrm{sys}e^{\min}, f^\mathrm{sys}e^{\max}\right)
\end{aligned}
```
