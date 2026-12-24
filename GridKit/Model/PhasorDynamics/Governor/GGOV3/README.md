# GGOV3

GGOV3 is a general governor-turbine model with electrical-power measurement,
speed/load reference selection, proportional-integral-derivative governor
control, load limiting from the exhaust temperature, acceleration limiting,
actuator rate limits, turbine lead-lag dynamics, and optional damping. It is
GGOV1 with a nonlinear filter on the governor speed input.

## Notes

- Internal control, valve-stroke and turbine-power quantities are on the
  turbine rating unless otherwise stated.
- `Tbd` and `Tcd` have no block in the PowerWorld figures. `t1` to `n5` play
  back a speed signal. All must be zero.
- `dnrate` is not used, as in PowerWorld.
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

![GGOV3 governor block diagram](../../../../../docs/Figures/PhasorDynamics/GGOV3/diagram.png)

Figure 1: GGOV3 governor model. Figure courtesy of the
[PowerWorld GGOV3 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20GGOV3.htm).

## Model Parameters

Symbol             | Units     | JSON      | Description                                       | Typical Value | Note
-------------------|-----------|-----------|---------------------------------------------------|---------------|-----------------------------------------------------------------------
$P^\mathrm{rate}$  | [MW]      | `Trate`   | Turbine-rating power base                         | 100.0         | Required
$I_R$              | [integer] | `Rselect` | Droop feedback selector                           | 1             | 1 electrical power; 0 none; -1 valve stroke; -2 governor output
$s_\mathrm{flag}$  | [integer] | `Flag`    | Turbine-speed multiplier selector                 | 1             | 1 fuel flow proportional to $1 + \omega$; 0 independent of speed
$R$                | [p.u.]    | `R`       | Permanent droop                                   | 0.04          |
$T_\mathrm{pelec}$ | [s]       | `Tpelec`  | Electrical-power measurement time constant        | 1.0           |
$e^{\max}$         | [p.u.]    | `Maxerr`  | Upper limit on the governor error                 | 0.05          |
$e^{\min}$         | [p.u.]    | `Minerr`  | Lower limit on the governor error                 | -0.05         |
$K_\mathrm{pgov}$  | [p.u.]    | `Kpgov`   | Governor proportional gain                        | 10.0          |
$K_\mathrm{igov}$  | [p.u./s]  | `Kigov`   | Governor integral gain                            | 2.0           |
$K_\mathrm{dgov}$  | [s]       | `Kdgov`   | Governor derivative gain                          | 0.0           |
$T_\mathrm{dgov}$  | [s]       | `Tdgov`   | Governor derivative time constant                 | 1.0           |
$V^{\max}$         | [p.u.]    | `Vmax`    | Maximum governor output before actuator           | 1.0           |
$V^{\min}$         | [p.u.]    | `Vmin`    | Minimum governor output before actuator           | 0.15          |
$T_\mathrm{act}$   | [s]       | `Tact`    | Turbine actuator time constant                    | 0.5           |
$K_\mathrm{turb}$  | [p.u.]    | `Kturb`   | Turbine gain                                      | 1.5           |
$W_\mathrm{fnl}$   | [p.u.]    | `Wfnl`    | No-load fuel flow                                 | 0.2           |
$T_B$              | [s]       | `Tb`      | Turbine lead-lag denominator time constant        | 0.1           |
$T_C$              | [s]       | `Tc`      | Turbine lead-lag numerator time constant          | 0.0           |
$T_\mathrm{eng}$   | [s]       | `Teng`    | Engine transport delay                            | 0.0           | Nonzero values are rejected
$T_\mathrm{fload}$ | [s]       | `Tfload`  | Load-limiter lag time constant                    | 3.0           |
$K_\mathrm{pload}$ | [p.u.]    | `Kpload`  | Load-limiter proportional gain                    | 2.0           |
$K_\mathrm{iload}$ | [p.u./s]  | `Kiload`  | Load-limiter integral gain                        | 0.67          |
$L_\mathrm{dref}$  | [p.u.]    | `Ldref`   | Load reference                                    | 1.0           | Used when `ldref` is unattached
$D_\mathrm{m}$     | [p.u.]    | `Dm`      | Speed sensitivity coefficient                     | 0.0           | Positive: power damping; negative: exponent of the exhaust temperature
$R_\mathrm{open}$  | [p.u./s]  | `Ropen`   | Maximum actuator opening rate                     | 0.1           |
$R_\mathrm{close}$ | [p.u./s]  | `Rclose`  | Maximum actuator closing rate                     | -0.1          |
$K_\mathrm{imw}$   | [p.u./s]  | `Kimw`    | Supervisory load-control integral gain            | 0.0           |
$A_\mathrm{set}$   | [p.u./s]  | `Aset`    | Acceleration-control reference                    | 0.01          |
$K_A$              | [p.u.]    | `Ka`      | Acceleration-control gain                         | 10.0          | 0 disables the acceleration control
$T_A$              | [s]       | `Ta`      | Acceleration-control time constant                | 0.1           |
$D_B$              | [p.u.]    | `Db`      | Governor error deadband half-width                | 0.0           |
$T_\mathrm{sa}$    | [s]       | `Tsa`     | Temperature-detection numerator time constant     | 4.0           |
$T_\mathrm{sb}$    | [s]       | `Tsb`     | Temperature-detection denominator time constant   | 5.0           |
$R_\mathrm{up}$    | [p.u./s]  | `Rup`     | Upward ramp of the load limit                     | 99.0          | Not used
$R_\mathrm{down}$  | [p.u./s]  | `Rdown`   | Downward ramp of the load limit                   | -99.0         | Not used
$T_\mathrm{bd}$    | [s]       | `Tbd`     | Undocumented lag time constant                    | 0.0           | Nonzero values are rejected
$T_\mathrm{cd}$    | [s]       | `Tcd`     | Undocumented lead time constant                   | 0.0           | Nonzero values are rejected
$a_f$              | [p.u.]    | `ffa`     | Lower breakpoint of the speed filter              | 0.0           |
$b_f$              | [p.u.]    | `ffb`     | Upper breakpoint of the speed filter              | 0.0           |
$c_f$              | [p.u.]    | `ffc`     | Slope of the speed filter between the breakpoints | 1.0           |
$R_n$              | [p.u./s]  | `dnrate`  | Rate limit of the perceived speed                 | 0.0           | Not used
$n^{\max}$         | [p.u.]    | `dnhi`    | Upper limit of the perceived speed                | 0.05          |
$n^{\min}$         | [p.u.]    | `dnlo`    | Lower limit of the perceived speed                | -0.05         |
$t^{(1)}$          | [s]       | `t1`      | Breakpoint time 1 of the speed playback           | 0.0           | Nonzero values are rejected
$t^{(2)}$          | [s]       | `t2`      | Breakpoint time 2 of the speed playback           | 0.0           |
$t^{(3)}$          | [s]       | `t3`      | Breakpoint time 3 of the speed playback           | 0.0           |
$t^{(4)}$          | [s]       | `t4`      | Breakpoint time 4 of the speed playback           | 0.0           |
$t^{(5)}$          | [s]       | `t5`      | Breakpoint time 5 of the speed playback           | 0.0           |
$n^{(1)}$          | [p.u.]    | `n1`      | Perceived speed at breakpoint time 1              | 0.0           | Nonzero values are rejected
$n^{(2)}$          | [p.u.]    | `n2`      | Perceived speed at breakpoint time 2              | 0.0           |
$n^{(3)}$          | [p.u.]    | `n3`      | Perceived speed at breakpoint time 3              | 0.0           |
$n^{(4)}$          | [p.u.]    | `n4`      | Perceived speed at breakpoint time 4              | 0.0           |
$n^{(5)}$          | [p.u.]    | `n5`      | Perceived speed at breakpoint time 5              | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{pelec}, T_\mathrm{dgov}, T_\mathrm{act}, T_B, T_\mathrm{fload}, T_A, T_\mathrm{sb}\} \\
  P^\mathrm{rate} &> 0 \\
  R, K_\mathrm{pgov}, K_\mathrm{igov}, K_\mathrm{dgov}, T_C, K_\mathrm{pload}, K_\mathrm{iload}, K_\mathrm{imw}, K_A, D_B, T_\mathrm{sa}, c_f &\ge 0 \\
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
  T_\mathrm{bd}, T_\mathrm{cd} &= 0 \\
  a_f &\le 0 \le b_f \\
  n^{\min} &< 0 < n^{\max} \\
  t^{(k)}, n^{(k)} &= 0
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

#### Algebraic

Symbol           | Units  | Description                  | Note
-----------------|--------|------------------------------|-----------------------------------------------------
$e_G$            | [p.u.] | Limited governor error       | After $e^{\min}$ and $e^{\max}$
$f_\mathrm{srn}$ | [p.u.] | Normal governor request      | Low-value select input; component base
$f_\mathrm{sra}$ | [p.u.] | Acceleration-control request | Low-value select input; component base
$f_\mathrm{srt}$ | [p.u.] | Temperature/load request     | Low-value select input; component base
$f_\mathrm{sr}$  | [p.u.] | Selected governor request    | Limited by $V^{\min}$ and $V^{\max}$; component base
$P_\mathrm{m}$   | [p.u.] | Mechanical power             | System base; published through `pmech`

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

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag), [`min`](../../../../CommonMath.md#minimum), [`ramp`](../../../../CommonMath.md#ramp).

```math
\begin{aligned}
  \omega_\mathrm{f} &= N_f(\omega) \\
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
  0 &= -\dot{x}_\mathrm{sr} + \dfrac{1}{T_A}(f_\mathrm{sr} - x_\mathrm{sr})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_G + N_E\left(k_\mathrm{base}(P_\mathrm{ref} + P_\mathrm{aux}) + x_\mathrm{mw} - \omega_\mathrm{f} - R y_R\right) \\
  0 &= -f_\mathrm{srn} + K_\mathrm{pgov}e_G + x_I + d_G \\
  0 &= -f_\mathrm{sra} + x_\mathrm{sr} + K_A T_A(A_\mathrm{set} - a) \\
  0 &= -f_\mathrm{srt} + \text{min}(x_\mathrm{ldint} + K_\mathrm{pload}e_L, 1) \\
  0 &= -f_\mathrm{sr} + \text{clamp}\left(\begin{cases} \text{min}(f_\mathrm{srl}, f_\mathrm{sra}) & K_A > 0 \\ f_\mathrm{srl} & K_A = 0 \end{cases};\, V^{\min}, V^{\max}\right) \\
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
  f_\mathrm{low} &\leftarrow \text{clamp}^{-1}(f_\mathrm{sr};\, V^{\min}, V^{\max}) \\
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

Initialization rejects $f_\mathrm{sr}$ outside $(V^{\min}, V^{\max})$, an
active acceleration control or load limit, and $e_G \ge e^{\max}$.

### Output Initialization

```math
\begin{aligned}
  P_\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}\left[N_E^{-1}(e_G) + \omega_\mathrm{f} + R y_R - x_\mathrm{mw}\right] - P_\mathrm{aux} \\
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

## Appendix B: Nonlinear Speed Filter

The filter has the slope $c_f$ between $a_f$ and $b_f$ and a unit slope
outside, followed by the limits of the perceived speed.

```math
\begin{aligned}
  N_f(\omega) &=
    \dfrac{1}{f^\mathrm{sys}}
    \text{clamp}\left(c_f f^\mathrm{sys}\omega + (1 - c_f)\,\text{deadband2}(f^\mathrm{sys}\omega;\, f^\mathrm{sys}a_f, f^\mathrm{sys}b_f);\, f^\mathrm{sys}n^{\min}, f^\mathrm{sys}n^{\max}\right)
\end{aligned}
```
