# CCBT1

CCBT1 represents a drum boiler, a reheat steam turbine, the turbine governor
and the coordinated plant controls. The gains select boiler-follow,
turbine-follow or coordinated operation.

## Notes

- The source does not describe the values of `data`, `ref` and `flag`. Each
  must be 0, and the gains are given by the user.
- The timed load ramp is not modeled. `dref` must be 0, and the times `t1` and
  `t2` are omitted. A ramp of `pref` replaces it.
- `pref` is the load reference in power and replaces $(L_\mathrm{ref} - 1)/r$
  of Fig. 1. `wref` is the speed reference of the governor.
- The characteristic given by `p0`, `h1`, `p1`, `h2` and `p2` gives the steam
  pressure at the initial mechanical power. This pressure is the constant
  pressure reference.
- The valve characteristic joins (0, 0), (`gv1`, `gvb1`) and (1, 1). A `gv1` of
  0 gives a linear valve.
- Each controller output follows its limited value through a lag of 10 ms,
  which carries the rate limits. A controller with zero gains is off.
- The valve limits act on the governor controller output.
- The rule $\text{sqrtramp}$ is defined in [Appendix A](#appendix-a-sqrtramp).
- The load turbine controller (`kp6`, `ki6`) makes the load demand follow the
  valve. The load error then no longer depends on the valve, so `ki5` must be 0
  for a steady state to exist.
- At the steady state the pressure, load and valve controllers start from zero
  error. The fuel demand is supplied by the steam flow feedforward if it is on,
  otherwise by the integral of the boiler load controller, otherwise by the
  integral of the boiler pressure controller.

## Block Diagram

![CCBT1 governor block diagram](../../../../../docs/Figures/PhasorDynamics/CCBT1/diagram.png)

Figure 1: CCBT1 governor model. Figure courtesy of the
[PowerWorld CCBT1 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20CCBT1.htm).

## Model Parameters

Symbol             | Units    | JSON     | Description                                                              | Typical Value | Note
-------------------|----------|----------|--------------------------------------------------------------------------|---------------|----------------
$T_\mathrm{rate}$  | [MW]     | `Trate`  | Turbine rating and component power base                                  | 100.0         |
$\mathrm{data}$    | [-]      | `data`   | Type of data input                                                       | 0             | Must be 0
$R_\mathrm{valve}$ | [p.u.]   | `rvalve` | Valve position droop                                                     | 0.05          |
$R_\mathrm{pelec}$ | [p.u.]   | `rpelec` | Electrical power droop                                                   | 0.0           |
$T_\mathrm{pelec}$ | [s]      | `tpelec` | Electrical power transducer time constant                                | 1.0           |
$T_\mathrm{G}$     | [s]      | `tg`     | Governor time constant                                                   | 0.2           |
$K_\mathrm{Pgov}$  | [p.u.]   | `kpgov`  | Governor proportional gain                                               | 10.0          |
$K_\mathrm{Igov}$  | [p.u./s] | `kigov`  | Governor integral gain                                                   | 2.0           |
$V^{\max}$         | [p.u.]   | `vmax`   | Maximum valve position                                                   | 1.0           |
$V^{\min}$         | [p.u.]   | `vmin`   | Minimum valve position                                                   | 0.0           |
$a_\mathrm{h}$     | [p.u.]   | `ah`     | High-pressure turbine power fraction                                     | 0.3           |
$T_\mathrm{RH}$    | [s]      | `trh`    | Reheater time constant                                                   | 8.0           |
$\mathrm{ref}$     | [-]      | `ref`    | Boiler or turbine controller reference                                   | 0             | Must be 0
$K_\mathrm{P1}$    | [p.u.]   | `kp1`    | Turbine pressure controller proportional gain                            | 0.0           |
$K_\mathrm{I1}$    | [p.u./s] | `ki1`    | Turbine pressure controller integral gain                                | 0.0           |
$y_1^{\max}$       | [p.u.]   | `max1`   | Turbine pressure controller maximum output                               | 1.0           |
$y_1^{\min}$       | [p.u.]   | `min1`   | Turbine pressure controller minimum output                               | -1.0          |
$R_1^{\max}$       | [p.u./s] | `rmax1`  | Turbine pressure controller maximum output rate                          | 0.5           |
$R_1^{\min}$       | [p.u./s] | `rmin1`  | Turbine pressure controller minimum output rate                          | -0.5          |
$K_\mathrm{P2}$    | [p.u.]   | `kp2`    | Boiler pressure controller proportional gain                             | 2.0           |
$K_\mathrm{I2}$    | [p.u./s] | `ki2`    | Boiler pressure controller integral gain                                 | 0.02          |
$y_2^{\max}$       | [p.u.]   | `max2`   | Boiler pressure controller maximum output                                | 1.0           |
$y_2^{\min}$       | [p.u.]   | `min2`   | Boiler pressure controller minimum output                                | -1.0          |
$R_2^{\max}$       | [p.u./s] | `rmax2`  | Boiler pressure controller maximum output rate                           | 0.5           |
$R_2^{\min}$       | [p.u./s] | `rmin2`  | Boiler pressure controller minimum output rate                           | -0.5          |
$K_\mathrm{P3}$    | [p.u.]   | `kp3`    | Boiler load controller proportional gain                                 | 0.0           |
$K_\mathrm{I3}$    | [p.u./s] | `ki3`    | Boiler load controller integral gain                                     | 0.0           |
$y_3^{\max}$       | [p.u.]   | `max3`   | Boiler load controller maximum output                                    | 1.0           |
$y_3^{\min}$       | [p.u.]   | `min3`   | Boiler load controller minimum output                                    | -1.0          |
$R_3^{\max}$       | [p.u./s] | `rmax3`  | Boiler load controller maximum output rate                               | 0.5           |
$R_3^{\min}$       | [p.u./s] | `rmin3`  | Boiler load controller minimum output rate                               | -0.5          |
$K_\mathrm{P4}$    | [p.u.]   | `kp4`    | Boiler fuel controller proportional gain                                 | 1.0           |
$K_\mathrm{I4}$    | [p.u./s] | `ki4`    | Boiler fuel controller integral gain                                     | 0.1           |
$y_4^{\max}$       | [p.u.]   | `max4`   | Boiler fuel controller maximum output                                    | 1.1           |
$y_4^{\min}$       | [p.u.]   | `min4`   | Boiler fuel controller minimum output                                    | 0.0           |
$R_4^{\max}$       | [p.u./s] | `rmax4`  | Boiler fuel controller maximum output rate                               | 0.5           |
$R_4^{\min}$       | [p.u./s] | `rmin4`  | Boiler fuel controller minimum output rate                               | -0.5          |
$K_\mathrm{P5}$    | [p.u.]   | `kp5`    | Turbine load controller proportional gain                                | 0.01          |
$K_\mathrm{I5}$    | [p.u./s] | `ki5`    | Turbine load controller integral gain                                    | 0.001         |
$y_5^{\max}$       | [p.u.]   | `max5`   | Turbine load controller maximum output                                   | 0.1           |
$y_5^{\min}$       | [p.u.]   | `min5`   | Turbine load controller minimum output                                   | -0.1          |
$R_5^{\max}$       | [p.u./s] | `rmax5`  | Turbine load controller maximum output rate                              | 0.5           |
$R_5^{\min}$       | [p.u./s] | `rmin5`  | Turbine load controller minimum output rate                              | -0.5          |
$K_\mathrm{P6}$    | [p.u.]   | `kp6`    | Load turbine controller proportional gain                                | 0.0           |
$K_\mathrm{I6}$    | [p.u./s] | `ki6`    | Load turbine controller integral gain                                    | 0.0           |
$y_6^{\max}$       | [p.u.]   | `max6`   | Load turbine controller maximum output                                   | 1.0           |
$y_6^{\min}$       | [p.u.]   | `min6`   | Load turbine controller minimum output                                   | -1.0          |
$R_6^{\max}$       | [p.u./s] | `rmax6`  | Load turbine controller maximum output rate                              | 0.5           |
$R_6^{\min}$       | [p.u./s] | `rmin6`  | Load turbine controller minimum output rate                              | -0.5          |
$K_\mathrm{P7}$    | [p.u.]   | `kp7`    | Steam flow feedforward proportional gain                                 | 1.0           |
$K_\mathrm{D7}$    | [s]      | `kd7`    | Steam flow feedforward derivative gain                                   | 0.0           |
$y_7^{\max}$       | [p.u.]   | `max7`   | Steam flow feedforward maximum output                                    | 1.1           |
$y_7^{\min}$       | [p.u.]   | `min7`   | Steam flow feedforward minimum output                                    | 0.0           |
$T_\mathrm{D7}$    | [s]      | `td7`    | Steam flow feedforward derivative time constant                          | 10.0          |
$K_\mathrm{PLM}$   | [p.u.]   | `kplm`   | Low steam pressure limiter gain                                          | 1.0           |
$P_\mathrm{lmref}$ | [p.u.]   | `plmref` | Low steam pressure limiter reference, fraction of the pressure reference | 0.9           |
$T_\mathrm{F}$     | [s]      | `tf`     | Fuel system time constant                                                | 20.0          |
$T_\mathrm{W}$     | [s]      | `tw`     | Steam generation time constant                                           | 5.0           |
$T_\mathrm{D}$     | [s]      | `td`     | Boiler drum time constant                                                | 100.0         |
$K_\mathrm{P}$     | [p.u.]   | `kp`     | Superheater pressure drop factor                                         | 0.1           |
$K_\mathrm{B}$     | [p.u.]   | `kb`     | Frequency error gain                                                     | 20.0          |
$d_\mathrm{bd}$    | [p.u.]   | `dbd`    | Frequency deadband half-width                                            | 0.0           |
$\mathrm{flag}$    | [-]      | `flag`   | Control input flag                                                       | 0             | Must be 0
$D_\mathrm{ref}$   | [MW]     | `dref`   | Load ramp                                                                | 0.0           | Must be 0
$G_\mathrm{v1}$    | [p.u.]   | `gv1`    | Valve position at the characteristic breakpoint                          | 0.0           | 0: linear valve
$G_\mathrm{vb1}$   | [p.u.]   | `gvb1`   | Flow area at the characteristic breakpoint                               | 0.0           |
$p_0$              | [p.u.]   | `p0`     | Steam pressure at zero load                                              | 1.0           |
$h_1$              | [p.u.]   | `h1`     | First load breakpoint                                                    | 0.5           |
$p_1$              | [p.u.]   | `p1`     | Steam pressure at the first breakpoint                                   | 1.0           |
$h_2$              | [p.u.]   | `h2`     | Second load breakpoint                                                   | 1.0           |
$p_2$              | [p.u.]   | `p2`     | Steam pressure at the second breakpoint                                  | 1.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{pelec}, T_\mathrm{G}, T_\mathrm{RH}, T_\mathrm{D7}, T_\mathrm{F}, T_\mathrm{W}, T_\mathrm{D}\} \\
  T_\mathrm{rate} &> 0 \\
  R_\mathrm{valve}, R_\mathrm{pelec}, K_\mathrm{Pgov}, K_\mathrm{Igov}, a_\mathrm{h}, K_\mathrm{P1}, K_\mathrm{I1}, K_\mathrm{P2}, K_\mathrm{I2}, K_\mathrm{P3}, K_\mathrm{I3}, K_\mathrm{P4}, K_\mathrm{I4}, K_\mathrm{P5}, K_\mathrm{I5}, K_\mathrm{P6}, K_\mathrm{I6}, K_\mathrm{P7}, K_\mathrm{D7}, K_\mathrm{PLM}, P_\mathrm{lmref}, K_\mathrm{P}, K_\mathrm{B}, d_\mathrm{bd}, G_\mathrm{v1}, G_\mathrm{vb1}, p_0, h_1, p_1, h_2, p_2 &\ge 0 \\
  \mathrm{data} &= \mathrm{ref} = \mathrm{flag} = 0 \\
  D_\mathrm{ref} &= 0 \\
  V^{\min} &< V^{\max} \\
  a_\mathrm{h} &\le 1 \\
  K_\mathrm{Pgov} + K_\mathrm{Igov} &> 0 \\
  K_\mathrm{P4} + K_\mathrm{I4} &> 0 \\
  y_4^{\min} &< y_4^{\max} \\
  s_1 &= 0 \text{ or } \left(y_1^{\min} \le y_1^{\max},\ R_1^{\min} < 0 < R_1^{\max}\right) \\
  s_2 &= 0 \text{ or } \left(y_2^{\min} \le y_2^{\max},\ R_2^{\min} < 0 < R_2^{\max}\right) \\
  s_3 &= 0 \text{ or } \left(y_3^{\min} \le y_3^{\max},\ R_3^{\min} < 0 < R_3^{\max}\right) \\
  s_4 &= 0 \text{ or } \left(y_4^{\min} \le y_4^{\max},\ R_4^{\min} < 0 < R_4^{\max}\right) \\
  s_5 &= 0 \text{ or } \left(y_5^{\min} \le y_5^{\max},\ R_5^{\min} < 0 < R_5^{\max}\right) \\
  s_6 &= 0 \text{ or } \left(y_6^{\min} \le y_6^{\max},\ R_6^{\min} < 0 < R_6^{\max}\right) \\
  s_7 &= 0 \text{ or } y_7^{\min} \le y_7^{\max} \\
  G_\mathrm{v1} &= 0 \text{ or } 0 < G_\mathrm{v1}, G_\mathrm{vb1} < 1 \\
  h_1 &\le h_2
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{T_\mathrm{rate}} \\
  T_y &= 0.01\ \mathrm{s} \\
  T_\mathrm{PLM} &= 50\ \mathrm{s} \\
  s_1 &= \begin{cases} 1 & K_\mathrm{P1} > 0 \text{ or } K_\mathrm{I1} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  s_2 &= \begin{cases} 1 & K_\mathrm{P2} > 0 \text{ or } K_\mathrm{I2} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  s_3 &= \begin{cases} 1 & K_\mathrm{P3} > 0 \text{ or } K_\mathrm{I3} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  s_4 &= \begin{cases} 1 & K_\mathrm{P4} > 0 \text{ or } K_\mathrm{I4} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  s_5 &= \begin{cases} 1 & K_\mathrm{P5} > 0 \text{ or } K_\mathrm{I5} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  s_6 &= \begin{cases} 1 & K_\mathrm{P6} > 0 \text{ or } K_\mathrm{I6} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  s_7 &= \begin{cases} 1 & K_\mathrm{P7} > 0 \text{ or } K_\mathrm{D7} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  m_1 &= \begin{cases} G_\mathrm{vb1}/G_\mathrm{v1} & G_\mathrm{v1} > 0 \\
  1 & G_\mathrm{v1} = 0 \end{cases} \\
  m_2 &= \begin{cases} (1 - G_\mathrm{vb1})/(1 - G_\mathrm{v1}) & G_\mathrm{v1} > 0 \\
  1 & G_\mathrm{v1} = 0 \end{cases} \\
  p^\mathrm{ref} &= \text{steam pressure reference, set by initialization} \\
  m^\mathrm{bias} &= \text{steam flow bias, set by initialization} \\
  V^\mathrm{bias} &= \text{valve bias, set by initialization}
\end{aligned}
```

## Model Ports

Name    | Port   | Init    | Description
--------|--------|---------|-----------------------------------------------------------
`speed` | Input  | Known   | Machine speed deviation
`pelec` | Input  | Known   | Machine electrical power
`pref`  | Input  | Unknown | Load reference
`wref`  | Input  | Unknown | Governor speed reference, deviation from synchronous speed
`paux`  | Input  | Known   | Auxiliary load reference
`pmech` | Output | Known   | Mechanical power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol            | Units  | Description                             | Note
------------------|--------|-----------------------------------------|-----------------------------------
$P_\mathrm{RH}$   | [p.u.] | Reheater power                          | State 1 in Fig. 1; component base
$V$               | [p.u.] | Valve position                          | State 2 in Fig. 1
$x_1$             | [p.u.] | Turbine pressure controller integral    | State 3 in Fig. 1
$x_2$             | [p.u.] | Boiler pressure controller integral     | State 4 in Fig. 1
$x_3$             | [p.u.] | Boiler load controller integral         | State 5 in Fig. 1
$x_4$             | [p.u.] | Boiler fuel controller integral         | State 6 in Fig. 1
$x_5$             | [p.u.] | Turbine load controller integral        | State 10 in Fig. 1
$x_6$             | [p.u.] | Load turbine controller integral        | State 11 in Fig. 1
$y_1$             | [p.u.] | Turbine pressure controller output      |
$y_2$             | [p.u.] | Boiler pressure controller output       |
$y_3$             | [p.u.] | Boiler load controller output           |
$y_4$             | [p.u.] | Boiler fuel controller output           |
$y_5$             | [p.u.] | Turbine load controller output          |
$y_6$             | [p.u.] | Load turbine controller output          |
$x_7$             | [p.u.] | Steam flow feedforward derivative state | State 14 in Fig. 1
$x_\mathrm{F}$    | [p.u.] | Fuel flow                               | State 7 in Fig. 1
$x_\mathrm{W}$    | [p.u.] | Steam generation                        | State 8 in Fig. 1
$p_\mathrm{D}$    | [p.u.] | Drum pressure                           | State 9 in Fig. 1
$x_\mathrm{PLM}$  | [p.u.] | Low steam pressure limiter state        | State 12 in Fig. 1
$P^\mathrm{meas}$ | [p.u.] | Filtered electrical power               | State 13 in Fig. 1; component base
$x_\mathrm{G}$    | [p.u.] | Governor integral                       | State 15 in Fig. 1

#### Algebraic

Symbol         | Units  | Description                       | Note
---------------|--------|-----------------------------------|---------------------------------------
$r_p$          | [p.u.] | Square root of the steam pressure |
$m$            | [p.u.] | Steam flow                        |
$P_\mathrm{m}$ | [p.u.] | Mechanical power                  | System base; published through `pmech`

### External Variables

#### Differential

None.

#### Algebraic

Symbol                | Units  | Description                                                | Note
----------------------|--------|------------------------------------------------------------|--------------------------------------------------------------------
$\omega$              | [p.u.] | Machine speed deviation                                    | Signal port `speed`
$P_\mathrm{e}$        | [p.u.] | Machine electrical power                                   | Signal port `pelec`; system base; Required when `rpelec` is nonzero
$P^\mathrm{ref}$      | [p.u.] | Load reference                                             | Signal port `pref`; system base
$\omega_\mathrm{ref}$ | [p.u.] | Governor speed reference, deviation from synchronous speed | Signal port `wref`
$P^\mathrm{aux}$      | [p.u.] | Auxiliary load reference                                   | Signal port `paux`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`ramp`](../../../../CommonMath.md#ramp).

```math
\begin{aligned}
  p &= p_\mathrm{D} - K_\mathrm{P}m^2 \\
  P_\mathrm{t} &= a_\mathrm{h}\,p\,m + (1 - a_\mathrm{h})P_\mathrm{RH} \\
  e_\mathrm{p} &= p^\mathrm{ref} - p \\
  e_\mathrm{L} &= k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) + K_\mathrm{B}\,\text{deadband2}(-\omega;\, -d_\mathrm{bd}, d_\mathrm{bd}) + y_6 - P_\mathrm{t} \\
  e_\mathrm{V} &= V - V^\mathrm{bias} - y_6 \\
  y_7 &= s_7\,\text{clamp}\left(K_\mathrm{P7}(m - m^\mathrm{bias}) + \dfrac{K_\mathrm{D7}}{T_\mathrm{D7}}(m - m^\mathrm{bias} - x_7);\, y_7^{\min}, y_7^{\max}\right) \\
  e_\mathrm{F} &= y_2 + y_3 + y_7 - x_\mathrm{F} \\
  e_\mathrm{G} &= \omega_\mathrm{ref} - \omega - R_\mathrm{valve}V - R_\mathrm{pelec}P^\mathrm{meas} - y_1 + y_5 + \text{clamp}(x_\mathrm{PLM};\, -1, 0) \\
  u_\mathrm{G} &= K_\mathrm{Pgov}e_\mathrm{G} + x_\mathrm{G} \\
  u_1 &= K_\mathrm{P1}e_\mathrm{p} + x_1 \\
  u_2 &= K_\mathrm{P2}e_\mathrm{p} + x_2 \\
  u_3 &= K_\mathrm{P3}e_\mathrm{L} + x_3 \\
  u_4 &= K_\mathrm{P4}e_\mathrm{F} + x_4 \\
  u_5 &= K_\mathrm{P5}e_\mathrm{L} + x_5 \\
  u_6 &= K_\mathrm{P6}e_\mathrm{V} + x_6
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{P}_\mathrm{RH} + \dfrac{1}{T_\mathrm{RH}}(p\,m - P_\mathrm{RH}) \\
  0 &= -\dot{V} + \dfrac{1}{T_\mathrm{G}}\left[\text{clamp}(u_\mathrm{G};\, V^{\min}, V^{\max}) - V\right] \\
  0 &= -\dot{x}_1 + K_\mathrm{I1}T_y\,\text{antiwindup}\left(u_1, \dfrac{e_\mathrm{p}}{T_y};\, y_1^{\min}, y_1^{\max}\right) \\
  0 &= -\dot{x}_2 + K_\mathrm{I2}T_y\,\text{antiwindup}\left(u_2, \dfrac{e_\mathrm{p}}{T_y};\, y_2^{\min}, y_2^{\max}\right) \\
  0 &= -\dot{x}_3 + K_\mathrm{I3}T_y\,\text{antiwindup}\left(u_3, \dfrac{e_\mathrm{L}}{T_y};\, y_3^{\min}, y_3^{\max}\right) \\
  0 &= -\dot{x}_4 + K_\mathrm{I4}T_y\,\text{antiwindup}\left(u_4, \dfrac{e_\mathrm{F}}{T_y};\, y_4^{\min}, y_4^{\max}\right) \\
  0 &= -\dot{x}_5 + K_\mathrm{I5}T_y\,\text{antiwindup}\left(u_5, \dfrac{e_\mathrm{L}}{T_y};\, y_5^{\min}, y_5^{\max}\right) \\
  0 &= -\dot{x}_6 + K_\mathrm{I6}T_y\,\text{antiwindup}\left(u_6, \dfrac{e_\mathrm{V}}{T_y};\, y_6^{\min}, y_6^{\max}\right) \\
  0 &= -\dot{y}_1 + s_1\,\text{clamp}\left(\dfrac{1}{T_y}\left[\text{clamp}(u_1;\, y_1^{\min}, y_1^{\max}) - y_1\right];\, R_1^{\min}, R_1^{\max}\right) \\
  0 &= -\dot{y}_2 + s_2\,\text{clamp}\left(\dfrac{1}{T_y}\left[\text{clamp}(u_2;\, y_2^{\min}, y_2^{\max}) - y_2\right];\, R_2^{\min}, R_2^{\max}\right) \\
  0 &= -\dot{y}_3 + s_3\,\text{clamp}\left(\dfrac{1}{T_y}\left[\text{clamp}(u_3;\, y_3^{\min}, y_3^{\max}) - y_3\right];\, R_3^{\min}, R_3^{\max}\right) \\
  0 &= -\dot{y}_4 + s_4\,\text{clamp}\left(\dfrac{1}{T_y}\left[\text{clamp}(u_4;\, y_4^{\min}, y_4^{\max}) - y_4\right];\, R_4^{\min}, R_4^{\max}\right) \\
  0 &= -\dot{y}_5 + s_5\,\text{clamp}\left(\dfrac{1}{T_y}\left[\text{clamp}(u_5;\, y_5^{\min}, y_5^{\max}) - y_5\right];\, R_5^{\min}, R_5^{\max}\right) \\
  0 &= -\dot{y}_6 + s_6\,\text{clamp}\left(\dfrac{1}{T_y}\left[\text{clamp}(u_6;\, y_6^{\min}, y_6^{\max}) - y_6\right];\, R_6^{\min}, R_6^{\max}\right) \\
  0 &= -\dot{x}_7 + \dfrac{1}{T_\mathrm{D7}}(m - m^\mathrm{bias} - x_7) \\
  0 &= -\dot{x}_\mathrm{F} + \dfrac{1}{T_\mathrm{F}}(y_4 - x_\mathrm{F}) \\
  0 &= -\dot{x}_\mathrm{W} + \dfrac{1}{T_\mathrm{W}}(x_\mathrm{F} - x_\mathrm{W}) \\
  0 &= -\dot{p}_\mathrm{D} + \dfrac{1}{T_\mathrm{D}}(x_\mathrm{W} - m) \\
  0 &= -\dot{x}_\mathrm{PLM} + \dfrac{1}{T_\mathrm{PLM}}\left[K_\mathrm{PLM}(p - P_\mathrm{lmref}p^\mathrm{ref}) - x_\mathrm{PLM}\right] \\
  0 &= -\dot{P}^\mathrm{meas} + \dfrac{1}{T_\mathrm{pelec}}(k_\mathrm{base}P_\mathrm{e} - P^\mathrm{meas}) \\
  0 &= -\dot{x}_\mathrm{G} + K_\mathrm{Igov}T_y\,\text{antiwindup}\left(u_\mathrm{G}, \dfrac{e_\mathrm{G}}{T_y};\, V^{\min}, V^{\max}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -r_p + \text{sqrtramp}(p) \\
  0 &= -m + \left[m_1 V + (m_2 - m_1)\,\text{ramp}(V - G_\mathrm{v1})\right]r_p \\
  0 &= -k_\mathrm{base} P_\mathrm{m} + P_\mathrm{t}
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
  P_\mathrm{e} &\leftarrow \text{machine electrical power or 0} \\
  P^\mathrm{aux} &\leftarrow \text{auxiliary load reference or 0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  P_\mathrm{RH} &\leftarrow k_\mathrm{base}P_\mathrm{m} \\
  p &\leftarrow \text{linear interpolation of } (0, p_0),\ (h_1, p_1),\ (h_2, p_2) \text{ at } P_\mathrm{RH} \\
  p^\mathrm{ref} &\leftarrow p \\
  m &\leftarrow \dfrac{P_\mathrm{RH}}{p} \\
  r_p &\leftarrow \text{sqrtramp}(p) \\
  A &\leftarrow \dfrac{m}{r_p} \\
  V &\leftarrow \text{valve position with flow area } A \\
  p_\mathrm{D} &\leftarrow p + K_\mathrm{P}m^2 \\
  x_\mathrm{F} &\leftarrow m \\
  x_\mathrm{W} &\leftarrow m \\
  P^\mathrm{meas} &\leftarrow k_\mathrm{base}P_\mathrm{e} \\
  x_\mathrm{PLM} &\leftarrow K_\mathrm{PLM}(1 - P_\mathrm{lmref})p^\mathrm{ref} \\
  x_k &\leftarrow 0 \qquad \forall k \in \{1, \dots, 6\} \\
  y_k &\leftarrow s_k\left[\text{clamp}(0;\, y_k^{\min}, y_k^{\max}) - T_y\,\text{clamp}^{-1}(0;\, R_k^{\min}, R_k^{\max})\right] \qquad \forall k \in \{1, \dots, 6\} \\
  y_\mathrm{F} &\leftarrow m + T_y\,\text{clamp}^{-1}(0;\, R_4^{\min}, R_4^{\max}) \\
  y_4 &\leftarrow m \\
  x_4 &\leftarrow \begin{cases} \text{clamp}^{-1}(y_\mathrm{F};\, y_4^{\min}, y_4^{\max}) & K_\mathrm{I4} > 0 \\ 0 & K_\mathrm{I4} = 0 \end{cases} \\
  m_\mathrm{dem} &\leftarrow \begin{cases} m & K_\mathrm{I4} > 0 \\ m + \dfrac{1}{K_\mathrm{P4}}\text{clamp}^{-1}(y_\mathrm{F};\, y_4^{\min}, y_4^{\max}) & K_\mathrm{I4} = 0 \end{cases} \\
  m^\mathrm{bias} &\leftarrow \begin{cases} m - \dfrac{1}{K_\mathrm{P7}}\text{clamp}^{-1}(m_\mathrm{dem} - y_2 - y_3;\, y_7^{\min}, y_7^{\max}) & K_\mathrm{P7} > 0 \\ m & K_\mathrm{P7} = 0 \end{cases} \\
  y_3 &\leftarrow m_\mathrm{dem} - y_2 - y_7 \qquad \text{if } K_\mathrm{P7} = 0,\ K_\mathrm{I3} > 0 \\
  y_2 &\leftarrow m_\mathrm{dem} - y_3 - y_7 \qquad \text{if } K_\mathrm{P7} = 0,\ K_\mathrm{I3} = 0 \\
  x_k &\leftarrow \text{clamp}^{-1}\left(y_k + T_y\,\text{clamp}^{-1}(0;\, R_k^{\min}, R_k^{\max});\, y_k^{\min}, y_k^{\max}\right) \qquad \text{for the supplying controller } k \\
  x_7 &\leftarrow m - m^\mathrm{bias} \\
  V^\mathrm{bias} &\leftarrow V - y_6 \\
  x_\mathrm{G} &\leftarrow \begin{cases} \text{clamp}^{-1}(V;\, V^{\min}, V^{\max}) & K_\mathrm{Igov} > 0 \\ 0 & K_\mathrm{Igov} = 0 \end{cases} \\
  e_\mathrm{G} &\leftarrow \begin{cases} 0 & K_\mathrm{Igov} > 0 \\ \dfrac{1}{K_\mathrm{Pgov}}\text{clamp}^{-1}(V;\, V^{\min}, V^{\max}) & K_\mathrm{Igov} = 0 \end{cases}
\end{aligned}
```

Initialization rejects $P_\mathrm{m} \le 0$, $p \le 0.01$, $V$ outside
$(V^{\min}, V^{\max})$, $y_\mathrm{F}$ outside $(y_4^{\min}, y_4^{\max})$, and
a fuel demand that the supplying controller cannot give within its limits.

### Output Initialization

```math
\begin{aligned}
  P^\mathrm{ref} &\leftarrow P_\mathrm{m} - P^\mathrm{aux} - \dfrac{1}{k_\mathrm{base}}\left[K_\mathrm{B}\,\text{deadband2}(-\omega;\, -d_\mathrm{bd}, d_\mathrm{bd}) + y_6\right] \\
  \omega_\mathrm{ref} &\leftarrow e_\mathrm{G} + \omega + R_\mathrm{valve}V + R_\mathrm{pelec}P^\mathrm{meas} + y_1 - y_5 - \text{clamp}(x_\mathrm{PLM};\, -1, 0)
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor | Units  | Description             | Note
--------|--------|-------------------------|-----------------------------
`pmech` | [p.u.] | Mechanical power output | $P_\mathrm{m}$ (system base)
`valve` | [p.u.] | Valve position          | $V$
`drum`  | [p.u.] | Drum pressure           | $p_\mathrm{D}$
`fuel`  | [p.u.] | Fuel flow               | $x_\mathrm{F}$
`steam` | [p.u.] | Steam generation        | $x_\mathrm{W}$

## Appendix A: `sqrtramp`

The steam flow uses a smooth $\sqrt{\max(x, 0)}$ with the CommonMath
[smoothing scale](../../../../CommonMath.md#primitives) $\mu$:

```math
\begin{aligned}
  h(x) &= \dfrac{1}{2}\left(x + \sqrt{x^2 + 10^{-12}}\right) \\
  \text{sqrtramp}(x) &= \dfrac{h(x)}{\sqrt{h(x) + \mu^{-2}}}
\end{aligned}
```
