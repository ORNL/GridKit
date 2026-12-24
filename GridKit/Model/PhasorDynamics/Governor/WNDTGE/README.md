# WNDTGE

WNDTGE is the turbine and turbine-control model of GE wind turbines: the wind
power, a rotor with one or two masses, the pitch control and compensation, the
torque control, and the power response rate limit.

## Notes

- Turbine and generator speeds are absolute per unit, not deviations. Pitch
  angles are in degrees.
- `pord` is set by the electrical controller, which must initialize first.
- The initial pitch is `PIMin` and the initial wind speed follows from the
  initial power; it is written to `vwind`. `Spdwl` is therefore not used.
- The active power control is not modeled: `Apcflg` must be 0, as in
  PowerWorld.
- WindINERTIA and WindFREE have no block in Fig. 1: `Kwi` and `wfflg` must be
  0.
- The overspeed and underspeed trips are not modeled.
- The lower limit of the pitch compensation is 0, so that it can only raise the
  pitch.
- The torque integrator stops while the power order is at `PWmin` or `PWmax`.
- The speed reference follows the drawn curve at every power; it is not capped
  above 0.75 p.u.
- The rotor model is drawn in a second PowerWorld diagram. The difference of
  its two shaft angles replaces states 8 and 10.

## Block Diagram

![WNDTGE governor block diagram](../../../../../docs/Figures/PhasorDynamics/WNDTGE/diagram.png)

Figure 1: WNDTGE governor model. Figure courtesy of the
[PowerWorld WNDTGE model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20WNDTGE.htm).

## Model Parameters

Symbol                    | Units        | JSON     | Description                                 | Typical Value | Note
--------------------------|--------------|----------|---------------------------------------------|---------------|--------------------------------------
$P^\mathrm{rate}$         | [MW]         | `Trate`  | Turbine rating                              | 100.0         | Required; Of all units together
$P_\mathrm{unit}$         | [MW]         | `Usize`  | Unit size                                   | 1.5           | 1.5 or 3.6
$v_\mathrm{init}$         | [m/s]        | `Spdwl`  | Initial wind speed                          | 14.0          | Not used
$T_p$                     | [s]          | `Tp`     | Pitch time constant                         | 0.3           |
$T_\mathrm{pc}$           | [s]          | `Tpc`    | Power control time constant                 | 0.05          |
$K_\mathrm{pp}$           | [deg/p.u.]   | `Kpp`    | Pitch-control proportional gain             | 150.0         |
$K_\mathrm{ip}$           | [deg/p.u./s] | `Kip`    | Pitch-control integral gain                 | 25.0          |
$K_\mathrm{ptrq}$         | [p.u.]       | `Kptrq`  | Torque-control proportional gain            | 3.0           |
$K_\mathrm{itrq}$         | [p.u./s]     | `Kitrq`  | Torque-control integral gain                | 0.6           |
$K_\mathrm{pc}$           | [deg/p.u.]   | `Kpc`    | Pitch-compensation proportional gain        | 3.0           |
$K_\mathrm{ic}$           | [deg/p.u./s] | `Kic`    | Pitch-compensation integral gain            | 30.0          |
$\theta^{\max}$           | [deg]        | `PIMax`  | Maximum blade pitch                         | 27.0          |
$\theta^{\min}$           | [deg]        | `PIMin`  | Minimum blade pitch                         | 0.0           |
$R_\theta$                | [deg/s]      | `PIRat`  | Blade pitch rate limit                      | 10.0          |
$P^{\max}_\mathrm{W}$     | [p.u.]       | `PWmax`  | Maximum power order                         | 1.12          |
$P^{\min}_\mathrm{W}$     | [p.u.]       | `PWmin`  | Minimum power order                         | 0.04          |
$R_P$                     | [p.u./s]     | `PWrat`  | Power order rate limit                      | 0.45          |
$H$                       | [s]          | `H`      | Rotor inertia constant                      | 4.33          | Total inertia with one mass
$N_\mathrm{mass}$         | [integer]    | `Nmass`  | Number of masses                            | 2             | 1 or 2
$H_g$                     | [s]          | `Hg`     | Generator rotor inertia constant            | 0.62          | Used with two masses
$K_\mathrm{tg}$           | [p.u./rad]   | `Ktg`    | Shaft stiffness                             | 1.11          |
$D_\mathrm{tg}$           | [p.u.]       | `Dtg`    | Shaft damping                               | 1.5           | Torque per unit speed difference
$\omega_\mathrm{base}$    | [rad/s]      | `Wbase`  | Base mechanical speed                       | 125.66        |
$T_w$                     | [s]          | `Tw`     | Rate limit washout time constant            | 1.0           |
$\mathit{apcflg}$         | [integer]    | `Apcflg` | Active power control flag                   | 0             | Must be 0
$T_\mathrm{pav}$          | [s]          | `Tpav`   | Filter time constant of the available power | 0.15          | Used by the active power control only
$P_a$                     | [p.u.]       | `Pa`     | Active power at Fa                          | 1.0           | Used by the active power control only
$P_{bc}$                  | [p.u.]       | `Pbc`    | Active power at Fb and Fc                   | 0.95          | Used by the active power control only
$P_d$                     | [p.u.]       | `Pd`     | Active power at Fd                          | 0.4           | Used by the active power control only
$F_a$                     | [p.u.]       | `Fa`     | Frequency point a                           | 0.96          | Used by the active power control only
$F_b$                     | [p.u.]       | `Fb`     | Frequency point b                           | 0.996         | Used by the active power control only
$F_c$                     | [p.u.]       | `Fc`     | Frequency point c                           | 1.004         | Used by the active power control only
$F_d$                     | [p.u.]       | `Fd`     | Frequency point d                           | 1.04          | Used by the active power control only
$P^{\max}$                | [p.u.]       | `Pmax`   | Maximum wind plant power                    | 1.0           | Limits the power setpoint
$P^{\min}$                | [p.u.]       | `Pmin`   | Minimum wind plant power                    | 0.2           | Limits the power setpoint
$K_\mathrm{wi}$           | [p.u.]       | `Kwi`    | WindINERTIA gain                            | 0.0           | Must be 0
$\mathit{db}_\mathrm{wi}$ | [p.u.]       | `dbwi`   | WindINERTIA deadband                        | 0.0025        | Used by WindINERTIA only
$T_\mathrm{lpwi}$         | [s]          | `Tlpwi`  | WindINERTIA filter time constant            | 1.0           | Used by WindINERTIA only
$T_\mathrm{wowi}$         | [s]          | `Twowi`  | WindINERTIA washout time constant           | 5.5           | Used by WindINERTIA only
$R_\mathrm{wi}^{\max}$    | [p.u./s]     | `urlwi`  | WindINERTIA up rate limit                   | 0.1           | Used by WindINERTIA only
$R_\mathrm{wi}^{\min}$    | [p.u./s]     | `drlwi`  | WindINERTIA down rate limit                 | -1.0          | Used by WindINERTIA only
$P_\mathrm{wi}^{\max}$    | [p.u.]       | `Pmxwi`  | WindINERTIA maximum power                   | 0.1           | Used by WindINERTIA only
$P_\mathrm{wi}^{\min}$    | [p.u.]       | `Pmnwi`  | WindINERTIA minimum power                   | 0.0           | Used by WindINERTIA only
$\mathit{wfflg}$          | [integer]    | `wfflg`  | WindFREE flag                               | 0             | Must be 0
$T_{d1}$                  | [s]          | `Td1`    | Delay of the active power control output    | 0.15          | Used by the active power control only
$T_\mathrm{pset}$         | [s]          | `Tpset`  | Filter time constant of the power setpoint  | 5.0           | Used by the active power control only

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_p, T_\mathrm{pc}, T_w\} \\
  P^\mathrm{rate} &> 0 \\
  K_\mathrm{pp}, K_\mathrm{ip}, K_\mathrm{ptrq}, K_\mathrm{itrq}, K_\mathrm{pc}, K_\mathrm{ic}, H_g, K_\mathrm{tg}, D_\mathrm{tg}, T_\mathrm{pav}, \mathit{db}_\mathrm{wi}, T_\mathrm{lpwi}, T_\mathrm{wowi}, T_{d1}, T_\mathrm{pset} &\ge 0 \\
  P_\mathrm{unit} &\in \{1.5, 3.6\} \\
  N_\mathrm{mass} &\in \{1, 2\} \\
  H &> 0 \\
  H_g, K_\mathrm{tg} &> 0 \quad \text{if } N_\mathrm{mass} = 2 \\
  \omega_\mathrm{base} &> 0 \\
  \theta^{\max} &> \max(0, \theta^{\min}) \\
  R_\theta &> 0 \\
  P^{\min}_\mathrm{W} &< P^{\max}_\mathrm{W} \\
  R_P &> 0 \\
  P^{\min} &\le P^{\max} \\
  \mathit{apcflg} &= 0 \\
  K_\mathrm{wi} &= 0 \\
  \mathit{wfflg} &= 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{P^\mathrm{rate}} \\
  s_2 &= \begin{cases} 1 & N_\mathrm{mass} = 2 \\
  0 & N_\mathrm{mass} = 1 \end{cases} \\
  k_g &= \begin{cases} \dfrac{1}{2H_g} & N_\mathrm{mass} = 2 \\
  0 & N_\mathrm{mass} = 1 \end{cases} \\
  \dfrac{\rho A_r}{2} &= \begin{cases} 0.00159 & P_\mathrm{unit} = 1.5 \\
  0.00145 & P_\mathrm{unit} = 3.6 \end{cases} \\
  K_b &= \begin{cases} 56.6 & P_\mathrm{unit} = 1.5 \\
  69.5 & P_\mathrm{unit} = 3.6 \end{cases} \\
  P_\mathrm{stl} &= \min(\max(1, P^{\min}), P^{\max})
\end{aligned}
```

## Model Ports

Name     | Port   | Init    | Description
---------|--------|---------|------------------------------------------
`pelec`  | Input  | Known   | Electrical power; required
`pdbr`   | Input  | Known   | Power of the dynamic braking resistor
`vwind`  | Input  | Unknown | Wind speed
`pord`   | Output | Known   | Active-power order output; required
`speedt` | Output | Known   | Turbine speed output, absolute per unit
`speedg` | Output | Known   | Generator speed output, absolute per unit

## Model Variables

### Internal Variables

#### Differential

Symbol                  | Units  | Description                       | Note
------------------------|--------|-----------------------------------|--------------------------------------------------------
$\theta$                | [deg]  | Blade pitch angle                 | State 1 in Fig. 1
$x_p$                   | [deg]  | Pitch-control integrator          | State 2 in Fig. 1
$x_T$                   | [p.u.] | Torque-control integrator         | State 3 in Fig. 1; component base
$x_c$                   | [deg]  | Pitch-compensation integrator     | State 4 in Fig. 1
$P_\mathrm{o}$          | [p.u.] | Power order before the rate limit | State 5 in Fig. 1; component base
$\omega_\mathrm{ref}$   | [p.u.] | Speed reference                   | State 6 in Fig. 1; absolute
$\omega_t$              | [p.u.] | Turbine speed                     | State 7 in Fig. 1; absolute; published through `speedt`
$\theta_\mathrm{shaft}$ | [rad]  | Shaft angle                       | State 8 minus state 10 in Fig. 1
$\omega_g$              | [p.u.] | Generator speed                   | State 9 in Fig. 1; absolute; published through `speedg`
$x_w$                   | [p.u.] | Washout state                     | State 11 in Fig. 1; component base

#### Algebraic

Symbol                | Units  | Description        | Note
----------------------|--------|--------------------|--------------------------------------
$\lambda$             | [p.u.] | Tip speed ratio    |
$P_\mathrm{m}$        | [p.u.] | Mechanical power   | System base
$\theta_\mathrm{cmd}$ | [deg]  | Pitch command      |
$P_\mathrm{ord}$      | [p.u.] | Active-power order | System base; published through `pord`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                           | Note
-----------------|--------|---------------------------------------|---------------------------------
$P_\mathrm{e}$   | [p.u.] | Electrical power                      | Signal port `pelec`; system base
$P_\mathrm{dbr}$ | [p.u.] | Power of the dynamic braking resistor | Signal port `pdbr`; system base
$v_w$            | [m/s]  | Wind speed                            | Signal port `vwind`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`ramp`](../../../../CommonMath.md#ramp), [`slew`](../../../../CommonMath.md#slew).

```math
\begin{aligned}
  e_\omega &= \omega_g - \omega_\mathrm{ref} \\
  e_P &= P_\mathrm{o} - P_\mathrm{stl} \\
  T_\mathrm{m} &= \dfrac{k_\mathrm{base}P_\mathrm{m}}{\omega_t} \\
  T_\mathrm{e} &= \dfrac{k_\mathrm{base}}{\omega_g}(P_\mathrm{e} + P_\mathrm{dbr}) \\
  T_\mathrm{shaft} &= K_\mathrm{tg}\theta_\mathrm{shaft} + D_\mathrm{tg}(\omega_t - \omega_g) \\
  a_t &= \dfrac{1}{2H}\left[T_\mathrm{m} - s_2 T_\mathrm{shaft} - (1 - s_2)T_\mathrm{e}\right] \\
  f_P &= \dfrac{1}{T_\mathrm{pc}}\left[(K_\mathrm{ptrq}e_\omega + x_T)\omega_g - P_\mathrm{o}\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{\theta} + \text{antiwindup}\left(\theta, \text{slew}\left(\dfrac{1}{T_p}(\theta_\mathrm{cmd} - \theta);\, R_\theta\right);\, \theta^{\min}, \theta^{\max}\right) \\
  0 &= -\dot{x}_p + \text{antiwindup}(x_p, K_\mathrm{ip}e_\omega;\, \theta^{\min}, \theta^{\max}) \\
  0 &= -\dot{x}_T + \text{antiwindup}(P_\mathrm{o}, K_\mathrm{itrq}e_\omega;\, P^{\min}_\mathrm{W}, P^{\max}_\mathrm{W}) \\
  0 &= -\dot{x}_c + \text{antiwindup}(x_c, K_\mathrm{ic}e_P;\, 0, \theta^{\max}) \\
  0 &= -\dot{P}_\mathrm{o} + \text{antiwindup}\left(P_\mathrm{o}, \text{slew}(f_P;\, R_P);\, P^{\min}_\mathrm{W}, P^{\max}_\mathrm{W}\right) \\
  0 &= -\dot{\omega}_\mathrm{ref} + \dfrac{1}{5}\left[-0.67(k_\mathrm{base}P_\mathrm{e})^2 + 1.42k_\mathrm{base}P_\mathrm{e} + 0.51 - \omega_\mathrm{ref}\right] \\
  0 &= -\dot{\omega}_t + a_t \\
  0 &= -\dot{\theta}_\mathrm{shaft} + \omega_\mathrm{base}(\omega_t - \omega_g) \\
  0 &= -\dot{\omega}_g + k_g(T_\mathrm{shaft} - T_\mathrm{e}) + (1 - s_2)a_t \\
  0 &= -\dot{x}_w + \dfrac{1}{T_w}\left[\text{ramp}(e_P) - x_w\right]
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -\lambda + \dfrac{K_b\omega_t}{v_w} \\
  0 &= -k_\mathrm{base} P_\mathrm{m} + \dfrac{\rho A_r}{2}v_w^3 C_p(\lambda, \theta) \\
  0 &= -\theta_\mathrm{cmd} + \text{clamp}(x_p + K_\mathrm{pp}e_\omega;\, \theta^{\min}, \theta^{\max}) + \text{clamp}(x_c + K_\mathrm{pc}e_P;\, 0, \theta^{\max}) \\
  0 &= -k_\mathrm{base} P_\mathrm{ord} + P_\mathrm{o} - x_w
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  P_\mathrm{ord} &\leftarrow \text{active-power order} \\
  P_\mathrm{e} &\leftarrow \text{electrical power} \\
  P_\mathrm{dbr} &\leftarrow \text{power of the dynamic braking resistor or 0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  \omega_\mathrm{ref} &\leftarrow -0.67(k_\mathrm{base}P_\mathrm{e})^2 + 1.42k_\mathrm{base}P_\mathrm{e} + 0.51 \\
  \omega_t &\leftarrow \omega_\mathrm{ref} \\
  \omega_g &\leftarrow \omega_\mathrm{ref} \\
  P_\mathrm{load} &\leftarrow k_\mathrm{base}(P_\mathrm{e} + P_\mathrm{dbr}) \\
  P_\mathrm{m} &\leftarrow \dfrac{P_\mathrm{load}}{k_\mathrm{base}} \\
  \theta_\mathrm{shaft} &\leftarrow \begin{cases} \dfrac{P_\mathrm{load}}{K_\mathrm{tg}\omega_g} & N_\mathrm{mass} = 2 \\ 0 & N_\mathrm{mass} = 1 \end{cases} \\
  \theta &\leftarrow \theta^{\min} \\
  v &\leftarrow \text{root of } \dfrac{\rho A_r}{2}v_w^3 C_p\left(\dfrac{K_b\omega_t}{v_w}, \theta\right) = P_\mathrm{load} \text{ with } 4 < \dfrac{K_b\omega_t}{v_w} < 13 \\
  \lambda &\leftarrow \dfrac{K_b\omega_t}{v} \\
  P_r &\leftarrow k_\mathrm{base}P_\mathrm{ord} \\
  P_\mathrm{o} &\leftarrow \text{min}^{-1}(P_r;\, P_\mathrm{stl}) \\
  x_w &\leftarrow \text{ramp}(P_\mathrm{o} - P_\mathrm{stl}) \\
  x_T &\leftarrow \dfrac{P_\mathrm{o}}{\omega_g} \\
  x_c &\leftarrow -0.15 \\
  \theta_\mathrm{cmd} &\leftarrow \theta \\
  x_p &\leftarrow \text{clamp}^{-1}(\theta;\, \theta^{\min}, \theta^{\max})
\end{aligned}
```

The offset $-0.15$ closes the smooth limit, so $x_c$ starts at rest at its
lower limit. The pitch at its limit is inverted $10^{-12}$ inside it.

Initialization rejects a power without a wind speed, $P_\mathrm{o} >
P_\mathrm{stl}$, and $P_\mathrm{o}$ outside $[P^{\min}_\mathrm{W},
P^{\max}_\mathrm{W}]$.

### Output Initialization

```math
\begin{aligned}
  v_w &\leftarrow v
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor  | Units  | Description        | Note
---------|--------|--------------------|---------------------------------
`pord`   | [p.u.] | Active-power order | $P_\mathrm{ord}$ (system base)
`pmech`  | [p.u.] | Mechanical power   | $P_\mathrm{m}$ (system base)
`theta`  | [deg]  | Blade pitch angle  | $\theta$
`speedt` | [p.u.] | Turbine speed      | $\omega_t$ (absolute)
`speedg` | [p.u.] | Generator speed    | $\omega_g$ (absolute)
`wref`   | [p.u.] | Speed reference    | $\omega_\mathrm{ref}$ (absolute)
`twist`  | [rad]  | Shaft angle        | $\theta_\mathrm{shaft}$

## Appendix A: Wind Power Coefficient

```math
\begin{aligned}
  C_p(\lambda, \theta) &= \sum_{i=0}^{4}\sum_{j=0}^{4} \alpha_{ij}\theta^i\lambda^j
\end{aligned}
```

PowerWorld refers to charts for the coefficients. The rotor constants and the
polynomial follow Price and Sanchez-Gasca (IEEE PSCE 2006); the values below
come from the literature on the GE wind-turbine model.

$i$ | $\alpha_{i0}$ | $\alpha_{i1}$ | $\alpha_{i2}$ | $\alpha_{i3}$ | $\alpha_{i4}$
----|---------------|---------------|---------------|---------------|--------------
0   | $-4.1909\times 10^{-1}$ | $2.1808\times 10^{-1}$ | $-1.2406\times 10^{-2}$ | $-1.3365\times 10^{-4}$ | $1.1524\times 10^{-5}$
1   | $-6.7606\times 10^{-2}$ | $6.0405\times 10^{-2}$ | $-1.3934\times 10^{-2}$ | $1.0683\times 10^{-3}$ | $-2.3895\times 10^{-5}$
2   | $1.5727\times 10^{-2}$ | $-1.0996\times 10^{-2}$ | $2.1495\times 10^{-3}$ | $-1.4855\times 10^{-4}$ | $2.7937\times 10^{-6}$
3   | $-8.6018\times 10^{-4}$ | $5.7051\times 10^{-4}$ | $-1.0479\times 10^{-4}$ | $5.9924\times 10^{-6}$ | $-8.9194\times 10^{-8}$
4   | $1.4787\times 10^{-5}$ | $-9.4839\times 10^{-6}$ | $1.6167\times 10^{-6}$ | $-7.1535\times 10^{-8}$ | $4.9686\times 10^{-10}$
