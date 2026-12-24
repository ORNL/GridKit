# SCL2C

SCL2C is the IEEE 421.5-2016 stator current limiter. An inverse-time timer
lowers the current reference from its instantaneous to its thermal limit. One
PID controller with two limited lead-lag stages lowers the excitation of an
overexcited machine, and another raises the excitation of an underexcited
machine.

## Notes

- $V_\mathrm{scl}$ is the sum of both branches and suits a summing junction.
  $V_\mathrm{SCLoel}$ suits a low-value gate and $V_\mathrm{SCLuel}$ a
  high-value gate. Wire either the sum or the two branches.
- An inactive overexcited branch rests at the smallest of its three maxima, and
  an inactive underexcited branch at the largest of its three minima. Zero
  suits the sum. The gates need maxima above and minima below the signal of the
  exciter.
- The overexcited branch acts only when the reactive current exceeds
  $I_\mathrm{Qmin}$ and the voltage exceeds $V_\mathrm{Tmin}$, and the
  underexcited branch only when the reactive current is below
  $I_\mathrm{Qmax}$.
- The fixed timer inputs follow Fig. 1: `Fixedru` applies at or below pickup
  and `Fixedrd` above it. The PowerWorld page text describes them the other way
  round.
- The activation delays `TenOEL` and `TenUEL` must be 0, so both branches are
  always enabled. The parameters `Ireset`, `Toff` and `ITHoff` of the
  deactivation are then unused.
- PowerWorld lists the parameters of this model on the page of SCL1C.
- The rule $r$ of the active-current correction is defined in [Appendix
  B](#appendix-b-active-current-correction).
- The rules $\text{clamp}_\mathrm{n}$ and $\text{antiwindup}_\mathrm{n}$ are
  defined in [Appendix A](#appendix-a-sharp-limits).

## Block Diagram

![SCL2C limiter block diagram](../../../../../docs/Figures/PhasorDynamics/SCL2C/diagram.png)

Figure 1: SCL2C limiter model. Figure courtesy of the
[PowerWorld SCL2C model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Stator%20Current%20Limiter:%20SCL2C.htm).

## Model Parameters

Symbol                     | Units      | JSON       | Description                                            | Typical Value | Note
---------------------------|------------|------------|--------------------------------------------------------|---------------|-----------------------------------------------------------
$S^\mathrm{rate}$          | [MVA]      | `mva`      | Machine power base                                     | 100.0         | Machine rating
$T_\mathrm{B1OEL}$         | [s]        | `TB1oel`   | Lag time constant of the second overexcited lead-lag   | 0.0           |
$T_\mathrm{C1OEL}$         | [s]        | `TC1oel`   | Lead time constant of the second overexcited lead-lag  | 0.0           |
$T_\mathrm{B2OEL}$         | [s]        | `TB2oel`   | Lag time constant of the first overexcited lead-lag    | 0.0           |
$T_\mathrm{C2OEL}$         | [s]        | `TC2oel`   | Lead time constant of the first overexcited lead-lag   | 0.0           |
$K_\mathrm{POEL}$          | [p.u.]     | `KPoel`    | Overexcited proportional gain                          | 0.1           |
$K_\mathrm{IOEL}$          | [p.u./s]   | `KIoel`    | Overexcited integral gain                              | 0.1           |
$K_\mathrm{DOEL}$          | [p.u.-s]   | `KDoel`    | Overexcited derivative gain                            | 0.0           |
$T_\mathrm{DOEL}$          | [s]        | `TDoel`    | Overexcited derivative time constant                   | 0.1           |
$V_{\mathrm{OEL}3}^{\max}$ | [p.u.]     | `VOELmax3` | Maximum overexcited PID controller output              | 0.0           |
$V_{\mathrm{OEL}3}^{\min}$ | [p.u.]     | `VOELmin3` | Minimum overexcited PID controller output              | -0.2          |
$V_{\mathrm{OEL}2}^{\max}$ | [p.u.]     | `VOELmax2` | Maximum overexcited first lead-lag output              | 0.0           |
$V_{\mathrm{OEL}2}^{\min}$ | [p.u.]     | `VOELmin2` | Minimum overexcited first lead-lag output              | -0.2          |
$V_{\mathrm{OEL}1}^{\max}$ | [p.u.]     | `VOELmax1` | Maximum overexcited limiter output                     | 0.0           |
$V_{\mathrm{OEL}1}^{\min}$ | [p.u.]     | `VOELmin1` | Minimum overexcited limiter output                     | -0.2          |
$T_\mathrm{B1UEL}$         | [s]        | `TB1uel`   | Lag time constant of the second underexcited lead-lag  | 0.0           |
$T_\mathrm{C1UEL}$         | [s]        | `TC1uel`   | Lead time constant of the second underexcited lead-lag | 0.0           |
$T_\mathrm{B2UEL}$         | [s]        | `TB2uel`   | Lag time constant of the first underexcited lead-lag   | 0.0           |
$T_\mathrm{C2UEL}$         | [s]        | `TC2uel`   | Lead time constant of the first underexcited lead-lag  | 0.0           |
$K_\mathrm{PUEL}$          | [p.u.]     | `KPuel`    | Underexcited proportional gain                         | 0.1           |
$K_\mathrm{IUEL}$          | [p.u./s]   | `KIuel`    | Underexcited integral gain                             | 0.1           |
$K_\mathrm{DUEL}$          | [p.u.-s]   | `KDuel`    | Underexcited derivative gain                           | 0.0           |
$T_\mathrm{DUEL}$          | [s]        | `TDuel`    | Underexcited derivative time constant                  | 0.1           |
$V_{\mathrm{UEL}3}^{\max}$ | [p.u.]     | `VUELmax3` | Maximum underexcited PID controller output             | 0.2           |
$V_{\mathrm{UEL}3}^{\min}$ | [p.u.]     | `VUELmin3` | Minimum underexcited PID controller output             | 0.0           |
$V_{\mathrm{UEL}2}^{\max}$ | [p.u.]     | `VUELmax2` | Maximum underexcited first lead-lag output             | 0.2           |
$V_{\mathrm{UEL}2}^{\min}$ | [p.u.]     | `VUELmin2` | Minimum underexcited first lead-lag output             | 0.0           |
$V_{\mathrm{UEL}1}^{\max}$ | [p.u.]     | `VUELmax1` | Maximum underexcited limiter output                    | 0.2           |
$V_{\mathrm{UEL}1}^{\min}$ | [p.u.]     | `VUELmin1` | Minimum underexcited limiter output                    | 0.0           |
$I_\mathrm{reset}$         | [p.u.]     | `Ireset`   | Reference bias of a disabled limiter                   | 100.0         | Unused
$T_\mathrm{enO}$           | [s]        | `TenOEL`   | Overexcited activation delay                           | 0.0           | Must be 0
$T_\mathrm{enU}$           | [s]        | `TenUEL`   | Underexcited activation delay                          | 0.0           | Must be 0
$T_\mathrm{off}$           | [s]        | `Toff`     | Deactivation delay                                     | 0.0           | Unused
$I_\mathrm{THoff}$         | [p.u.]     | `ITHoff`   | Deactivation threshold                                 | 0.0           | Unused
$T_\mathrm{IQOEL}$         | [s]        | `TIQoel`   | Overexcited reactive-current time constant             | 0.02          |
$K_\mathrm{IQOEL}$         | [p.u.]     | `KIQoel`   | Overexcited reactive-current scaling factor            | 1.0           |
$T_\mathrm{IPOEL}$         | [s]        | `TIPoel`   | Overexcited active-current time constant               | 0.02          |
$K_\mathrm{IPOEL}$         | [p.u.]     | `KIPoel`   | Overexcited active-current scaling factor              | 1.0           |
$T_\mathrm{IQUEL}$         | [s]        | `TIQuel`   | Underexcited reactive-current time constant            | 0.02          |
$K_\mathrm{IQUEL}$         | [p.u.]     | `KIQuel`   | Underexcited reactive-current scaling factor           | 1.0           |
$T_\mathrm{IPUEL}$         | [s]        | `TIPuel`   | Underexcited active-current time constant              | 0.02          |
$K_\mathrm{IPUEL}$         | [p.u.]     | `KIPuel`   | Underexcited active-current scaling factor             | 1.0           |
$T_\mathrm{IT}$            | [s]        | `TITscl`   | Stator-current time constant                           | 0.02          |
$I_\mathrm{TF}$            | [p.u.]     | `ITFpu`    | Pickup level of the timer                              | 1.05          | Component base
$I_\mathrm{inst}$          | [p.u.]     | `Iinst`    | Instantaneous limit                                    | 1.4           | Component base
$I_\mathrm{instU}$         | [p.u.]     | `IinstUEL` | Underexcited instantaneous limit                       | 1.1           | Component base
$I_\mathrm{lim}$           | [p.u.]     | `Ilim`     | Thermal limit                                          | 1.0           | Component base
$T_\mathrm{A}$             | [s]        | `TAoel`    | Reference filter time constant                         | 0.04          |
$c_1$                      | [exponent] | `c1`       | Exponent of the ramp-rate characteristic               | 1.0           |
$K_1$                      | [p.u./s]   | `K1`       | Gain of the ramp-rate characteristic                   | -1.0          | Must be negative when `SW1` is nonzero
$c_2$                      | [exponent] | `c2`       | Exponent of the timer characteristic                   | 2.0           |
$K_2$                      | [p.u.]     | `K2`       | Gain of the timer characteristic                       | 1.0           |
$V_\mathrm{INV}^{\max}$    | [p.u.]     | `VINVmax`  | Maximum inverse-time output                            | 10.0          |
$V_\mathrm{INV}^{\min}$    | [p.u.]     | `VINVmin`  | Minimum inverse-time output                            | -1.0          |
$F_\mathrm{RU}$            | [p.u.]     | `Fixedru`  | Fixed timer input at or below pickup                   | 0.0           |
$F_\mathrm{RD}$            | [p.u.]     | `Fixedrd`  | Fixed timer input above pickup                         | 0.0           |
$T_\mathrm{SCL}$           | [s]        | `TSCL`     | Timer reference                                        | 30.0          |
$T^{\max}$                 | [s]        | `Tmax`     | Maximum timer level                                    | 33.0          |
$T^{\min}$                 | [s]        | `Tmin`     | Minimum timer level                                    | 0.0           |
$K_\mathrm{FB}$            | [p.u.]     | `KFB`      | Timer feedback gain                                    | 0.0           |
$I_\mathrm{SW1}$           | [integer]  | `SW1`      | Ramp-rate selector                                     | 0             | 0: `Kru` and `Krd`, otherwise the ramp-rate characteristic
$K_\mathrm{RD}$            | [p.u./s]   | `Krd`      | Ramp-down rate of the reference                        | -1.0          | Must be negative when `SW1` is 0
$K_\mathrm{RU}$            | [p.u./s]   | `Kru`      | Ramp-up rate of the reference                          | 1.0           | Must be positive when `SW1` is 0
$K_\mathrm{ZRU}$           | [p.u.]     | `KZRU`     | Release threshold of the reference                     | 0.99          | Fraction of `TSCL`
$T_\mathrm{VT}$            | [s]        | `TVTscl`   | Terminal-voltage time constant                         | 0.02          |
$V_\mathrm{Tmin}$          | [p.u.]     | `VTmin`    | Minimum voltage of the overexcited branch              | 0.9           |
$V_\mathrm{Treset}$        | [p.u.]     | `VTreset`  | Voltage that ramps the reference down                  | 0.8           |
$I_\mathrm{Qmin}$          | [p.u.]     | `IQminOEL` | Minimum reactive current of the overexcited branch     | 0.0           | Component base
$I_\mathrm{Qmax}$          | [p.u.]     | `IQmaxUEL` | Maximum reactive current of the underexcited branch    | 0.0           | Component base
$K_\mathrm{Pref}$          | [p.u.]     | `KPref`    | Active-current scaling factor of the reference         | 0.0           | Zero or less disables the correction

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{B1OEL}, T_\mathrm{B2OEL}, T_\mathrm{DOEL}, T_\mathrm{B1UEL}, T_\mathrm{B2UEL}, T_\mathrm{DUEL}, T_\mathrm{IQOEL}, T_\mathrm{IPOEL}, T_\mathrm{IQUEL}, T_\mathrm{IPUEL}, T_\mathrm{IT}, T_\mathrm{A}, T_\mathrm{VT}\} \\
  S^\mathrm{rate} &> 0 \\
  T_\mathrm{C1OEL}, T_\mathrm{C2OEL}, K_\mathrm{POEL}, K_\mathrm{IOEL}, K_\mathrm{DOEL}, T_\mathrm{C1UEL}, T_\mathrm{C2UEL}, K_\mathrm{PUEL}, K_\mathrm{IUEL}, K_\mathrm{DUEL}, T_\mathrm{enO}, T_\mathrm{enU}, T_\mathrm{off}, K_\mathrm{IQOEL}, K_\mathrm{IPOEL}, K_\mathrm{IQUEL}, K_\mathrm{IPUEL}, c_1, c_2, K_2, K_\mathrm{FB} &\ge 0 \\
  T_\mathrm{enO}, T_\mathrm{enU} &= 0 \\
  K_\mathrm{IQOEL} + K_\mathrm{IPOEL}, K_\mathrm{IQUEL} + K_\mathrm{IPUEL} &> 0 \\
  I_\mathrm{instU} &> 0 \\
  I_\mathrm{TF}, T_\mathrm{SCL} &> 0 \\
  I_\mathrm{lim} &< I_\mathrm{inst} \\
  V_\mathrm{INV}^{\min} &< V_\mathrm{INV}^{\max} \\
  T^{\min} &< T^{\max} \\
  K_\mathrm{RD} < 0 &< K_\mathrm{RU} \quad \text{if } I_\mathrm{SW1} = 0 \\
  K_1 < 0 &< c_1 \quad \text{if } I_\mathrm{SW1} \ne 0 \\
  K_\mathrm{POEL} + K_\mathrm{IOEL} &> 0 \\
  V_{\mathrm{OEL}3}^{\min} &< V_{\mathrm{OEL}3}^{\max} \\
  V_{\mathrm{OEL}2}^{\min} &< V_{\mathrm{OEL}2}^{\max} \\
  V_{\mathrm{OEL}1}^{\min} &< V_{\mathrm{OEL}1}^{\max} \\
  K_\mathrm{PUEL} + K_\mathrm{IUEL} &> 0 \\
  V_{\mathrm{UEL}3}^{\min} &< V_{\mathrm{UEL}3}^{\max} \\
  V_{\mathrm{UEL}2}^{\min} &< V_{\mathrm{UEL}2}^{\max} \\
  V_{\mathrm{UEL}1}^{\min} &< V_{\mathrm{UEL}1}^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{rate}} \\
  s_\mathrm{inv} &= \begin{cases} 1 & I_\mathrm{SW1} \ne 0 \\
  0 & \text{otherwise} \end{cases} \\
  k_T &= \dfrac{15}{T_\mathrm{SCL}} \\
  s_\mathrm{P} &= \begin{cases} 1 & K_\mathrm{Pref} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  I_{\min} &= 10^{-4}
\end{aligned}
```

## Model Ports

Name      | Port   | Init  | Description
----------|--------|-------|--------------------------------------------------------
`bus`     | Bus    | Known | Terminal bus voltage
`ir`      | Input  | Known | Machine terminal current, real component; required
`ii`      | Input  | Known | Machine terminal current, imaginary component; required
`vscl`    | Output | Known | Stator current limiter output
`vscluel` | Output | Known | Output of the underexcited branch
`vscloel` | Output | Known | Output of the overexcited branch

## Model Variables

### Internal Variables

#### Differential

Symbol             | Units  | Description                                          | Note
-------------------|--------|------------------------------------------------------|---------------------------------------------
$I_\mathrm{PU}$    | [p.u.] | Filtered active current of the underexcited branch   | State 1 in Fig. 1; component base
$I_\mathrm{QU}$    | [p.u.] | Filtered reactive current of the underexcited branch | State 2 in Fig. 1; positive when overexcited
$I_\mathrm{PO}$    | [p.u.] | Filtered active current of the overexcited branch    | State 3 in Fig. 1; component base
$I_\mathrm{QO}$    | [p.u.] | Filtered reactive current of the overexcited branch  | State 4 in Fig. 1; positive when overexcited
$V_\mathrm{TF}$    | [p.u.] | Filtered terminal voltage                            | State 5 in Fig. 1
$I_\mathrm{ref,f}$ | [p.u.] | Filtered reference                                   | State 6 in Fig. 1
$I_\mathrm{pu}$    | [p.u.] | Filtered stator current                              | State 7 in Fig. 1; component base
$T_\mathrm{lim}$   | [s]    | Timer level                                          | State 8 in Fig. 1
$I_\mathrm{ref}$   | [p.u.] | Ramped reference                                     | State 9 in Fig. 1
$x_\mathrm{IO}$    | [p.u.] | Integral state of the overexcited branch             | State 10 in Fig. 1
$x_\mathrm{DO}$    | [p.u.] | Derivative state of the overexcited branch           | State 11 in Fig. 1
$x_\mathrm{L2O}$   | [p.u.] | First lead-lag state of the overexcited branch       | State 12 in Fig. 1
$x_\mathrm{L1O}$   | [p.u.] | Second lead-lag state of the overexcited branch      | State 13 in Fig. 1
$x_\mathrm{IU}$    | [p.u.] | Integral state of the underexcited branch            | State 14 in Fig. 1
$x_\mathrm{DU}$    | [p.u.] | Derivative state of the underexcited branch          | State 15 in Fig. 1
$x_\mathrm{L2U}$   | [p.u.] | First lead-lag state of the underexcited branch      | State 16 in Fig. 1
$x_\mathrm{L1U}$   | [p.u.] | Second lead-lag state of the underexcited branch     | State 17 in Fig. 1

#### Algebraic

Symbol              | Units  | Description                                                     | Note
--------------------|--------|-----------------------------------------------------------------|----------------------------
$e_\mathrm{O}$      | [p.u.] | Error of the overexcited branch                                 | Negative when limiting
$e_\mathrm{U}$      | [p.u.] | Error of the underexcited branch                                | Positive when limiting
$V_\mathrm{PIDO}$   | [p.u.] | Limited PID controller output of the overexcited branch         |
$V_\mathrm{L2O}$    | [p.u.] | Limited output of the first lead-lag of the overexcited branch  |
$V_\mathrm{PIDU}$   | [p.u.] | Limited PID controller output of the underexcited branch        |
$V_\mathrm{L2U}$    | [p.u.] | Limited output of the first lead-lag of the underexcited branch |
$V_\mathrm{scl}$    | [p.u.] | Limiter output                                                  | Published through `vscl`
$V_\mathrm{SCLuel}$ | [p.u.] | Output of the underexcited branch                               | Published through `vscluel`
$V_\mathrm{SCLoel}$ | [p.u.] | Output of the overexcited branch                                | Published through `vscloel`

### External Variables

#### Differential

None.

#### Algebraic

Symbol | Units  | Description                                   | Note
-------|--------|-----------------------------------------------|------------------------------
$V_r$  | [p.u.] | Terminal voltage, real component              | Bus input
$V_i$  | [p.u.] | Terminal voltage, imaginary component         | Bus input
$I_r$  | [p.u.] | Machine terminal current, real component      | Signal port `ir`; system base
$I_i$  | [p.u.] | Machine terminal current, imaginary component | Signal port `ii`; system base

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`below`](../../../../CommonMath.md#below), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  I_\mathrm{ACTO} &= \sqrt{K_\mathrm{IPOEL}^2 I_\mathrm{PO}^2 + K_\mathrm{IQOEL}^2 I_\mathrm{QO}^2 + I_{\min}^2} \\
  I_\mathrm{ACTU} &= \sqrt{K_\mathrm{IPUEL}^2 I_\mathrm{PU}^2 + K_\mathrm{IQUEL}^2 I_\mathrm{QU}^2 + I_{\min}^2} \\
  s_F &= \text{above}(I_\mathrm{pu};\, I_\mathrm{TF}) \\
  I_\mathrm{ERRinv1} &= K_1\left[\left(\dfrac{I_\mathrm{pu}}{I_\mathrm{TF}}\right)^{c_1} - 1\right] \\
  I_\mathrm{ERRinv2} &= \text{clamp}\left(K_2\left[\left(\dfrac{I_\mathrm{pu}}{I_\mathrm{TF}}\right)^{c_2} - 1\right];\, V_\mathrm{INV}^{\min}, V_\mathrm{INV}^{\max}\right) \\
  W &= F_\mathrm{RU} + s_F(F_\mathrm{RD} - F_\mathrm{RU}) + I_\mathrm{ERRinv2} \\
  T_\mathrm{err} &= T_\mathrm{SCL} - T_\mathrm{lim} \\
  s_U &= \sigma\left(k_T(T_\mathrm{err} - K_\mathrm{ZRU} T_\mathrm{SCL})\right) \\
  s_D &= \sigma\left(-k_T T_\mathrm{err}\right) \\
  s_L &= s_D + (1 - s_D)\,\text{below}(V_\mathrm{TF};\, V_\mathrm{Treset}) \\
  C &= K_\mathrm{RU} + s_\mathrm{inv}(I_\mathrm{ERRinv1} - K_\mathrm{RU}) \\
  D &= K_\mathrm{RD} + s_\mathrm{inv}(I_\mathrm{ERRinv1} - K_\mathrm{RD}) \\
  Z &= s_U C + (1 - s_U)\,s_L D \\
  u_\mathrm{PIDO} &= K_\mathrm{POEL} e_\mathrm{O} + x_\mathrm{IO} + \dfrac{K_\mathrm{DOEL}}{T_\mathrm{DOEL}}(e_\mathrm{O} - x_\mathrm{DO}) \\
  u_\mathrm{L2O} &= \text{leadlag}(V_\mathrm{PIDO}, x_\mathrm{L2O}; T_\mathrm{C2OEL}, T_\mathrm{B2OEL}) \\
  u_\mathrm{L1O} &= \text{leadlag}(V_\mathrm{L2O}, x_\mathrm{L1O}; T_\mathrm{C1OEL}, T_\mathrm{B1OEL}) \\
  u_\mathrm{PIDU} &= K_\mathrm{PUEL} e_\mathrm{U} + x_\mathrm{IU} + \dfrac{K_\mathrm{DUEL}}{T_\mathrm{DUEL}}(e_\mathrm{U} - x_\mathrm{DU}) \\
  u_\mathrm{L2U} &= \text{leadlag}(V_\mathrm{PIDU}, x_\mathrm{L2U}; T_\mathrm{C2UEL}, T_\mathrm{B2UEL}) \\
  u_\mathrm{L1U} &= \text{leadlag}(V_\mathrm{L2U}, x_\mathrm{L1U}; T_\mathrm{C1UEL}, T_\mathrm{B1UEL})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{I}_\mathrm{PU} + \dfrac{1}{T_\mathrm{IPUEL}}\left[\dfrac{k_\mathrm{base}}{E_C}(V_r I_r + V_i I_i) - I_\mathrm{PU}\right] \\
  0 &= -\dot{I}_\mathrm{QU} + \dfrac{1}{T_\mathrm{IQUEL}}\left[\dfrac{k_\mathrm{base}}{E_C}(V_i I_r - V_r I_i) - I_\mathrm{QU}\right] \\
  0 &= -\dot{I}_\mathrm{PO} + \dfrac{1}{T_\mathrm{IPOEL}}\left[\dfrac{k_\mathrm{base}}{E_C}(V_r I_r + V_i I_i) - I_\mathrm{PO}\right] \\
  0 &= -\dot{I}_\mathrm{QO} + \dfrac{1}{T_\mathrm{IQOEL}}\left[\dfrac{k_\mathrm{base}}{E_C}(V_i I_r - V_r I_i) - I_\mathrm{QO}\right] \\
  0 &= -\dot{V}_\mathrm{TF} + \dfrac{1}{T_\mathrm{VT}}(E_C - V_\mathrm{TF}) \\
  0 &= -\dot{I}_\mathrm{ref,f} + \dfrac{1}{T_\mathrm{A}}\left[r(I_\mathrm{ref}, K_\mathrm{Pref} I_\mathrm{PO}) - I_\mathrm{ref,f}\right] \\
  0 &= -\dot{I}_\mathrm{pu} + \dfrac{1}{T_\mathrm{IT}}\left[\sqrt{k_\mathrm{base}^2\left(I_r^2 + I_i^2\right) + I_{\min}^2} - I_\mathrm{pu}\right] \\
  0 &= -\dot{T}_\mathrm{lim} + \text{antiwindup}_\mathrm{n}(T_\mathrm{lim}, W - K_\mathrm{FB} T_\mathrm{lim};\, T^{\min}, T^{\max}) \\
  0 &= -\dot{I}_\mathrm{ref} + \text{antiwindup}_\mathrm{n}(I_\mathrm{ref}, Z;\, I_\mathrm{lim}, I_\mathrm{inst}) \\
  0 &= -\dot{x}_\mathrm{IO} + K_\mathrm{IOEL}\,\text{antiwindup}_\mathrm{n}\left(u_\mathrm{PIDO}, e_\mathrm{O};\, V_{\mathrm{OEL}3}^{\min}, V_{\mathrm{OEL}3}^{\max}\right) \\
  0 &= -\dot{x}_\mathrm{DO} + \dfrac{1}{T_\mathrm{DOEL}}(e_\mathrm{O} - x_\mathrm{DO}) \\
  0 &= -\dot{x}_\mathrm{L2O} + \text{antiwindup}_\mathrm{n}\left(u_\mathrm{L2O}, \dfrac{1}{T_\mathrm{B2OEL}}(V_\mathrm{PIDO} - x_\mathrm{L2O});\, V_{\mathrm{OEL}2}^{\min}, V_{\mathrm{OEL}2}^{\max}\right) \\
  0 &= -\dot{x}_\mathrm{L1O} + \text{antiwindup}_\mathrm{n}\left(u_\mathrm{L1O}, \dfrac{1}{T_\mathrm{B1OEL}}(V_\mathrm{L2O} - x_\mathrm{L1O});\, V_{\mathrm{OEL}1}^{\min}, V_{\mathrm{OEL}1}^{\max}\right) \\
  0 &= -\dot{x}_\mathrm{IU} + K_\mathrm{IUEL}\,\text{antiwindup}_\mathrm{n}\left(u_\mathrm{PIDU}, e_\mathrm{U};\, V_{\mathrm{UEL}3}^{\min}, V_{\mathrm{UEL}3}^{\max}\right) \\
  0 &= -\dot{x}_\mathrm{DU} + \dfrac{1}{T_\mathrm{DUEL}}(e_\mathrm{U} - x_\mathrm{DU}) \\
  0 &= -\dot{x}_\mathrm{L2U} + \text{antiwindup}_\mathrm{n}\left(u_\mathrm{L2U}, \dfrac{1}{T_\mathrm{B2UEL}}(V_\mathrm{PIDU} - x_\mathrm{L2U});\, V_{\mathrm{UEL}2}^{\min}, V_{\mathrm{UEL}2}^{\max}\right) \\
  0 &= -\dot{x}_\mathrm{L1U} + \text{antiwindup}_\mathrm{n}\left(u_\mathrm{L1U}, \dfrac{1}{T_\mathrm{B1UEL}}(V_\mathrm{L2U} - x_\mathrm{L1U});\, V_{\mathrm{UEL}1}^{\min}, V_{\mathrm{UEL}1}^{\max}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_\mathrm{O} + \text{max}\left(I_\mathrm{Qmin} - K_\mathrm{IQOEL} I_\mathrm{QO}, V_\mathrm{Tmin} - V_\mathrm{TF}, I_\mathrm{ref,f} - I_\mathrm{ACTO}\right) \\
  0 &= -e_\mathrm{U} + \text{min}\left(I_\mathrm{Qmax} - K_\mathrm{IQUEL} I_\mathrm{QU}, I_\mathrm{ACTU} - \text{min}(I_\mathrm{instU}, I_\mathrm{ref,f})\right) \\
  0 &= -V_\mathrm{PIDO} + \text{clamp}_\mathrm{n}(u_\mathrm{PIDO};\, V_{\mathrm{OEL}3}^{\min}, V_{\mathrm{OEL}3}^{\max}) \\
  0 &= -V_\mathrm{L2O} + \text{clamp}_\mathrm{n}(u_\mathrm{L2O};\, V_{\mathrm{OEL}2}^{\min}, V_{\mathrm{OEL}2}^{\max}) \\
  0 &= -V_\mathrm{PIDU} + \text{clamp}_\mathrm{n}(u_\mathrm{PIDU};\, V_{\mathrm{UEL}3}^{\min}, V_{\mathrm{UEL}3}^{\max}) \\
  0 &= -V_\mathrm{L2U} + \text{clamp}_\mathrm{n}(u_\mathrm{L2U};\, V_{\mathrm{UEL}2}^{\min}, V_{\mathrm{UEL}2}^{\max}) \\
  0 &= -V_\mathrm{scl} + \text{clamp}_\mathrm{n}(u_\mathrm{L1O};\, V_{\mathrm{OEL}1}^{\min}, V_{\mathrm{OEL}1}^{\max}) + \text{clamp}_\mathrm{n}(u_\mathrm{L1U};\, V_{\mathrm{UEL}1}^{\min}, V_{\mathrm{UEL}1}^{\max}) \\
  0 &= -V_\mathrm{SCLuel} + \text{clamp}_\mathrm{n}(u_\mathrm{L1U};\, V_{\mathrm{UEL}1}^{\min}, V_{\mathrm{UEL}1}^{\max}) \\
  0 &= -V_\mathrm{SCLoel} + \text{clamp}_\mathrm{n}(u_\mathrm{L1O};\, V_{\mathrm{OEL}1}^{\min}, V_{\mathrm{OEL}1}^{\max})
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol              | Units  | JSON      | Description                                   | Default
--------------------|--------|-----------|-----------------------------------------------|--------
$V_\mathrm{scl}$    | [p.u.] | `vscl`    | Stator current limiter output                 |
$V_\mathrm{SCLuel}$ | [p.u.] | `vscluel` | Output of the underexcited branch             |
$V_\mathrm{SCLoel}$ | [p.u.] | `vscloel` | Output of the overexcited branch              |
$I_r$               | [p.u.] | `ir`      | Machine terminal current, real component      | 0.0
$I_i$               | [p.u.] | `ii`      | Machine terminal current, imaginary component | 0.0

### Input Initialization

```math
\begin{aligned}
  V_r, V_i &\leftarrow \text{terminal bus voltage}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  I_\mathrm{PO} &\leftarrow \dfrac{k_\mathrm{base}}{E_C}(V_r I_r + V_i I_i) \\
  I_\mathrm{QO} &\leftarrow \dfrac{k_\mathrm{base}}{E_C}(V_i I_r - V_r I_i) \\
  I_\mathrm{PU} &\leftarrow \dfrac{k_\mathrm{base}}{E_C}(V_r I_r + V_i I_i) \\
  I_\mathrm{QU} &\leftarrow \dfrac{k_\mathrm{base}}{E_C}(V_i I_r - V_r I_i) \\
  V_\mathrm{TF} &\leftarrow E_C \\
  I_\mathrm{pu} &\leftarrow \sqrt{k_\mathrm{base}^2\left(I_r^2 + I_i^2\right) + I_{\min}^2} \\
  I_\mathrm{ERRinv2} &\leftarrow \text{clamp}\left(K_2\left[\left(\dfrac{I_\mathrm{pu}}{I_\mathrm{TF}}\right)^{c_2} - 1\right];\, V_\mathrm{INV}^{\min}, V_\mathrm{INV}^{\max}\right) \\
  s_F &\leftarrow \text{above}(I_\mathrm{pu};\, I_\mathrm{TF}) \\
  W &\leftarrow F_\mathrm{RU} + s_F(F_\mathrm{RD} - F_\mathrm{RU}) + I_\mathrm{ERRinv2} \\
  T_\mathrm{lim} &\leftarrow \begin{cases} \max\left(T^{\min} - 0.01, \dfrac{W}{K_\mathrm{FB}}\right) & K_\mathrm{FB} > 0 \\ T^{\min} - 0.01 & K_\mathrm{FB} = 0 \end{cases} \\
  I_\mathrm{ref} &\leftarrow I_\mathrm{inst} + 0.01 \\
  I_\mathrm{ref,f} &\leftarrow r(I_\mathrm{ref}, K_\mathrm{Pref} I_\mathrm{PO}) \\
  I_\mathrm{ACTO} &\leftarrow \sqrt{K_\mathrm{IPOEL}^2 I_\mathrm{PO}^2 + K_\mathrm{IQOEL}^2 I_\mathrm{QO}^2 + I_{\min}^2} \\
  e_\mathrm{O} &\leftarrow \text{max}\left(I_\mathrm{Qmin} - K_\mathrm{IQOEL} I_\mathrm{QO}, V_\mathrm{Tmin} - V_\mathrm{TF}, I_\mathrm{ref,f} - I_\mathrm{ACTO}\right) \\
  I_\mathrm{ACTU} &\leftarrow \sqrt{K_\mathrm{IPUEL}^2 I_\mathrm{PU}^2 + K_\mathrm{IQUEL}^2 I_\mathrm{QU}^2 + I_{\min}^2} \\
  e_\mathrm{U} &\leftarrow \text{min}\left(I_\mathrm{Qmax} - K_\mathrm{IQUEL} I_\mathrm{QU}, I_\mathrm{ACTU} - \text{min}(I_\mathrm{instU}, I_\mathrm{ref,f})\right) \\
  x_\mathrm{DO} &\leftarrow e_\mathrm{O} \\
  x_\mathrm{DU} &\leftarrow e_\mathrm{U} \\
  x_\mathrm{IO} &\leftarrow \begin{cases} V_{\mathrm{OEL}3}^{\max} + 0.01 - K_\mathrm{POEL} e_\mathrm{O} & K_\mathrm{IOEL} > 0 \\ 0 & K_\mathrm{IOEL} = 0 \end{cases} \\
  u_\mathrm{PIDO} &\leftarrow K_\mathrm{POEL} e_\mathrm{O} + x_\mathrm{IO} + \dfrac{K_\mathrm{DOEL}}{T_\mathrm{DOEL}}(e_\mathrm{O} - x_\mathrm{DO}) \\
  V_\mathrm{PIDO} &\leftarrow \text{clamp}_\mathrm{n}(u_\mathrm{PIDO};\, V_{\mathrm{OEL}3}^{\min}, V_{\mathrm{OEL}3}^{\max}) \\
  x_\mathrm{L2O} &\leftarrow \text{rest}(V_\mathrm{PIDO}, T_\mathrm{B2OEL};\, V_{\mathrm{OEL}2}^{\min}, V_{\mathrm{OEL}2}^{\max}) \\
  u_\mathrm{L2O} &\leftarrow \text{leadlag}(V_\mathrm{PIDO}, x_\mathrm{L2O}; T_\mathrm{C2OEL}, T_\mathrm{B2OEL}) \\
  V_\mathrm{L2O} &\leftarrow \text{clamp}_\mathrm{n}(u_\mathrm{L2O};\, V_{\mathrm{OEL}2}^{\min}, V_{\mathrm{OEL}2}^{\max}) \\
  x_\mathrm{L1O} &\leftarrow \text{rest}(V_\mathrm{L2O}, T_\mathrm{B1OEL};\, V_{\mathrm{OEL}1}^{\min}, V_{\mathrm{OEL}1}^{\max}) \\
  x_\mathrm{IU} &\leftarrow \begin{cases} V_{\mathrm{UEL}3}^{\min} - 0.01 - K_\mathrm{PUEL} e_\mathrm{U} & K_\mathrm{IUEL} > 0 \\ 0 & K_\mathrm{IUEL} = 0 \end{cases} \\
  u_\mathrm{PIDU} &\leftarrow K_\mathrm{PUEL} e_\mathrm{U} + x_\mathrm{IU} + \dfrac{K_\mathrm{DUEL}}{T_\mathrm{DUEL}}(e_\mathrm{U} - x_\mathrm{DU}) \\
  V_\mathrm{PIDU} &\leftarrow \text{clamp}_\mathrm{n}(u_\mathrm{PIDU};\, V_{\mathrm{UEL}3}^{\min}, V_{\mathrm{UEL}3}^{\max}) \\
  x_\mathrm{L2U} &\leftarrow \text{rest}(V_\mathrm{PIDU}, T_\mathrm{B2UEL};\, V_{\mathrm{UEL}2}^{\min}, V_{\mathrm{UEL}2}^{\max}) \\
  u_\mathrm{L2U} &\leftarrow \text{leadlag}(V_\mathrm{PIDU}, x_\mathrm{L2U}; T_\mathrm{C2UEL}, T_\mathrm{B2UEL}) \\
  V_\mathrm{L2U} &\leftarrow \text{clamp}_\mathrm{n}(u_\mathrm{L2U};\, V_{\mathrm{UEL}2}^{\min}, V_{\mathrm{UEL}2}^{\max}) \\
  x_\mathrm{L1U} &\leftarrow \text{rest}(V_\mathrm{L2U}, T_\mathrm{B1UEL};\, V_{\mathrm{UEL}1}^{\min}, V_{\mathrm{UEL}1}^{\max})
\end{aligned}
```

## Monitors

Monitor | Units  | Description                      | Note
--------|--------|----------------------------------|------------------------------------
`vscl`  | [p.u.] | Limiter output                   | $V_\mathrm{scl}$
`eo`    | [p.u.] | Error of the overexcited branch  | $e_\mathrm{O}$
`eu`    | [p.u.] | Error of the underexcited branch | $e_\mathrm{U}$
`ipu`   | [p.u.] | Filtered stator current          | $I_\mathrm{pu}$ (component base)
`iref`  | [p.u.] | Filtered reference               | $I_\mathrm{ref,f}$ (component base)
`tlim`  | [s]    | Timer level                      | $T_\mathrm{lim}$

## Appendix A: Sharp Limits

The limits use the CommonMath rules on arguments scaled by $k_\mathrm{n} = 15$,
which narrows the transition by the same factor. The rule $\text{rest}$ gives the
state at which a limited lag with input $u$ and time constant $T$ is at rest:

```math
\begin{aligned}
  \text{clamp}_\mathrm{n}(x;\, a, b) &= \dfrac{1}{k_\mathrm{n}}\,\text{clamp}(k_\mathrm{n}x;\, k_\mathrm{n}a, k_\mathrm{n}b) \\
  \text{antiwindup}_\mathrm{n}(x, f;\, a, b) &= \dfrac{1}{k_\mathrm{n}}\,\text{antiwindup}(k_\mathrm{n}x, k_\mathrm{n}f;\, k_\mathrm{n}a, k_\mathrm{n}b) \\
  \text{rest}(u, T;\, a, b) &=
    \begin{cases}
      a - 0.01 & u < a - 0.01(1 + T) \\
      b + 0.01 & u > b + 0.01(1 + T) \\
      u & \text{otherwise}
    \end{cases}
\end{aligned}
```

## Appendix B: Active-Current Correction

The rule $r$ removes the active part $I_a$ of the current reference $I$ where the
active part is the smaller one:

```math
\begin{aligned}
  \Delta &= I^2 - I_a^2 \\
  r(I, I_a) &= I + s_\mathrm{P}\,\text{above}(\Delta;\, 0)\left[\sqrt{\text{ramp}(\Delta) + I_{\min}} - I\right]
\end{aligned}
```
