# OEL2C

OEL2C is the IEEE 421.5-2016 over-excitation limiter with selectable pickup and
limiting characteristics. An inverse-time timer lowers the field-current
reference from its instantaneous to its thermal limit, and a PID controller
with two limited lead-lag stages enforces the reference.

## Notes

- An inactive limiter publishes the smallest of $V_{\mathrm{OEL}3}^{\max}$,
  $V_{\mathrm{OEL}2}^{\max}$ and $V_{\mathrm{OEL}1}^{\max}$. Zero suits a
  summing junction and a large value a low-value gate.
- The activation delay `Ten` must be 0, so the limiter is always enabled and
  $I_\mathrm{bias} = 0$. The parameters `Ireset`, `Toff` and `ITHoff` of the
  deactivation are then unused.
- $K_\mathrm{SCALE}$ converts the input signal to per unit of its rated value,
  so `IFDrated` is unused.
- The fixed timer inputs follow Fig. 1: `Fixedru` applies at or below pickup
  and `Fixedrd` above it. The PowerWorld page text describes them the other way
  round.
- The timer advances above $I_\mathrm{TF}$. The reference ramps down once
  $T_\mathrm{lim}$ exceeds $T_\mathrm{FCL}$ and up again below $(1 -
  K_\mathrm{ZRU})T_\mathrm{FCL}$.
- The rules $\text{clamp}_\mathrm{n}$ and $\text{antiwindup}_\mathrm{n}$ are
  defined in [Appendix A](#appendix-a-sharp-limits).

## Block Diagram

![OEL2C limiter block diagram](../../../../../docs/Figures/PhasorDynamics/OEL2C/diagram.png)

Figure 1: OEL2C limiter model. Figure courtesy of the
[PowerWorld OEL2C model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Over%20Excitation%20Limiter%20OEL2C.htm).

## Model Parameters

Symbol                        | Units      | JSON       | Description                               | Typical Value | Note
------------------------------|------------|------------|-------------------------------------------|---------------|-------------------------------------------------------------
$I_\mathrm{in}$               | [integer]  | `OELInput` | Limited signal                            | 0             | 0: field current, 1: field voltage, 2: exciter field current
$T_\mathrm{C1OEL}$            | [s]        | `TC1oel`   | Lead time constant of the second lead-lag | 0.0           |
$T_\mathrm{B1OEL}$            | [s]        | `TB1oel`   | Lag time constant of the second lead-lag  | 0.0           |
$T_\mathrm{C2OEL}$            | [s]        | `TC2oel`   | Lead time constant of the first lead-lag  | 0.0           |
$T_\mathrm{B2OEL}$            | [s]        | `Tb2oel`   | Lag time constant of the first lead-lag   | 0.0           |
$K_\mathrm{POEL}$             | [p.u.]     | `KPoel`    | Proportional gain                         | 0.1           |
$K_\mathrm{IOEL}$             | [p.u./s]   | `KIoel`    | Integral gain                             | 0.1           |
$K_\mathrm{DOEL}$             | [p.u.-s]   | `KDoel`    | Derivative gain                           | 0.0           |
$T_\mathrm{DOEL}$             | [s]        | `TDoel`    | Derivative time constant                  | 0.1           |
$V_{\mathrm{OEL}3}^{\max}$    | [p.u.]     | `VOELmax3` | Maximum PID controller output             | 0.0           |
$V_{\mathrm{OEL}3}^{\min}$    | [p.u.]     | `VOELmin3` | Minimum PID controller output             | -0.2          |
$V_{\mathrm{OEL}2}^{\max}$    | [p.u.]     | `VOELmax2` | Maximum first lead-lag output             | 0.0           |
$V_{\mathrm{OEL}2}^{\min}$    | [p.u.]     | `VOELmin2` | Minimum first lead-lag output             | -0.2          |
$V_{\mathrm{OEL}1}^{\max}$    | [p.u.]     | `VOELmax1` | Maximum limiter output                    | 0.0           |
$V_{\mathrm{OEL}1}^{\min}$    | [p.u.]     | `VOELmin1` | Minimum limiter output                    | -0.2          |
$I_\mathrm{reset}$            | [p.u.]     | `Ireset`   | Reference bias of a disabled limiter      | 100.0         | Unused
$T_\mathrm{en}$               | [s]        | `Ten`      | Activation delay                          | 0.0           | Must be 0
$T_\mathrm{off}$              | [s]        | `Toff`     | Deactivation delay                        | 0.0           | Unused
$I_\mathrm{THoff}$            | [p.u.]     | `ITHoff`   | Deactivation threshold                    | 0.0           | Unused
$K_\mathrm{SCALE}$            | [p.u.]     | `Kscale`   | Input signal scaling factor               | 0.37          | Inverse of the rated value
$T_\mathrm{R}$                | [s]        | `TRoel`    | Input signal filter time constant         | 0.02          |
$K_\mathrm{act}$              | [p.u.]     | `Kact`     | Actual value scaling factor               | 1.0           |
$I_\mathrm{TF}$               | [p.u.]     | `ITFpu`    | Pickup level of the timer                 | 1.05          | Per unit of the rated value
$I_\mathrm{inst}$             | [p.u.]     | `Iinst`    | Instantaneous limit                       | 1.4           | Per unit of the rated value
$I_\mathrm{lim}$              | [p.u.]     | `Ilim`     | Thermal limit                             | 1.0           | Per unit of the rated value
$T_\mathrm{A}$                | [s]        | `TAoel`    | Reference filter time constant            | 0.04          |
$c_1$                         | [exponent] | `c1`       | Exponent of the ramp-rate characteristic  | 1.0           |
$K_1$                         | [p.u./s]   | `K1`       | Gain of the ramp-rate characteristic      | -1.0          | Must be negative when `SW1` is nonzero
$c_2$                         | [exponent] | `c2`       | Exponent of the timer characteristic      | 2.0           |
$K_2$                         | [p.u.]     | `K2`       | Gain of the timer characteristic          | 1.0           |
$V_\mathrm{INV}^{\max}$       | [p.u.]     | `VINVmax`  | Maximum inverse-time output               | 10.0          |
$V_\mathrm{INV}^{\min}$       | [p.u.]     | `VINVmin`  | Minimum inverse-time output               | -1.0          |
$F_\mathrm{RU}$               | [p.u.]     | `Fixedru`  | Fixed timer input at or below pickup      | 0.0           |
$F_\mathrm{RD}$               | [p.u.]     | `Fixedrd`  | Fixed timer input above pickup            | 0.0           |
$T_\mathrm{FCL}$              | [s]        | `TFCL`     | Timer reference                           | 30.0          |
$T^{\max}$                    | [s]        | `Tmax`     | Maximum timer level                       | 33.0          |
$T^{\min}$                    | [s]        | `Tmin`     | Minimum timer level                       | 0.0           |
$K_\mathrm{FB}$               | [p.u.]     | `KFB`      | Timer feedback gain                       | 0.0           |
$K_\mathrm{RD}$               | [p.u./s]   | `Krd`      | Ramp-down rate of the reference           | -1.0          | Must be negative when `SW1` is 0
$K_\mathrm{RU}$               | [p.u./s]   | `Kru`      | Ramp-up rate of the reference             | 1.0           | Must be positive when `SW1` is 0
$K_\mathrm{ZRU}$              | [p.u.]     | `KZRU`     | Release threshold of the reference        | 0.99          | Fraction of `TFCL`
$I_\mathrm{fd}^\mathrm{rate}$ | [p.u.]     | `IFDrated` | Rated field current                       | 2.7           | Unused
$I_\mathrm{SW1}$              | [integer]  | `SW1`      | Ramp-rate selector                        | 0             | 0: `Kru` and `Krd`, otherwise the ramp-rate characteristic

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{B1OEL}, T_\mathrm{B2OEL}, T_\mathrm{DOEL}, T_\mathrm{R}, T_\mathrm{A}\} \\
  T_\mathrm{C1OEL}, T_\mathrm{C2OEL}, K_\mathrm{POEL}, K_\mathrm{IOEL}, K_\mathrm{DOEL}, T_\mathrm{en}, T_\mathrm{off}, c_1, c_2, K_2, K_\mathrm{FB} &\ge 0 \\
  I_\mathrm{in} &\in \{0, 1, 2\} \\
  T_\mathrm{en} &= 0 \\
  K_\mathrm{SCALE}, K_\mathrm{act} &> 0 \\
  I_\mathrm{TF}, T_\mathrm{FCL} &> 0 \\
  I_\mathrm{lim} &< I_\mathrm{inst} \\
  V_\mathrm{INV}^{\min} &< V_\mathrm{INV}^{\max} \\
  T^{\min} &< T^{\max} \\
  K_\mathrm{RD} < 0 &< K_\mathrm{RU} \quad \text{if } I_\mathrm{SW1} = 0 \\
  K_1 < 0 &< c_1 \quad \text{if } I_\mathrm{SW1} \ne 0 \\
  K_\mathrm{POEL} + K_\mathrm{IOEL} &> 0 \\
  V_{\mathrm{OEL}3}^{\min} &< V_{\mathrm{OEL}3}^{\max} \\
  V_{\mathrm{OEL}2}^{\min} &< V_{\mathrm{OEL}2}^{\max} \\
  V_{\mathrm{OEL}1}^{\min} &< V_{\mathrm{OEL}1}^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  s_{\mathrm{in},k} &= \begin{cases} 1 & I_\mathrm{in} = k \\
  0 & \text{otherwise} \end{cases}, \quad k \in \{0, 1, 2\} \\
  s_\mathrm{inv} &= \begin{cases} 1 & I_\mathrm{SW1} \ne 0 \\
  0 & \text{otherwise} \end{cases} \\
  k_T &= \dfrac{15}{T_\mathrm{FCL}}
\end{aligned}
```

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|-----------------------------------------
`ifd`  | Input  | Known | Machine field current
`efd`  | Input  | Known | Machine field voltage
`vfe`  | Input  | Known | Exciter field-current signal
`voel` | Output | Known | Over-excitation limiter output; required

## Model Variables

### Internal Variables

#### Differential

Symbol             | Units  | Description           | Note
-------------------|--------|-----------------------|-----------------------------------------------
$I_\mathrm{pu}$    | [p.u.] | Filtered field signal | State 1 in Fig. 1; per unit of the rated value
$T_\mathrm{lim}$   | [s]    | Timer level           | State 2 in Fig. 1
$I_\mathrm{ref}$   | [p.u.] | Ramped reference      | State 3 in Fig. 1
$I_\mathrm{ref,f}$ | [p.u.] | Filtered reference    | State 4 in Fig. 1
$x_\mathrm{I}$     | [p.u.] | Integral state        | State 5 in Fig. 1
$x_\mathrm{D}$     | [p.u.] | Derivative state      | State 6 in Fig. 1
$x_\mathrm{L2}$    | [p.u.] | First lead-lag state  | State 7 in Fig. 1
$x_\mathrm{L1}$    | [p.u.] | Second lead-lag state | State 8 in Fig. 1

#### Algebraic

Symbol           | Units  | Description                          | Note
-----------------|--------|--------------------------------------|-------------------------
$V_\mathrm{PID}$ | [p.u.] | Limited PID controller output        |
$V_\mathrm{L2}$  | [p.u.] | Limited output of the first lead-lag |
$V_\mathrm{oel}$ | [p.u.] | Limiter output                       | Published through `voel`

### External Variables

#### Differential

None.

#### Algebraic

Symbol          | Units  | Description                  | Note
----------------|--------|------------------------------|-------------------------------------------------
$I_\mathrm{fd}$ | [p.u.] | Machine field current        | Signal port `ifd`; Required when `OELInput` is 0
$E_\mathrm{fd}$ | [p.u.] | Machine field voltage        | Signal port `efd`; Required when `OELInput` is 1
$V_\mathrm{FE}$ | [p.u.] | Exciter field-current signal | Signal port `vfe`; Required when `OELInput` is 2

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  u_F &= s_{\mathrm{in},0} I_\mathrm{fd} + s_{\mathrm{in},1} E_\mathrm{fd} + s_{\mathrm{in},2} V_\mathrm{FE} \\
  s_F &= \text{above}(I_\mathrm{pu};\, I_\mathrm{TF}) \\
  I_\mathrm{ERRinv1} &= K_1\left[\left(\dfrac{I_\mathrm{pu}}{I_\mathrm{TF}}\right)^{c_1} - 1\right] \\
  I_\mathrm{ERRinv2} &= \text{clamp}\left(K_2\left[\left(\dfrac{I_\mathrm{pu}}{I_\mathrm{TF}}\right)^{c_2} - 1\right];\, V_\mathrm{INV}^{\min}, V_\mathrm{INV}^{\max}\right) \\
  W &= F_\mathrm{RU} + s_F(F_\mathrm{RD} - F_\mathrm{RU}) + I_\mathrm{ERRinv2} \\
  T_\mathrm{err} &= T_\mathrm{FCL} - T_\mathrm{lim} \\
  s_U &= \sigma\left(k_T(T_\mathrm{err} - K_\mathrm{ZRU} T_\mathrm{FCL})\right) \\
  s_D &= \sigma\left(-k_T T_\mathrm{err}\right) \\
  C &= K_\mathrm{RU} + s_\mathrm{inv}(I_\mathrm{ERRinv1} - K_\mathrm{RU}) \\
  D &= K_\mathrm{RD} + s_\mathrm{inv}(I_\mathrm{ERRinv1} - K_\mathrm{RD}) \\
  Z &= s_U C + (1 - s_U)\,s_D D \\
  I_\mathrm{err} &= I_\mathrm{ref,f} - K_\mathrm{act} I_\mathrm{pu} \\
  u_\mathrm{PID} &= K_\mathrm{POEL} I_\mathrm{err} + x_\mathrm{I} + \dfrac{K_\mathrm{DOEL}}{T_\mathrm{DOEL}}(I_\mathrm{err} - x_\mathrm{D}) \\
  u_\mathrm{L2} &= \text{leadlag}(V_\mathrm{PID}, x_\mathrm{L2}; T_\mathrm{C2OEL}, T_\mathrm{B2OEL}) \\
  u_\mathrm{L1} &= \text{leadlag}(V_\mathrm{L2}, x_\mathrm{L1}; T_\mathrm{C1OEL}, T_\mathrm{B1OEL})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{I}_\mathrm{pu} + \dfrac{1}{T_\mathrm{R}}(K_\mathrm{SCALE} u_F - I_\mathrm{pu}) \\
  0 &= -\dot{T}_\mathrm{lim} + \text{antiwindup}_\mathrm{n}(T_\mathrm{lim}, W - K_\mathrm{FB} T_\mathrm{lim};\, T^{\min}, T^{\max}) \\
  0 &= -\dot{I}_\mathrm{ref} + \text{antiwindup}_\mathrm{n}(I_\mathrm{ref}, Z;\, I_\mathrm{lim}, I_\mathrm{inst}) \\
  0 &= -\dot{I}_\mathrm{ref,f} + \dfrac{1}{T_\mathrm{A}}(I_\mathrm{ref} - I_\mathrm{ref,f}) \\
  0 &= -\dot{x}_\mathrm{I} + K_\mathrm{IOEL}\,\text{antiwindup}_\mathrm{n}\left(u_\mathrm{PID}, I_\mathrm{err};\, V_{\mathrm{OEL}3}^{\min}, V_{\mathrm{OEL}3}^{\max}\right) \\
  0 &= -\dot{x}_\mathrm{D} + \dfrac{1}{T_\mathrm{DOEL}}(I_\mathrm{err} - x_\mathrm{D}) \\
  0 &= -\dot{x}_\mathrm{L2} + \text{antiwindup}_\mathrm{n}\left(u_\mathrm{L2}, \dfrac{1}{T_\mathrm{B2OEL}}(V_\mathrm{PID} - x_\mathrm{L2});\, V_{\mathrm{OEL}2}^{\min}, V_{\mathrm{OEL}2}^{\max}\right) \\
  0 &= -\dot{x}_\mathrm{L1} + \text{antiwindup}_\mathrm{n}\left(u_\mathrm{L1}, \dfrac{1}{T_\mathrm{B1OEL}}(V_\mathrm{L2} - x_\mathrm{L1});\, V_{\mathrm{OEL}1}^{\min}, V_{\mathrm{OEL}1}^{\max}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_\mathrm{PID} + \text{clamp}_\mathrm{n}(u_\mathrm{PID};\, V_{\mathrm{OEL}3}^{\min}, V_{\mathrm{OEL}3}^{\max}) \\
  0 &= -V_\mathrm{L2} + \text{clamp}_\mathrm{n}(u_\mathrm{L2};\, V_{\mathrm{OEL}2}^{\min}, V_{\mathrm{OEL}2}^{\max}) \\
  0 &= -V_\mathrm{oel} + \text{clamp}_\mathrm{n}(u_\mathrm{L1};\, V_{\mathrm{OEL}1}^{\min}, V_{\mathrm{OEL}1}^{\max})
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol           | Units  | JSON   | Description                    | Default
-----------------|--------|--------|--------------------------------|--------
$V_\mathrm{oel}$ | [p.u.] | `voel` | Over-excitation limiter output |
$I_\mathrm{fd}$  | [p.u.] | `ifd`  | Machine field current          | 0.0
$E_\mathrm{fd}$  | [p.u.] | `efd`  | Machine field voltage          | 0.0
$V_\mathrm{FE}$  | [p.u.] | `vfe`  | Exciter field-current signal   | 0.0

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  u_F &\leftarrow s_{\mathrm{in},0} I_\mathrm{fd} + s_{\mathrm{in},1} E_\mathrm{fd} + s_{\mathrm{in},2} V_\mathrm{FE} \\
  I_\mathrm{pu} &\leftarrow K_\mathrm{SCALE} u_F \\
  I_\mathrm{ref} &\leftarrow I_\mathrm{inst} + 0.01 \\
  I_\mathrm{ref,f} &\leftarrow I_\mathrm{ref} \\
  I_\mathrm{err} &\leftarrow I_\mathrm{ref,f} - K_\mathrm{act} I_\mathrm{pu} \\
  x_\mathrm{D} &\leftarrow I_\mathrm{err} \\
  T_\mathrm{lim} &\leftarrow \begin{cases} \max\left(T^{\min} - 0.01, \dfrac{W}{K_\mathrm{FB}}\right) & K_\mathrm{FB} > 0 \\ T^{\min} - 0.01 & K_\mathrm{FB} = 0 \end{cases} \\
  x_\mathrm{I} &\leftarrow \begin{cases} V_{\mathrm{OEL}3}^{\max} + 0.01 - K_\mathrm{POEL} I_\mathrm{err} & K_\mathrm{IOEL} > 0 \\ 0 & K_\mathrm{IOEL} = 0 \end{cases} \\
  u_\mathrm{PID} &\leftarrow K_\mathrm{POEL} I_\mathrm{err} + x_\mathrm{I} + \dfrac{K_\mathrm{DOEL}}{T_\mathrm{DOEL}}(I_\mathrm{err} - x_\mathrm{D}) \\
  V_\mathrm{PID} &\leftarrow \text{clamp}_\mathrm{n}(u_\mathrm{PID};\, V_{\mathrm{OEL}3}^{\min}, V_{\mathrm{OEL}3}^{\max}) \\
  x_\mathrm{L2} &\leftarrow \text{rest}(V_\mathrm{PID}, T_\mathrm{B2OEL};\, V_{\mathrm{OEL}2}^{\min}, V_{\mathrm{OEL}2}^{\max}) \\
  u_\mathrm{L2} &\leftarrow \text{leadlag}(V_\mathrm{PID}, x_\mathrm{L2}; T_\mathrm{C2OEL}, T_\mathrm{B2OEL}) \\
  V_\mathrm{L2} &\leftarrow \text{clamp}_\mathrm{n}(u_\mathrm{L2};\, V_{\mathrm{OEL}2}^{\min}, V_{\mathrm{OEL}2}^{\max}) \\
  x_\mathrm{L1} &\leftarrow \text{rest}(V_\mathrm{L2}, T_\mathrm{B1OEL};\, V_{\mathrm{OEL}1}^{\min}, V_{\mathrm{OEL}1}^{\max})
\end{aligned}
```

## Monitors

Monitor | Units  | Description           | Note
--------|--------|-----------------------|-------------------
`voel`  | [p.u.] | Limiter output        | $V_\mathrm{oel}$
`ipu`   | [p.u.] | Filtered field signal | $I_\mathrm{pu}$
`iref`  | [p.u.] | Filtered reference    | $I_\mathrm{ref,f}$
`tlim`  | [s]    | Timer level           | $T_\mathrm{lim}$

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
