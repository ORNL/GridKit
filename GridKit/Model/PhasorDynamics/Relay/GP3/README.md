# GP3

GP3 is the NERC generic generator protection relay. It extends
[GP2](../GP2/README.md) by volts per hertz, loss-of-field, voltage-restrained
overcurrent, and power/load unbalance elements.

## Notes

- The model monitors one generator: `flag2` must be 1.
- `Xz1`, `Xz2` and `Xoff` have no defaults from the generator data. The source
  replaces a zero by 1 p.u., $X_d$ and $-X'_d/2$.
- The loss-of-field margins are the circles of Fig. 1 multiplied by the squared
  current. The current is positive into the bus.
- The stator overcurrent timer resets with `troc`. The other timers reset at
  once when the pickup clears. A trip is permanent.
- The generator is tripped through the branch that connects it: `trip` opens the
  terminals of the [Branch](../../Branch/README.md) that it is connected to.
- The frequency elements measure the machine speed.
- A pickup of 0 disables a voltage or frequency element.

## Block Diagram

![GP3 relay block diagram](../../../../../docs/Figures/PhasorDynamics/GP3/diagram.png)

Figure 1: GP3 relay model. Figure courtesy of the
[PowerWorld GP3 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Relay%20Model%20GP3.htm).

## Model Parameters

Symbol                | Units     | JSON    | Description                                 | Typical Value | Note
----------------------|-----------|---------|---------------------------------------------|---------------|------------------------------
$n_\mathrm{flag}$     | [integer] | `flag1` | Trip flag                                   | 0             | 0: alarm only, 1: relay trips
$n_\mathrm{mon}$      | [integer] | `flag2` | Monitored generators                        | 1             | Must be 1, one generator
$S^\mathrm{base}$     | [MVA]     | `mva`   | Component power base                        | 100.0         |
$V_\mathrm{vhz}$      | [p.u.]    | `vhz`   | Volts per hertz pickup                      | 1.18          |
$T_\mathrm{vhz}$      | [s]       | `tvhz`  | Volts per hertz trip time                   | 2.0           |
$V_\mathrm{uv}$       | [p.u.]    | `vuv`   | Undervoltage pickup                         | 0.8           |
$T_\mathrm{uv}$       | [s]       | `tvuv`  | Undervoltage trip time                      | 2.0           |
$V_\mathrm{ov}$       | [p.u.]    | `vov`   | Overvoltage pickup                          | 1.2           |
$T_\mathrm{ov}$       | [s]       | `tvov`  | Overvoltage trip time                       | 1.0           |
$P_\mathrm{mtr}$      | [p.u.]    | `pmtr`  | Reverse power pickup                        | -0.05         | Component base; negative
$T_\mathrm{mtr}$      | [s]       | `tpmr`  | Reverse power trip time                     | 15.0          |
$X_\mathrm{z1}$       | [p.u.]    | `Xz1`   | Loss-of-field zone 1 diameter               | 1.0           | Component base
$X_\mathrm{z2}$       | [p.u.]    | `Xz2`   | Loss-of-field zone 2 diameter               | 2.1           | Component base
$X_\mathrm{off}$      | [p.u.]    | `Xoff`  | Loss-of-field offset                        | -0.1          | Component base; negative
$T_\mathrm{z1}$       | [s]       | `tz1`   | Loss-of-field zone 1 trip time              | 0.1           |
$T_\mathrm{z2}$       | [s]       | `tz2`   | Loss-of-field zone 2 trip time              | 0.5           |
$I_\mathrm{soc}$      | [p.u.]    | `ioc`   | Stator overcurrent pickup at 1 p.u. voltage | 1.1           | Component base
$K_\mathrm{soc}$      | [s]       | `koc`   | Stator overcurrent time factor              | 0.0515        |
$B_\mathrm{soc}$      | [s]       | `boc`   | Stator overcurrent time offset              | 0.114         |
$\alpha_\mathrm{soc}$ | [-]       | `poc`   | Stator overcurrent exponent                 | 0.02          |
$T_\mathrm{soc}$      | [s]       | `troc`  | Stator overcurrent reset time               | 4.85          |
$F_\mathrm{of}$       | [p.u.]    | `fof`   | Overfrequency pickup                        | 1.03          |
$T_\mathrm{of}$       | [s]       | `tof`   | Overfrequency trip time                     | 2.0           |
$F_\mathrm{uf}$       | [p.u.]    | `fuf`   | Underfrequency pickup                       | 0.97          |
$T_\mathrm{uf}$       | [s]       | `tuf`   | Underfrequency trip time                    | 2.0           |
$P_\mathrm{plu}$      | [p.u.]    | `delp`  | Power/load unbalance pickup                 | 0.4           | Component base
$T_\mathrm{plu}$      | [s]       | `tdelp` | Power/load unbalance trip time              | 1.0           |
$I_\mathrm{foc}$      | [p.u.]    | `ifoc`  | Field overcurrent pickup                    | 3.3           |
$T_\mathrm{foc}$      | [s]       | `tfoc`  | Field overcurrent trip time                 | 10.0          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_k, T_\mathrm{soc}\} \\
  n_\mathrm{flag} &\in \{0, 1\} \\
  n_\mathrm{mon} &= 1 \\
  S^\mathrm{base} &> 0 \\
  V_\mathrm{vhz}, V_\mathrm{ov}, F_\mathrm{of} &> 1 \text{ or } = 0 \\
  0 &\le V_\mathrm{uv}, F_\mathrm{uf} < 1 \\
  P_\mathrm{mtr}, X_\mathrm{off} &< 0 \\
  X_\mathrm{z1}, X_\mathrm{z2}, I_\mathrm{soc}, K_\mathrm{soc}, \alpha_\mathrm{soc}, P_\mathrm{plu}, I_\mathrm{foc} &> 0 \\
  B_\mathrm{soc} &\ge 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  s_A &= \begin{cases} 1 & n_\mathrm{flag} = 1 \\
  0 & \text{otherwise} \end{cases} \\
  m_k &= \begin{cases} 1 & V_k > 0 \\
  0 & \text{otherwise} \end{cases} \quad k \in \{\mathrm{vhz}, \mathrm{uv}, \mathrm{ov}\} \\
  m_k &= \begin{cases} 1 & F_k > 0 \\
  0 & \text{otherwise} \end{cases} \quad k \in \{\mathrm{of}, \mathrm{uf}\} \\
  X_\mathrm{c1} &= X_\mathrm{off} - \tfrac{1}{2}X_\mathrm{z1} \\
  X_\mathrm{c2} &= X_\mathrm{off} - \tfrac{1}{2}X_\mathrm{z2} \\
  V_\mathrm{blk} &= 0.7 \\
  V_\mathrm{rel} &= 0.75 \\
  \delta_x &= 10^{-2} \\
  K &= \{\mathrm{vhz}, \mathrm{uv}, \mathrm{ov}, \mathrm{mtr}, \mathrm{z1}, \mathrm{z2}, \mathrm{of}, \mathrm{uf}, \mathrm{plu}, \mathrm{foc}\} \\
  T_r &= 5 \times 10^{-3} \\
  T_s &= 5 \times 10^{-3}
\end{aligned}
```

## Model Ports

Name    | Port   | Init  | Description
--------|--------|-------|----------------------------------------------
`bus`   | Bus    | Known | Terminal bus voltage
`speed` | Input  | Known | Machine speed deviation
`pmech` | Input  | Known | Mechanical power
`pelec` | Input  | Known | Machine electrical power
`ir`    | Input  | Known | Machine terminal current, real component
`ii`    | Input  | Known | Machine terminal current, imaginary component
`ifd`   | Input  | Known | Machine field current
`trip`  | Output | Known | Trip command; required

## Model Variables

### Internal Variables

#### Differential

Symbol           | Units | Description                                 | Note
-----------------|-------|---------------------------------------------|-----------------------------------------------
$x_k$            | [-]   | Normalized timer k                          | k = vhz, uv, ov, mtr, z1, z2, of, uf, plu, foc
$x_\mathrm{soc}$ | [-]   | Normalized timer soc                        | Stator overcurrent
$s_V$            | [-]   | Low-voltage block of the frequency elements | Set below 0.7 p.u., released above 0.75 p.u.
$s$              | [-]   | Trip command                                | Published through `trip`

#### Algebraic

None.

### External Variables

#### Differential

None.

#### Algebraic

Symbol          | Units  | Description                                   | Note
----------------|--------|-----------------------------------------------|---------------------------------
$V_r$           | [p.u.] | Terminal voltage, real component              | Bus input
$V_i$           | [p.u.] | Terminal voltage, imaginary component         | Bus input
$\omega$        | [p.u.] | Machine speed deviation                       | Signal port `speed`
$P_\mathrm{m}$  | [p.u.] | Mechanical power                              | Signal port `pmech`; system base
$P_\mathrm{e}$  | [p.u.] | Machine electrical power                      | Signal port `pelec`; system base
$I_r$           | [p.u.] | Machine terminal current, real component      | Signal port `ir`; system base
$I_i$           | [p.u.] | Machine terminal current, imaginary component | Signal port `ii`; system base
$I_\mathrm{fd}$ | [p.u.] | Machine field current                         | Signal port `ifd`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`latch`](../../../../CommonMath.md#latch), [`ramp`](../../../../CommonMath.md#ramp), [`sigmoid`](../../../../CommonMath.md#logistic-function).

```math
\begin{aligned}
  E_C^2 &= V_r^2 + V_i^2 \\
  d_\mathrm{vhz} &= \dfrac{1}{V_\mathrm{vhz}^2 - 1}\left[E_C^2 - V_\mathrm{vhz}^2(1 + \omega)^2\right] \\
  d_\mathrm{uv} &= \dfrac{1}{V_\mathrm{uv}^2 - 1}(E_C^2 - V_\mathrm{uv}^2) \\
  d_\mathrm{ov} &= \dfrac{1}{V_\mathrm{ov}^2 - 1}(E_C^2 - V_\mathrm{ov}^2) \\
  d_\mathrm{mtr} &= \dfrac{k_\mathrm{base}}{P_\mathrm{mtr}}P_\mathrm{e} - 1 \\
  d_\mathrm{z1} &= \tfrac{1}{4}X_\mathrm{z1}^2 k_\mathrm{base}^2(I_r^2 + I_i^2) - (V_r + X_\mathrm{c1}k_\mathrm{base}I_i)^2 - (V_i - X_\mathrm{c1}k_\mathrm{base}I_r)^2 \\
  d_\mathrm{z2} &= \tfrac{1}{4}X_\mathrm{z2}^2 k_\mathrm{base}^2(I_r^2 + I_i^2) - (V_r + X_\mathrm{c2}k_\mathrm{base}I_i)^2 - (V_i - X_\mathrm{c2}k_\mathrm{base}I_r)^2 \\
  d_\mathrm{of} &= \dfrac{1}{F_\mathrm{of}^2 - 1}\left[(1 + \omega)^2 - F_\mathrm{of}^2\right] \\
  d_\mathrm{uf} &= \dfrac{1}{F_\mathrm{uf}^2 - 1}\left[(1 + \omega)^2 - F_\mathrm{uf}^2\right] \\
  d_\mathrm{plu} &= \dfrac{k_\mathrm{base}}{P_\mathrm{plu}}(P_\mathrm{m} - P_\mathrm{e}) - 1 \\
  d_\mathrm{foc} &= \dfrac{1}{I_\mathrm{foc}}I_\mathrm{fd} - 1 \\
  d_\mathrm{blk} &= \dfrac{1}{V_\mathrm{blk}^2 - 1}(E_C^2 - V_\mathrm{blk}^2) \\
  d_\mathrm{rel} &= \dfrac{1}{1 - V_\mathrm{rel}^2}(E_C^2 - V_\mathrm{rel}^2) \\
  p_k &= m_k\,\sigma(d_k) \quad k \in \{\mathrm{vhz}, \mathrm{uv}, \mathrm{ov}\} \\
  p_k &= (1 - s_V)m_k\,\sigma(d_k) \quad k \in \{\mathrm{of}, \mathrm{uf}\} \\
  p_k &= \sigma(d_k) \quad k \in \{\mathrm{mtr}, \mathrm{z1}, \mathrm{z2}, \mathrm{plu}, \mathrm{foc}\} \\
  f_k &= \dfrac{p_k}{T_k} - \dfrac{1}{T_r}(1 - p_k)x_k \quad k \in K \\
  I_\mathrm{p}^2 &= I_\mathrm{soc}^2\,\text{clamp}(E_C^2;\, 0.25^2, 1) \\
  d_\mathrm{soc} &= \dfrac{k_\mathrm{base}^2}{I_\mathrm{p}^2}(I_r^2 + I_i^2) - 1 \\
  p_\mathrm{soc} &= \sigma(d_\mathrm{soc}) \\
  m &= (1 + p_\mathrm{soc}d_\mathrm{soc})^{\alpha_\mathrm{soc}/2} - 1 \\
  f_\mathrm{soc} &= \dfrac{m}{K_\mathrm{soc} + B_\mathrm{soc}\,\text{ramp}(m)} + \dfrac{1}{T_\mathrm{soc}}(1 - p_\mathrm{soc})d_\mathrm{soc}\dfrac{x_\mathrm{soc}}{\sqrt{x_\mathrm{soc}^2 + \delta_x^2}} \\
  a &= 1 - \left[1 - \sigma(x_\mathrm{soc} - 1)\right]\prod_{k \in K}\left[1 - \sigma(x_k - 1)\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_k + \text{antiwindup}(x_k, f_k;\, 0, 1) \quad k \in K \\
  0 &= -\dot{x}_\mathrm{soc} + \text{antiwindup}(x_\mathrm{soc}, f_\mathrm{soc};\, 0, 1) \\
  0 &= -\dot{s}_V + \dfrac{1}{T_s}\text{latch}(s_V, \sigma(d_\mathrm{blk}), \sigma(d_\mathrm{rel})) \\
  0 &= -\dot{s} + \dfrac{1}{T_s}\text{latch}(s, s_A a, 0)
\end{aligned}
```

#### Algebraic

None.

### External Equations

None.

## Initialization

### Initial Values

Symbol          | Units  | JSON    | Description                                   | Default
----------------|--------|---------|-----------------------------------------------|--------
$s$             | [-]    | `trip`  | Trip command                                  | 0.0
$\omega$        | [p.u.] | `speed` | Machine speed deviation                       | 0.0
$P_\mathrm{m}$  | [p.u.] | `pmech` | Mechanical power                              | 0.0
$P_\mathrm{e}$  | [p.u.] | `pelec` | Machine electrical power                      | 0.0
$I_r$           | [p.u.] | `ir`    | Machine terminal current, real component      | 0.0
$I_i$           | [p.u.] | `ii`    | Machine terminal current, imaginary component | 0.0
$I_\mathrm{fd}$ | [p.u.] | `ifd`   | Machine field current                         | 0.0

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
  x_k &\leftarrow 0 \\
  x_\mathrm{soc} &\leftarrow 0 \\
  s_V &\leftarrow \sigma(d_\mathrm{blk})
\end{aligned}
```

## Monitors

Monitor | Units | Description                           | Note
--------|-------|---------------------------------------|-----------------
`trip`  | [-]   | Trip command                          | $s$
`alarm` | [-]   | Trip command before the trip flag     | $a$
`xvhz`  | [-]   | Normalized volts per hertz timer      | $x_\mathrm{vhz}$
`xuv`   | [-]   | Normalized undervoltage timer         | $x_\mathrm{uv}$
`xov`   | [-]   | Normalized overvoltage timer          | $x_\mathrm{ov}$
`xmtr`  | [-]   | Normalized reverse power timer        | $x_\mathrm{mtr}$
`xz1`   | [-]   | Normalized loss-of-field zone 1 timer | $x_\mathrm{z1}$
`xz2`   | [-]   | Normalized loss-of-field zone 2 timer | $x_\mathrm{z2}$
`xsoc`  | [-]   | Normalized stator overcurrent timer   | $x_\mathrm{soc}$
`xof`   | [-]   | Normalized overfrequency timer        | $x_\mathrm{of}$
`xuf`   | [-]   | Normalized underfrequency timer       | $x_\mathrm{uf}$
`xplu`  | [-]   | Normalized power/load unbalance timer | $x_\mathrm{plu}$
`xfoc`  | [-]   | Normalized field overcurrent timer    | $x_\mathrm{foc}$
