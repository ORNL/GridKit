# GP2

GP2 is the generator protection relay [GP1](../GP1/README.md) with an
alarm-only option.

## Notes

- The overcurrent elements start at $u^{\min}$ times the pickup and trip in
  $K_k/(u_k - A_k)$, where $u_k$ is the current in multiples of the pickup.
- `affl` of Fig. 1, the rated field current, is a parameter here.
- The frequency elements measure the machine speed.
- A pickup of 0 disables a voltage or frequency element.
- If the pickup clears before the trip, the timer resets. A trip is permanent.
- The generator is tripped through the branch that connects it: `trip` opens the
  terminals of the [Branch](../../Branch/README.md) that it is connected to.

## Block Diagram

![GP2 relay block diagram](../../../../../docs/Figures/PhasorDynamics/GP2/diagram.png)

Figure 1: GP2 relay model. Figure courtesy of the
[PowerWorld GP2 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Relay%20Model%20GP2.htm).

## Model Parameters

Symbol            | Units     | JSON   | Description                    | Typical Value | Note
------------------|-----------|--------|--------------------------------|---------------|------------------------------------------------
$n_\mathrm{flag}$ | [integer] | `flag` | Trip flag                      | 1             | Zero or less: alarm only, positive: relay trips
$S^\mathrm{base}$ | [MVA]     | `mva`  | Component power base           | 100.0         |
$V_\mathrm{uv}$   | [p.u.]    | `vuv`  | Undervoltage pickup            | 0.8           |
$T_\mathrm{uv}$   | [s]       | `tuv`  | Undervoltage trip time         | 2.0           |
$V_\mathrm{ov}$   | [p.u.]    | `vov`  | Overvoltage pickup             | 1.2           |
$T_\mathrm{ov}$   | [s]       | `tov`  | Overvoltage trip time          | 1.0           |
$I_\mathrm{foc}$  | [p.u.]    | `ifoc` | Field overcurrent pickup       | 1.05          | Multiple of `affl`
$K_\mathrm{foc}$  | [s]       | `kfoc` | Field overcurrent time factor  | 10.0          |
$A_\mathrm{foc}$  | [-]       | `afoc` | Field overcurrent time offset  | 1.0           |
$F_\mathrm{of}$   | [p.u.]    | `fof`  | Overfrequency pickup           | 1.03          |
$T_\mathrm{of}$   | [s]       | `tof`  | Overfrequency trip time        | 2.0           |
$F_\mathrm{uf}$   | [p.u.]    | `fuf`  | Underfrequency pickup          | 0.97          |
$T_\mathrm{uf}$   | [s]       | `tuf`  | Underfrequency trip time       | 2.0           |
$I_\mathrm{soc}$  | [p.u.]    | `isoc` | Stator overcurrent pickup      | 1.1           | Component base
$K_\mathrm{soc}$  | [s]       | `ksoc` | Stator overcurrent time factor | 10.0          |
$A_\mathrm{soc}$  | [-]       | `asoc` | Stator overcurrent time offset | 1.0           |
$P_\mathrm{mtr}$  | [p.u.]    | `pmtr` | Reverse power pickup           | -0.05         | Component base; negative
$T_\mathrm{mtr}$  | [s]       | `tmtr` | Reverse power trip time        | 15.0          |
$I_\mathrm{affl}$ | [p.u.]    | `affl` | Rated field current            | 2.75          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{uv}, T_\mathrm{ov}, T_\mathrm{of}, T_\mathrm{uf}, T_\mathrm{mtr}\} \\
  S^\mathrm{base} &> 0 \\
  0 &\le V_\mathrm{uv} < 1 \\
  V_\mathrm{ov} &> 1 \text{ or } V_\mathrm{ov} = 0 \\
  0 &\le F_\mathrm{uf} < 1 \\
  F_\mathrm{of} &> 1 \text{ or } F_\mathrm{of} = 0 \\
  I_\mathrm{foc}, K_\mathrm{foc}, I_\mathrm{soc}, K_\mathrm{soc}, I_\mathrm{affl} &> 0 \\
  A_\mathrm{foc}, A_\mathrm{soc} &< 1.05 \\
  P_\mathrm{mtr} &< 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  s_A &= \begin{cases} 1 & n_\mathrm{flag} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  m_k &= \begin{cases} 1 & V_k > 0 \\
  0 & \text{otherwise} \end{cases} \quad k \in \{\mathrm{uv}, \mathrm{ov}\} \\
  m_k &= \begin{cases} 1 & F_k > 0 \\
  0 & \text{otherwise} \end{cases} \quad k \in \{\mathrm{of}, \mathrm{uf}\} \\
  u^{\min} &= 1.05 \\
  K &= \{\mathrm{uv}, \mathrm{ov}, \mathrm{foc}, \mathrm{of}, \mathrm{uf}, \mathrm{soc}, \mathrm{mtr}\} \\
  T_r &= 5 \times 10^{-3} \\
  T_s &= 5 \times 10^{-3}
\end{aligned}
```

## Model Ports

Name    | Port   | Init  | Description
--------|--------|-------|----------------------------------------------
`bus`   | Bus    | Known | Terminal bus voltage
`speed` | Input  | Known | Machine speed deviation
`pelec` | Input  | Known | Machine electrical power
`ir`    | Input  | Known | Machine terminal current, real component
`ii`    | Input  | Known | Machine terminal current, imaginary component
`ifd`   | Input  | Known | Machine field current
`trip`  | Output | Known | Trip command; required

## Model Variables

### Internal Variables

#### Differential

Symbol | Units | Description        | Note
-------|-------|--------------------|----------------------------------
$x_k$  | [-]   | Normalized timer k | k = uv, ov, foc, of, uf, soc, mtr
$s$    | [-]   | Trip command       | Published through `trip`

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
$P_\mathrm{e}$  | [p.u.] | Machine electrical power                      | Signal port `pelec`; system base
$I_r$           | [p.u.] | Machine terminal current, real component      | Signal port `ir`; system base
$I_i$           | [p.u.] | Machine terminal current, imaginary component | Signal port `ii`; system base
$I_\mathrm{fd}$ | [p.u.] | Machine field current                         | Signal port `ifd`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`latch`](../../../../CommonMath.md#latch), [`sigmoid`](../../../../CommonMath.md#logistic-function).

```math
\begin{aligned}
  d_\mathrm{uv} &= \dfrac{1}{V_\mathrm{uv}^2 - 1}(V_r^2 + V_i^2 - V_\mathrm{uv}^2) \\
  d_\mathrm{ov} &= \dfrac{1}{V_\mathrm{ov}^2 - 1}(V_r^2 + V_i^2 - V_\mathrm{ov}^2) \\
  u_\mathrm{foc} &= \dfrac{1}{I_\mathrm{foc}I_\mathrm{affl}}I_\mathrm{fd} \\
  d_\mathrm{foc} &= \dfrac{1}{u^{\min}}u_\mathrm{foc} - 1 \\
  d_\mathrm{of} &= \dfrac{1}{F_\mathrm{of}^2 - 1}\left[(1 + \omega)^2 - F_\mathrm{of}^2\right] \\
  d_\mathrm{uf} &= \dfrac{1}{F_\mathrm{uf}^2 - 1}\left[(1 + \omega)^2 - F_\mathrm{uf}^2\right] \\
  d_\mathrm{soc} &= \left(\dfrac{k_\mathrm{base}}{u^{\min}I_\mathrm{soc}}\right)^2(I_r^2 + I_i^2) - 1 \\
  d_\mathrm{mtr} &= \dfrac{k_\mathrm{base}}{P_\mathrm{mtr}}P_\mathrm{e} - 1 \\
  p_k &= m_k\,\sigma(d_k) \quad k \in \{\mathrm{uv}, \mathrm{ov}, \mathrm{of}, \mathrm{uf}\} \\
  p_k &= \sigma(d_k) \quad k \in \{\mathrm{foc}, \mathrm{soc}, \mathrm{mtr}\} \\
  u_\mathrm{soc} &= u^{\min}\sqrt{1 + p_\mathrm{soc}d_\mathrm{soc}} \\
  f_k &= \dfrac{p_k}{T_k} - \dfrac{1}{T_r}(1 - p_k)x_k \quad k \in \{\mathrm{uv}, \mathrm{ov}, \mathrm{of}, \mathrm{uf}, \mathrm{mtr}\} \\
  f_k &= \dfrac{p_k}{K_k}(u_k - A_k) - \dfrac{1}{T_r}(1 - p_k)x_k \quad k \in \{\mathrm{foc}, \mathrm{soc}\} \\
  a &= 1 - \prod_{k \in K}\left[1 - \sigma(x_k - 1)\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_k + \text{antiwindup}(x_k, f_k;\, 0, 1) \quad k \in K \\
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
  x_k &\leftarrow 0
\end{aligned}
```

## Monitors

Monitor | Units | Description                         | Note
--------|-------|-------------------------------------|-----------------
`trip`  | [-]   | Trip command                        | $s$
`alarm` | [-]   | Trip command before the trip flag   | $a$
`xuv`   | [-]   | Normalized undervoltage timer       | $x_\mathrm{uv}$
`xov`   | [-]   | Normalized overvoltage timer        | $x_\mathrm{ov}$
`xfoc`  | [-]   | Normalized field overcurrent timer  | $x_\mathrm{foc}$
`xof`   | [-]   | Normalized overfrequency timer      | $x_\mathrm{of}$
`xuf`   | [-]   | Normalized underfrequency timer     | $x_\mathrm{uf}$
`xsoc`  | [-]   | Normalized stator overcurrent timer | $x_\mathrm{soc}$
`xmtr`  | [-]   | Normalized reverse power timer      | $x_\mathrm{mtr}$
