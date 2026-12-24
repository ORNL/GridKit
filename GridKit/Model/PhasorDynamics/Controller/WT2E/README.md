# WT2E

WT2E is the rotor-resistance control model of a type 2 wind turbine that moves
the external rotor resistance of WT2G until the electrical power lies on the
power-slip curve.

## Notes

- The power-slip curve is that of the turbine, with slip equal to the generator
  speed deviation and positive when generating.
- The power reference stays at its end value outside the curve.
- The proportional and integral parts share the limits $R^{\min}$ and
  $R^{\max}$.
- At rest the slip of WT2G is that at which the curve gives its electrical
  power.
- The rating `mva` is not inherited from the generator.

## Block Diagram

![WT2E rotor-resistance control block diagram](../../../../../docs/Figures/PhasorDynamics/WT2E/diagram.png)

Figure 1: WT2E rotor-resistance control model. Figure courtesy of the
[PowerWorld WT2E model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20WT2E.htm).

## Model Parameters

Symbol              | Units    | JSON          | Description                       | Typical Value | Note
--------------------|----------|---------------|-----------------------------------|---------------|---------------
$S^\mathrm{base}$   | [MVA]    | `mva`         | Component power base              | 100.0         |
$T_w$               | [s]      | `Tw`          | Speed filter time constant        | 0.05          |
$K_w$               | [p.u.]   | `Kw`          | Speed gain                        | 1.0           |
$T_p$               | [s]      | `Tp`          | Power filter time constant        | 0.05          |
$K_p$               | [p.u.]   | `Kp`          | Power gain                        | 1.0           |
$K_\mathrm{pp}$     | [p.u.]   | `Kpp`         | Proportional gain                 | 0.05          |
$K_\mathrm{ip}$     | [p.u./s] | `Kip`         | Integral gain                     | 1.0           |
$R^{\max}$          | [p.u.]   | `Rmax`        | Maximum external rotor resistance | 0.1           |
$R^{\min}$          | [p.u.]   | `Rmin`        | Minimum external rotor resistance | 0.0           |
$s_1$               | [p.u.]   | `Slip_1`      | Slip at curve point 1             | 0.0           |
$s_2$               | [p.u.]   | `Slip_2`      | Slip at curve point 2             | 0.005         |
$s_3$               | [p.u.]   | `Slip_3`      | Slip at curve point 3             | 0.012         |
$s_4$               | [p.u.]   | `Slip_4`      | Slip at curve point 4             | 0.025         |
$s_5$               | [p.u.]   | `Slip_5`      | Slip at curve point 5             | 0.045         |
$P_{\mathrm{ref}1}$ | [p.u.]   | `Power_Ref_1` | Power at curve point 1            | 0.0           | Component base
$P_{\mathrm{ref}2}$ | [p.u.]   | `Power_Ref_2` | Power at curve point 2            | 0.25          | Component base
$P_{\mathrm{ref}3}$ | [p.u.]   | `Power_Ref_3` | Power at curve point 3            | 0.5           | Component base
$P_{\mathrm{ref}4}$ | [p.u.]   | `Power_Ref_4` | Power at curve point 4            | 0.75          | Component base
$P_{\mathrm{ref}5}$ | [p.u.]   | `Power_Ref_5` | Power at curve point 5            | 1.0           | Component base

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_w, T_p\} \\
  S^\mathrm{base} &> 0 \\
  K_\mathrm{pp}, K_\mathrm{ip}, R^{\min} &\ge 0 \\
  R^{\min} &< R^{\max} \\
  P_{\mathrm{ref}1} \le P_{\mathrm{ref}2} \le P_{\mathrm{ref}3} &\le P_{\mathrm{ref}4} \le P_{\mathrm{ref}5} \\
  s_1 < s_2 < s_3 &< s_4 < s_5
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  \Delta R &= R^{\max} - R^{\min}
\end{aligned}
```

## Model Ports

Name    | Port   | Init  | Description
--------|--------|-------|-------------------------------------------
`speed` | Input  | Known | Generator speed deviation; required
`pelec` | Input  | Known | Electrical power; required
`rext`  | Output | Known | External rotor resistance output; required

## Model Variables

### Internal Variables

#### Differential

Symbol              | Units  | Description               | Note
--------------------|--------|---------------------------|-------------------------------------------------------------------------
$x_R$               | [p.u.] | Resistance integrator     | State 1 in Fig. 1 as a fraction of the range $\Delta R$ above $R^{\min}$
$\omega_\mathrm{f}$ | [p.u.] | Filtered speed deviation  | State 2 in Fig. 1
$P_\mathrm{f}$      | [p.u.] | Filtered electrical power | State 3 in Fig. 1; component base

#### Algebraic

Symbol           | Units  | Description               | Note
-----------------|--------|---------------------------|-----------------------------------------
$e$              | [p.u.] | Power error               | Component base
$R_\mathrm{ext}$ | [p.u.] | External rotor resistance | Component base; published through `rext`

### External Variables

#### Differential

None.

#### Algebraic

Symbol         | Units  | Description               | Note
---------------|--------|---------------------------|---------------------------------
$\omega$       | [p.u.] | Generator speed deviation | Signal port `speed`
$P_\mathrm{e}$ | [p.u.] | Electrical power          | Signal port `pelec`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`linseg`](../../../../CommonMath.md#linear-segment).

```math
\begin{aligned}
  f(\omega_\mathrm{f}) &= P_{\mathrm{ref}1} + \sum_{k=1}^{4}\text{linseg}\left(\dfrac{\omega_\mathrm{f} - s_k}{s_{k+1} - s_k};\, 0, 1, P_{\mathrm{ref}\,k+1} - P_{\mathrm{ref}\,k}\right)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_R + \text{antiwindup}\left(x_R, \dfrac{K_\mathrm{ip}}{\Delta R}e;\, 0, 1\right) \\
  0 &= -\dot{\omega}_\mathrm{f} + \dfrac{1}{T_w}(K_w\omega - \omega_\mathrm{f}) \\
  0 &= -\dot{P}_\mathrm{f} + \dfrac{1}{T_p}(K_p k_\mathrm{base}P_\mathrm{e} - P_\mathrm{f})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e + P_\mathrm{f} - f(\omega_\mathrm{f}) \\
  0 &= -R_\mathrm{ext} + R^{\min} + \Delta R\,\text{clamp}\left(x_R + \dfrac{K_\mathrm{pp}}{\Delta R}e;\, 0, 1\right)
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol           | Units  | JSON    | Description                      | Default
-----------------|--------|---------|----------------------------------|--------
$R_\mathrm{ext}$ | [p.u.] | `rext`  | External rotor resistance output |
$\omega$         | [p.u.] | `speed` | Generator speed deviation        | 0.0
$P_\mathrm{e}$   | [p.u.] | `pelec` | Electrical power                 | 0.0

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  \omega_\mathrm{f} &\leftarrow K_w\omega \\
  P_\mathrm{f} &\leftarrow K_p k_\mathrm{base}P_\mathrm{e} \\
  f(\omega_\mathrm{f}) &\leftarrow P_{\mathrm{ref}1} + \sum_{k=1}^{4}\text{linseg}\left(\dfrac{\omega_\mathrm{f} - s_k}{s_{k+1} - s_k};\, 0, 1, P_{\mathrm{ref}\,k+1} - P_{\mathrm{ref}\,k}\right) \\
  e &\leftarrow P_\mathrm{f} - f(\omega_\mathrm{f}) \\
  x_R &\leftarrow \dfrac{R_\mathrm{ext} - R^{\min}}{\Delta R} - \dfrac{K_\mathrm{pp}}{\Delta R}e
\end{aligned}
```

An integral at a limit starts $0.15$ beyond it, where the smooth limiter is
closed.

## Monitors

Monitor | Units  | Description                      | Note
--------|--------|----------------------------------|----------------------------------
`rext`  | [p.u.] | External rotor resistance output | $R_\mathrm{ext}$ (component base)
`error` | [p.u.] | Power error                      | $e$ (component base)
