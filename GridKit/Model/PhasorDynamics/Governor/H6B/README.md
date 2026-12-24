# H6B

H6B is a hydro turbine-governor model with a PID controller, droop on
electrical power and gate command, power pre-positioning, a rate-limited gate
servo, a Kaplan blade servo, and a nonlinear single-penstock turbine. It
includes the curve data of the H6BD container.

## Notes

- PowerWorld lists no parameters for this model. The names follow Fig. 1, its
  second page, and the autocorrection rules. The curves have the ten points of
  H6E.
- The transient boost follows a trigger with a timer and is not modeled. `Ttp`
  must be zero, and `Ptp` and `Tpw` are omitted.
- The gate backlash `Gatebl` is not modeled and must be zero.
- The delay in the gate command feedback, drawn for `Fd` of 1, is zero here.
- For `Fd` of 1 the derivative acts on the control error and is subtracted, as
  in Fig. 1. A positive `Kd` then has the opposite effect of the derivative for
  `Fd` of 0.
- All-zero `Gv` and `Agv` points select the identity gate curve, and all-zero
  `Bgv` points select a unit blade factor. The curves are constant beyond their
  end points.

## Block Diagram

![H6B governor block diagram](../../../../../docs/Figures/PhasorDynamics/H6B/diagram.png)

Figure 1: H6B governor model. Figure courtesy of the
[PowerWorld H6B model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20H6B%20and%20H6BD.htm).

## Model Parameters

Symbol                | Units     | JSON     | Description                               | Typical Value | Note
----------------------|-----------|----------|-------------------------------------------|---------------|-------------------------------------------------------------------------------------
$T^\mathrm{rate}$     | [MW]      | `Trate`  | Turbine-rating power base                 | 100.0         | Required
$F_D$                 | [integer] | `Fd`     | Control mode selector                     | 0             | 0: gain on speed error, derivative of speed; 1: both on the control error with droop
$T_\mathrm{sp}$       | [s]       | `Tsp`    | Speed transducer time constant            | 0.05          | Negative: bus frequency replaces speed
$T_\mathrm{pe}$       | [s]       | `Tpe`    | Electrical power transducer time constant | 0.05          |
$R_e$                 | [p.u.]    | `Re`     | Permanent droop on electrical power       | 0.0           |
$R_g$                 | [p.u.]    | `Rg`     | Permanent droop on gate command           | 0.05          |
$K_P$                 | [p.u.]    | `Kp`     | Proportional gain                         | 1.8           |
$K_I$                 | [p.u./s]  | `Ki`     | Integral gain                             | 0.25          |
$K_D$                 | [s]       | `Kd`     | Derivative gain                           | 0.3           |
$T_D$                 | [s]       | `Td`     | Derivative filter time constant           | 0.05          |
$T_\mathrm{tp}$       | [s]       | `Ttp`    | Transient boost duration                  | 0.0           | Nonzero values are rejected
$K_\mathrm{fp}$       | [p.u.]    | `Kfp`    | Power pre-positioning gain                | 0.0           |
$T_\mathrm{ff}$       | [s]       | `Tff`    | Pre-positioning time constant             | 1.0           |
$V_\mathrm{tp}$       | [p.u./s]  | `Vtp`    | Maximum pre-positioning velocity          | 0.1           |
$G^{\max}$            | [p.u.]    | `Gmax`   | Maximum gate opening                      | 1.0           |
$G^{\min}$            | [p.u.]    | `Gmin`   | Minimum gate opening                      | 0.0           |
$K_G$                 | [p.u./s]  | `Kg`     | Gate servo gain                           | 2.0           |
$T_G$                 | [s]       | `Tg`     | Gate servo time constant                  | 0.05          |
$V_\mathrm{elm}$      | [p.u./s]  | `Velm`   | Maximum gate velocity                     | 0.2           |
$D_\mathrm{bl}$       | [p.u.]    | `Gatebl` | Gate linkage backlash                     | 0.0           | Nonzero values are rejected
$D_\mathrm{turb}$     | [p.u.]    | `Dturb`  | Turbine damping coefficient               | 0.5           |
$D_\mathrm{bf}$       | [p.u.]    | `Dbbld`  | Blade cam input deadband                  | 0.0           |
$T_\mathrm{bf}$       | [s]       | `Tbf`    | Blade cam input time constant             | 0.5           |
$D_\mathrm{bs}$       | [p.u.]    | `Blbld`  | Blade servo deadband                      | 0.0           |
$T_\mathrm{bs}$       | [s]       | `Tbs`    | Blade servo time constant                 | 2.0           |
$T_W$                 | [s]       | `Tw`     | Water inertia time constant               | 1.0           |
$H_\mathrm{dam}$      | [p.u.]    | `Hdam`   | Head available at the dam                 | 1.0           |
$D_\mathrm{eff}$      | [p.u.]    | `Deff`   | Off-blade-angle power decrease factor     | 0.5           |
$P_\mathrm{NL}$       | [p.u.]    | `Pnl`    | No-load power                             | 0.08          |
$G_V^{(0)}$           | [p.u.]    | `Gv0`    | Gate position at curve point 0            | 0.0           |
$G_V^{(1)}$           | [p.u.]    | `Gv1`    | Gate position at curve point 1            | 0.0           |
$G_V^{(2)}$           | [p.u.]    | `Gv2`    | Gate position at curve point 2            | 0.0           |
$G_V^{(3)}$           | [p.u.]    | `Gv3`    | Gate position at curve point 3            | 0.0           |
$G_V^{(4)}$           | [p.u.]    | `Gv4`    | Gate position at curve point 4            | 0.0           |
$G_V^{(5)}$           | [p.u.]    | `Gv5`    | Gate position at curve point 5            | 0.0           |
$G_V^{(6)}$           | [p.u.]    | `Gv6`    | Gate position at curve point 6            | 0.0           |
$G_V^{(7)}$           | [p.u.]    | `Gv7`    | Gate position at curve point 7            | 0.0           |
$G_V^{(8)}$           | [p.u.]    | `Gv8`    | Gate position at curve point 8            | 0.0           |
$G_V^{(9)}$           | [p.u.]    | `Gv9`    | Gate position at curve point 9            | 0.0           |
$A_\mathrm{GV}^{(0)}$ | [p.u.]    | `Agv0`   | Gate flow area at curve point 0           | 0.0           |
$A_\mathrm{GV}^{(1)}$ | [p.u.]    | `Agv1`   | Gate flow area at curve point 1           | 0.0           |
$A_\mathrm{GV}^{(2)}$ | [p.u.]    | `Agv2`   | Gate flow area at curve point 2           | 0.0           |
$A_\mathrm{GV}^{(3)}$ | [p.u.]    | `Agv3`   | Gate flow area at curve point 3           | 0.0           |
$A_\mathrm{GV}^{(4)}$ | [p.u.]    | `Agv4`   | Gate flow area at curve point 4           | 0.0           |
$A_\mathrm{GV}^{(5)}$ | [p.u.]    | `Agv5`   | Gate flow area at curve point 5           | 0.0           |
$A_\mathrm{GV}^{(6)}$ | [p.u.]    | `Agv6`   | Gate flow area at curve point 6           | 0.0           |
$A_\mathrm{GV}^{(7)}$ | [p.u.]    | `Agv7`   | Gate flow area at curve point 7           | 0.0           |
$A_\mathrm{GV}^{(8)}$ | [p.u.]    | `Agv8`   | Gate flow area at curve point 8           | 0.0           |
$A_\mathrm{GV}^{(9)}$ | [p.u.]    | `Agv9`   | Gate flow area at curve point 9           | 0.0           |
$B_\mathrm{GV}^{(0)}$ | [p.u.]    | `Bgv0`   | Blade flow factor at curve point 0        | 0.0           |
$B_\mathrm{GV}^{(1)}$ | [p.u.]    | `Bgv1`   | Blade flow factor at curve point 1        | 0.0           |
$B_\mathrm{GV}^{(2)}$ | [p.u.]    | `Bgv2`   | Blade flow factor at curve point 2        | 0.0           |
$B_\mathrm{GV}^{(3)}$ | [p.u.]    | `Bgv3`   | Blade flow factor at curve point 3        | 0.0           |
$B_\mathrm{GV}^{(4)}$ | [p.u.]    | `Bgv4`   | Blade flow factor at curve point 4        | 0.0           |
$B_\mathrm{GV}^{(5)}$ | [p.u.]    | `Bgv5`   | Blade flow factor at curve point 5        | 0.0           |
$B_\mathrm{GV}^{(6)}$ | [p.u.]    | `Bgv6`   | Blade flow factor at curve point 6        | 0.0           |
$B_\mathrm{GV}^{(7)}$ | [p.u.]    | `Bgv7`   | Blade flow factor at curve point 7        | 0.0           |
$B_\mathrm{GV}^{(8)}$ | [p.u.]    | `Bgv8`   | Blade flow factor at curve point 8        | 0.0           |
$B_\mathrm{GV}^{(9)}$ | [p.u.]    | `Bgv9`   | Blade flow factor at curve point 9        | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{pe}, T_D, T_\mathrm{ff}, T_G, T_\mathrm{bf}, T_\mathrm{bs}, T_W\} \\
  T^\mathrm{rate} &> 0 \\
  V_\mathrm{tp}, D_\mathrm{bf}, D_\mathrm{bs} &\ge 0 \\
  F_D &\in \{0, 1\} \\
  T_\mathrm{tp} &= 0 \\
  D_\mathrm{bl} &= 0 \\
  K_I, K_G &> 0 \\
  1 + s_D R_g\left(K_P - \dfrac{K_D}{T_D}\right) &> 0 \\
  G^{\min} &< G^{\max} \\
  V_\mathrm{elm} &> 0 \\
  H_\mathrm{dam} &> 0 \\
  0 &\le P_\mathrm{NL} < 1 \\
  G_V^{(k)} &< G_V^{(k+1)} \\
  0 &\le A_\mathrm{GV}^{(0)}, \quad A_\mathrm{GV}^{(k)} \le A_\mathrm{GV}^{(k+1)} \\
  0 &< B_\mathrm{GV}^{(0)}, \quad B_\mathrm{GV}^{(k)} \le B_\mathrm{GV}^{(k+1)}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{T^\mathrm{rate}} \\
  s_f &= \begin{cases} 1 & T_\mathrm{sp} < 0 \\
  0 & \text{otherwise} \end{cases} \\
  T_\mathrm{sp} &\leftarrow \max(|T_\mathrm{sp}|, \epsilon_T) \\
  s_D &= \begin{cases} 1 & F_D = 1 \\
  0 & \text{otherwise} \end{cases} \\
  G_V^{(k)}, A_\mathrm{GV}^{(k)} &\leftarrow \dfrac{1}{9}k \quad \text{when every point of both is zero} \\
  B_\mathrm{GV}^{(k)} &\leftarrow 1 \quad \text{when every point is zero}
\end{aligned}
```

## Model Ports

Name    | Port   | Init    | Description
--------|--------|---------|----------------------------------
`speed` | Input  | Known   | Machine speed deviation
`freq`  | Input  | Known   | Bus frequency
`pelec` | Input  | Known   | Machine electrical power
`pref`  | Input  | Unknown | Active-power reference
`pmech` | Output | Known   | Mechanical power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol         | Units    | Description               | Note
---------------|----------|---------------------------|-----------------------------------
$x_\mathrm{e}$ | [p.u.]   | Filtered electrical power | State 1 in Fig. 1; component base
$x_\omega$     | [p.u.]   | Filtered speed deviation  | State 2 in Fig. 1
$x_I$          | [p.u.]   | Integral controller state | State 3 in Fig. 1; component base
$x_D$          | [p.u.]   | Derivative washout state  | State 4 in Fig. 1
$v$            | [p.u./s] | Gate velocity             | State 5 in Fig. 1
$g$            | [p.u.]   | Gate position             | State 6 in Fig. 1; component base
$x_C$          | [p.u.]   | Blade cam input           | State 7 in Fig. 1
$a_B$          | [p.u.]   | Blade flow factor         | State 8 in Fig. 1
$q$            | [p.u.]   | Turbine flow              | State 9 in Fig. 1; component base
$x_F$          | [p.u.]   | Pre-positioning signal    | State 11 in Fig. 1; component base

#### Algebraic

Symbol          | Units  | Description                          | Note
----------------|--------|--------------------------------------|---------------------------------------
$u_\mathrm{PI}$ | [p.u.] | Limited proportional-integral output | Component base
$g_C$           | [p.u.] | Gate command                         | Component base
$b_C$           | [p.u.] | Blade factor demand                  |
$a_F$           | [p.u.] | Turbine flow area                    | Component base
$H$             | [p.u.] | Turbine head                         | Component base
$P_\mathrm{m}$  | [p.u.] | Mechanical power                     | System base; published through `pmech`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description              | Note
-----------------|--------|--------------------------|----------------------------------------------------------------
$\omega$         | [p.u.] | Machine speed deviation  | Signal port `speed`
$f$              | [p.u.] | Bus frequency            | Signal port `freq`; Required when `Tsp` is negative
$P_\mathrm{e}$   | [p.u.] | Machine electrical power | Signal port `pelec`; system base; Required when `Re` is nonzero
$P^\mathrm{ref}$ | [p.u.] | Active-power reference   | Signal port `pref`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband).

```math
\begin{aligned}
  e_\omega &= k_\mathrm{base}P^\mathrm{ref} - x_\omega \\
  e &= e_\omega - R_e x_\mathrm{e} - R_g g_C \\
  e_P &= e_\omega + s_D(e - e_\omega) \\
  e_D &= x_\omega + s_D(e - x_\omega) \\
  u_I &= K_P e_P + x_I
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_\mathrm{e} + \dfrac{1}{T_\mathrm{pe}}(k_\mathrm{base}P_\mathrm{e} - x_\mathrm{e}) \\
  0 &= -\dot{x}_\omega + \dfrac{1}{T_\mathrm{sp}}\left[\omega + s_f(f - 1 - \omega) - x_\omega\right] \\
  0 &= -\dot{x}_I + \text{antiwindup}(u_I, K_I e;\, G^{\min}, G^{\max}) \\
  0 &= -\dot{x}_D + \dfrac{1}{T_D}(e_D - x_D) \\
  0 &= -\dot{v} + \text{antiwindup}\left(v, \dfrac{1}{T_G}\left[K_G(g_C - g) - v\right];\, -V_\mathrm{elm}, V_\mathrm{elm}\right) \\
  0 &= -\dot{g} + \text{antiwindup}\left(g, \text{clamp}(v;\, -V_\mathrm{elm}, V_\mathrm{elm});\, G^{\min}, G^{\max}\right) \\
  0 &= -\dot{x}_C + \dfrac{1}{T_\mathrm{bf}}\text{deadband2}(g_C - x_C;\, -D_\mathrm{bf}, D_\mathrm{bf}) \\
  0 &= -\dot{a}_B + \dfrac{1}{T_\mathrm{bs}}\text{deadband2}(b_C - a_B;\, -D_\mathrm{bs}, D_\mathrm{bs}) \\
  0 &= -\dot{q} + \dfrac{1}{T_W}(H_\mathrm{dam} - H) \\
  0 &= -\dot{x}_F + \text{clamp}\left(\dfrac{1}{T_\mathrm{ff}}\left[K_\mathrm{fp}(k_\mathrm{base}P^\mathrm{ref} - P_\mathrm{ini}) - x_F\right];\, -V_\mathrm{tp}, V_\mathrm{tp}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -u_\mathrm{PI} + \text{clamp}(u_I;\, G^{\min}, G^{\max}) \\
  0 &= -g_C + \text{clamp}\left(u_\mathrm{PI} - \dfrac{K_D}{T_D}(e_D - x_D) + x_F;\, G^{\min}, G^{\max}\right) \\
  0 &= -b_C + N_B(x_C) \\
  0 &= -a_F + N_A(g)\,a_B \\
  0 &= -q^2 + H a_F^2 \\
  0 &= -k_\mathrm{base} P_\mathrm{m} + \dfrac{1}{1 - P_\mathrm{NL}}\left[H q - D_\mathrm{turb}\omega g - P_\mathrm{NL} - D_\mathrm{eff}(b_C - a_B)^2\right]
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
  f &\leftarrow \text{bus frequency or 1.0} \\
  P_\mathrm{e} &\leftarrow \text{machine electrical power or 0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  H &\leftarrow H_\mathrm{dam} \\
  g &\leftarrow \text{root of } (1 - P_\mathrm{NL})k_\mathrm{base}P_\mathrm{m} = H_\mathrm{dam}^{3/2}N_A(g)N_B(g) - D_\mathrm{turb}\omega g - P_\mathrm{NL} \text{ in } [G^{\min}, G^{\max}] \\
  v, x_F &\leftarrow 0 \\
  g_C &\leftarrow g \\
  x_C &\leftarrow g \\
  b_C &\leftarrow N_B(g) \\
  a_B &\leftarrow b_C \\
  a_F &\leftarrow N_A(g)N_B(g) \\
  q &\leftarrow \sqrt{H_\mathrm{dam}}\,a_F \\
  u_\mathrm{PI} &\leftarrow \text{clamp}^{-1}(g_C;\, G^{\min}, G^{\max}) \\
  x_\mathrm{e} &\leftarrow k_\mathrm{base}P_\mathrm{e} \\
  x_\omega &\leftarrow \omega + s_f(f - 1 - \omega) \\
  e_\omega &\leftarrow R_e x_\mathrm{e} + R_g g_C \\
  x_D &\leftarrow (1 - s_D)x_\omega \\
  x_I &\leftarrow \text{clamp}^{-1}(u_\mathrm{PI};\, G^{\min}, G^{\max}) - (1 - s_D)K_P e_\omega \\
  P_\mathrm{ini} &\leftarrow x_\omega + e_\omega
\end{aligned}
```

Initialization rejects a power that no gate in $[G^{\min}, G^{\max}]$ gives and
$g_C$ or $u_\mathrm{PI}$ outside $(G^{\min}, G^{\max})$.

### Output Initialization

```math
\begin{aligned}
  P^\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}P_\mathrm{ini}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor       | Units  | Description             | Note
--------------|--------|-------------------------|-----------------------------
`pmech`       | [p.u.] | Mechanical power output | $P_\mathrm{m}$ (system base)
`gatecommand` | [p.u.] | Gate command            | $g_C$ (component base)
`gate`        | [p.u.] | Gate position           | $g$ (component base)
`blade`       | [p.u.] | Blade flow factor       | $a_B$
`flow`        | [p.u.] | Turbine flow            | $q$ (component base)
`head`        | [p.u.] | Turbine head            | $H$ (component base)

## Appendix A: Turbine Curves

The gate flow area $N_A$ passes through the points
$(G_V^{(k)}, A_\mathrm{GV}^{(k)})$ and the blade cam curve $N_B$ through
$(G_V^{(k)}, B_\mathrm{GV}^{(k)})$. Both use the smooth
[`linseg`](../../../../CommonMath.md#linear-segment).

```math
\begin{aligned}
  N_A(g) &=
    A_\mathrm{GV}^{(0)}
    + \sum_{k=0}^{8} \text{linseg}\left(g;\, G_V^{(k)}, G_V^{(k+1)}, A_\mathrm{GV}^{(k+1)} - A_\mathrm{GV}^{(k)}\right) \\
  N_B(g) &=
    B_\mathrm{GV}^{(0)}
    + \sum_{k=0}^{8} \text{linseg}\left(g;\, G_V^{(k)}, G_V^{(k+1)}, B_\mathrm{GV}^{(k+1)} - B_\mathrm{GV}^{(k)}\right)
\end{aligned}
```

The deadbands of the blade servo are evaluated in percent of stroke, so their
smooth corners stay narrow.
