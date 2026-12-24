# H6E

H6E is a hydro turbine-governor model with a PID controller in speed control or
load control mode, a rate-limited gate servo with a closing buffer, a Kaplan
blade servo with deadbands, and a nonlinear single-penstock turbine.

## Notes

- The backlash widths `blg` and `blb` are not modeled and must be zero.
- The delay in the gate command feedback is one time step in PowerWorld and is
  zero here.
- Fig. 1 draws the turbine damping with the opposite sign. The sign here
  follows the equations of the PowerWorld page, so the damping opposes the
  speed deviation.
- The reference ramp follows `pref` through a rate-limited lag with the time
  constant $\epsilon_T$.
- With `tbd` of zero the first blade block is the hysteresis of Fig. 1 with a
  lag of $\epsilon_T$.
- PowerWorld raises `hdam` or moves `gmax` and `gmin` to accept an initial
  power. The model rejects such an operating point.
- Curve points after the first with a `gv` of zero or less are skipped. The
  curves are constant beyond their end points.

## Block Diagram

![H6E governor block diagram](../../../../../docs/Figures/PhasorDynamics/H6E/diagram.png)

Figure 1: H6E governor model. Figure courtesy of the
[PowerWorld H6E model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20H6E.htm).

## Model Parameters

Symbol                 | Units     | JSON     | Description                                        | Typical Value | Note
-----------------------|-----------|----------|----------------------------------------------------|---------------|--------------------------------------------------------------------------------------------------
$T^\mathrm{rate}$      | [MW]      | `trate`  | Turbine-rating power base                          | 100.0         | Required
$F_D$                  | [integer] | `fd`     | Control mode selector                              | 0             | 0: speed control with droop on gate command; nonzero: load control with droop on electrical power
$R_e$                  | [p.u.]    | `re`     | Permanent droop on electrical power                | 0.05          |
$R_g$                  | [p.u.]    | `rg`     | Permanent droop on gate command                    | 0.05          |
$T_\mathrm{pe}$        | [s]       | `tpe`    | Electrical power transducer time constant          | 0.05          |
$T_\mathrm{sp}$        | [s]       | `tsp`    | Speed transducer time constant                     | 0.05          | Negative: bus frequency replaces speed
$K_P$                  | [p.u.]    | `kp`     | Proportional gain                                  | 1.8           |
$K_I$                  | [p.u./s]  | `ki`     | Integral gain                                      | 0.25          |
$K_D$                  | [s]       | `kd`     | Derivative gain                                    | 0.3           |
$T_D$                  | [s]       | `td`     | Derivative filter time constant                    | 0.05          | Zero disables the derivative
$V_\mathrm{elm}$       | [p.u./s]  | `velm`   | Maximum gate velocity                              | 0.2           |
$G^{\max}$             | [p.u.]    | `gmax`   | Maximum gate opening                               | 1.0           |
$G^{\min}$             | [p.u.]    | `gmin`   | Minimum gate opening                               | 0.0           |
$B_\mathrm{uf}$        | [p.u.]    | `buf`    | Upper limit of the gate buffer region              | 0.0           | Zero disables the buffer
$B_\mathrm{uv}$        | [p.u./s]  | `buv`    | Maximum gate closing velocity in the buffer region | 0.0           |
$K_G$                  | [p.u./s]  | `kg`     | Gate servo gain                                    | 2.0           |
$T_G$                  | [s]       | `tg`     | Gate servo time constant                           | 0.05          |
$B_\mathrm{lg}$        | [p.u.]    | `blg`    | Gate linkage backlash                              | 0.0           | Nonzero values are rejected
$D_\mathrm{bd}$        | [p.u.]    | `dbbd`   | Blade cam output deadband                          | 0.0           |
$T_\mathrm{bd}$        | [s]       | `tbd`    | Blade cam output time constant                     | 0.5           |
$B_\mathrm{lb}$        | [p.u.]    | `blb`    | Blade linkage backlash                             | 0.0           | Nonzero values are rejected
$D_\mathrm{bs}$        | [p.u.]    | `dbbs`   | Blade servo deadband                               | 0.0           |
$T_\mathrm{bs}$        | [s]       | `tbs`    | Blade servo time constant                          | 2.0           |
$B_\mathrm{GV}^{\min}$ | [p.u.]    | `bgvmin` | Blade flow area factor at zero blade stroke        | 0.0           |
$B_\mathrm{lv}$        | [p.u./s]  | `blv`    | Maximum blade velocity                             | 0.1           |
$D_\mathrm{turb}$      | [p.u.]    | `dturb`  | Turbine damping coefficient                        | 0.5           |
$P_\mathrm{GC}$        | [p.u.]    | `pgc`    | Motoring power with closed gates                   | 0.1           |
$D_\mathrm{eff}$       | [p.u.]    | `deff`   | Off-blade-angle power decrease factor              | 0.5           |
$H_\mathrm{dam}$       | [p.u.]    | `hdam`   | Head available at the dam                          | 1.0           |
$T_W$                  | [s]       | `tw`     | Water inertia time constant                        | 1.0           |
$S_\mathrm{prate}$     | [p.u./s]  | `sprate` | Reference ramp rate                                | 0.0           | Zero or negative disables the ramp
$G_V^{(0)}$            | [p.u.]    | `gv0`    | Gate stroke at curve point 0                       | 0.11          |
$G_V^{(1)}$            | [p.u.]    | `gv1`    | Gate stroke at curve point 1                       | 0.29          |
$G_V^{(2)}$            | [p.u.]    | `gv2`    | Gate stroke at curve point 2                       | 0.62          |
$G_V^{(3)}$            | [p.u.]    | `gv3`    | Gate stroke at curve point 3                       | 0.7           |
$G_V^{(4)}$            | [p.u.]    | `gv4`    | Gate stroke at curve point 4                       | 0.74          |
$G_V^{(5)}$            | [p.u.]    | `gv5`    | Gate stroke at curve point 5                       | 0.8           |
$G_V^{(6)}$            | [p.u.]    | `gv6`    | Gate stroke at curve point 6                       | 0.85          |
$G_V^{(7)}$            | [p.u.]    | `gv7`    | Gate stroke at curve point 7                       | 0.9           |
$G_V^{(8)}$            | [p.u.]    | `gv8`    | Gate stroke at curve point 8                       | 0.95          |
$G_V^{(9)}$            | [p.u.]    | `gv9`    | Gate stroke at curve point 9                       | 1.0           |
$P_\mathrm{GV}^{(0)}$  | [p.u.]    | `pgv0`   | Turbine power at curve point 0                     | 0.0           |
$P_\mathrm{GV}^{(1)}$  | [p.u.]    | `pgv1`   | Turbine power at curve point 1                     | 0.19          |
$P_\mathrm{GV}^{(2)}$  | [p.u.]    | `pgv2`   | Turbine power at curve point 2                     | 0.68          |
$P_\mathrm{GV}^{(3)}$  | [p.u.]    | `pgv3`   | Turbine power at curve point 3                     | 0.8           |
$P_\mathrm{GV}^{(4)}$  | [p.u.]    | `pgv4`   | Turbine power at curve point 4                     | 0.84          |
$P_\mathrm{GV}^{(5)}$  | [p.u.]    | `pgv5`   | Turbine power at curve point 5                     | 0.91          |
$P_\mathrm{GV}^{(6)}$  | [p.u.]    | `pgv6`   | Turbine power at curve point 6                     | 0.95          |
$P_\mathrm{GV}^{(7)}$  | [p.u.]    | `pgv7`   | Turbine power at curve point 7                     | 0.975         |
$P_\mathrm{GV}^{(8)}$  | [p.u.]    | `pgv8`   | Turbine power at curve point 8                     | 1.0           |
$P_\mathrm{GV}^{(9)}$  | [p.u.]    | `pgv9`   | Turbine power at curve point 9                     | 1.0           |
$B_\mathrm{GV}^{(0)}$  | [p.u.]    | `bgv0`   | Blade stroke at curve point 0                      | 1.0           |
$B_\mathrm{GV}^{(1)}$  | [p.u.]    | `bgv1`   | Blade stroke at curve point 1                      | 1.0           |
$B_\mathrm{GV}^{(2)}$  | [p.u.]    | `bgv2`   | Blade stroke at curve point 2                      | 1.0           |
$B_\mathrm{GV}^{(3)}$  | [p.u.]    | `bgv3`   | Blade stroke at curve point 3                      | 1.0           |
$B_\mathrm{GV}^{(4)}$  | [p.u.]    | `bgv4`   | Blade stroke at curve point 4                      | 1.0           |
$B_\mathrm{GV}^{(5)}$  | [p.u.]    | `bgv5`   | Blade stroke at curve point 5                      | 1.0           |
$B_\mathrm{GV}^{(6)}$  | [p.u.]    | `bgv6`   | Blade stroke at curve point 6                      | 1.0           |
$B_\mathrm{GV}^{(7)}$  | [p.u.]    | `bgv7`   | Blade stroke at curve point 7                      | 1.0           |
$B_\mathrm{GV}^{(8)}$  | [p.u.]    | `bgv8`   | Blade stroke at curve point 8                      | 1.0           |
$B_\mathrm{GV}^{(9)}$  | [p.u.]    | `bgv9`   | Blade stroke at curve point 9                      | 1.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{pe}, T_D, T_G, T_\mathrm{bd}, T_\mathrm{bs}, T_W\} \\
  T^\mathrm{rate} &> 0 \\
  B_\mathrm{GV}^{\min} &\ge 0 \\
  B_\mathrm{lg}, B_\mathrm{lb} &= 0 \\
  K_G &> 0 \\
  1 + (1 - s_D)R_g K_P &> 0 \\
  G^{\min} &< G^{\max} \\
  V_\mathrm{elm} &\ne 0 \\
  H_\mathrm{dam} &> 0 \\
  P_\mathrm{GC} &\ge 0 \\
  B_\mathrm{GV}^{\min} &< 1 \\
  0 &\le G_V^{(0)}, \quad G_V^{(k)} < G_V^{(k+1)} \\
  P_\mathrm{GV}^{(k)} &\le P_\mathrm{GV}^{(k+1)} \\
  0 &\le B_\mathrm{GV}^{(0)}, \quad B_\mathrm{GV}^{(k)} \le B_\mathrm{GV}^{(k+1)}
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
  s_D &= \begin{cases} 0 & F_D = 0 \\
  1 & \text{otherwise} \end{cases} \\
  s_R &= \begin{cases} 1 & S_\mathrm{prate} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  S_\mathrm{prate} &\leftarrow \max(S_\mathrm{prate}, 0) \\
  s_B &= \begin{cases} 1 & B_\mathrm{uf} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  A_F^{\min} &= 0.005 \\
  x &\leftarrow |x| \quad x \in \{V_\mathrm{elm}, B_\mathrm{uv}, D_\mathrm{bd}, D_\mathrm{bs}, B_\mathrm{lv}\} \\
  B_\mathrm{uv} &\leftarrow \min(B_\mathrm{uv}, V_\mathrm{elm}) \\
  x &\leftarrow \max(x, 0) \quad x \in \{D_\mathrm{turb}, D_\mathrm{eff}\} \\
  K_I &\leftarrow \max(K_I, 10^{-6}) \\
  K_D &\leftarrow 0 \quad \text{when } T_D \le \epsilon_T \\
  \left(G_V^{(k)}, P_\mathrm{GV}^{(k)}, B_\mathrm{GV}^{(k)}\right) &\leftarrow \left(G_V^{(k-1)} + 1, P_\mathrm{GV}^{(k-1)}, B_\mathrm{GV}^{(k-1)}\right) \quad \text{when } k > 0 \text{ and } G_V^{(k)} \le 0 \\
  B_\mathrm{GV}^{\min} &\leftarrow \max(B_\mathrm{GV}^{\min}, 10^{-5}) \\
  Q^{(k)} &= G_V^{(k)}\left[B_\mathrm{GV}^{\min} + \left(1 - B_\mathrm{GV}^{\min}\right)B_\mathrm{GV}^{(k)}\right]
\end{aligned}
```

## Model Ports

Name    | Port   | Init    | Description
--------|--------|---------|----------------------------------
`speed` | Input  | Known   | Machine speed deviation
`freq`  | Input  | Known   | Bus frequency
`pelec` | Input  | Known   | Machine electrical power
`pref`  | Input  | Unknown | Active-power reference
`paux`  | Input  | Known   | Auxiliary active-power signal
`pmech` | Output | Known   | Mechanical power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol         | Units    | Description                         | Note
---------------|----------|-------------------------------------|----------------------------------
$x_\mathrm{e}$ | [p.u.]   | Filtered electrical power           | State 1 in Fig. 1; component base
$x_\omega$     | [p.u.]   | Filtered speed deviation            | State 2 in Fig. 1
$x_I$          | [p.u.]   | Integral controller state           | State 3 in Fig. 1; component base
$x_D$          | [p.u.]   | Derivative washout state            | State 4 in Fig. 1
$v$            | [p.u./s] | Gate velocity                       | State 5 in Fig. 1
$g$            | [p.u.]   | Gate position                       | State 6 in Fig. 1; component base
$b_H$          | [p.u.]   | Blade demand after the cam deadband | State 7 in Fig. 1
$b_B$          | [p.u.]   | Blade position                      | State 8 in Fig. 1
$q$            | [p.u.]   | Turbine flow                        | State 9 in Fig. 1; component base
$x_R$          | [p.u.]   | Ramped reference                    | Component base

#### Algebraic

Symbol         | Units  | Description                 | Note
---------------|--------|-----------------------------|---------------------------------------
$g_C$          | [p.u.] | Gate command                | Component base
$b_C$          | [p.u.] | Blade cam output            |
$a_F$          | [p.u.] | Turbine flow area           | Component base
$H$            | [p.u.] | Turbine head                | Component base
$P_T$          | [p.u.] | Turbine power at rated head | Component base
$P_\mathrm{m}$ | [p.u.] | Mechanical power            | System base; published through `pmech`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                   | Note
-----------------|--------|-------------------------------|--------------------------------------------------------------------------
$\omega$         | [p.u.] | Machine speed deviation       | Signal port `speed`
$f$              | [p.u.] | Bus frequency                 | Signal port `freq`; Required when `tsp` is negative
$P_\mathrm{e}$   | [p.u.] | Machine electrical power      | Signal port `pelec`; system base; Required when `fd` and `re` are nonzero
$P^\mathrm{ref}$ | [p.u.] | Active-power reference        | Signal port `pref`; system base
$P^\mathrm{aux}$ | [p.u.] | Auxiliary active-power signal | Signal port `paux`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`below`](../../../../CommonMath.md#below), [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`max`](../../../../CommonMath.md#maximum).

```math
\begin{aligned}
  e_\omega &= x_R + (1 - s_R)(k_\mathrm{base}P^\mathrm{ref} - x_R) + k_\mathrm{base}P^\mathrm{aux} - x_\omega \\
  e_P &= e_\omega - (1 - s_D)R_g g_C \\
  e_I &= e_P - s_D R_e x_\mathrm{e} \\
  u_I &= K_P e_P + x_I \\
  v^{\min} &= -V_\mathrm{elm} + s_B(V_\mathrm{elm} - B_\mathrm{uv})\,\text{below}(g;\, B_\mathrm{uf})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_\mathrm{e} + \dfrac{1}{T_\mathrm{pe}}(k_\mathrm{base}P_\mathrm{e} - x_\mathrm{e}) \\
  0 &= -\dot{x}_\omega + \dfrac{1}{T_\mathrm{sp}}\left[\omega + s_f(f - 1 - \omega) - x_\omega\right] \\
  0 &= -\dot{x}_I + \text{antiwindup}(u_I, K_I e_I;\, G^{\min}, G^{\max}) \\
  0 &= -\dot{x}_D + \dfrac{1}{T_D}(x_\omega - x_D) \\
  0 &= -\dot{v} + \text{antiwindup}\left(v, \dfrac{1}{T_G}\left[K_G(g_C - g) - v\right];\, -V_\mathrm{elm}, V_\mathrm{elm}\right) \\
  0 &= -\dot{g} + \text{antiwindup}\left(g, \text{clamp}(v;\, v^{\min}, V_\mathrm{elm});\, G^{\min}, G^{\max}\right) \\
  0 &= -\dot{b}_H + \dfrac{1}{T_\mathrm{bd}}\text{deadband2}(b_C - b_H;\, -D_\mathrm{bd}, D_\mathrm{bd}) \\
  0 &= -\dot{b}_B + \text{clamp}\left(\dfrac{1}{T_\mathrm{bs}}\text{deadband2}(b_H - b_B;\, -D_\mathrm{bs}, D_\mathrm{bs});\, -B_\mathrm{lv}, B_\mathrm{lv}\right) \\
  0 &= -\dot{q} + \dfrac{1}{T_W}(H_\mathrm{dam} - H) \\
  0 &= -\dot{x}_R + \text{clamp}\left(\dfrac{1}{\epsilon_T}(k_\mathrm{base}P^\mathrm{ref} - x_R);\, -S_\mathrm{prate}, S_\mathrm{prate}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -g_C + \text{clamp}\left(u_I - \dfrac{K_D}{T_D}(x_\omega - x_D);\, G^{\min}, G^{\max}\right) \\
  0 &= -b_C + N_B(g_C) \\
  0 &= -a_F + \text{max}\left(g\left[B_\mathrm{GV}^{\min} + (1 - B_\mathrm{GV}^{\min})b_B\right], A_F^{\min}\right) \\
  0 &= -q^2 + H a_F^2 \\
  0 &= -P_T + N_P(q) \\
  0 &= -k_\mathrm{base} P_\mathrm{m} + H\left[P_T - D_\mathrm{eff}(b_H - b_B)^2\right] - D_\mathrm{turb}\omega g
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
  P_\mathrm{e} &\leftarrow \text{machine electrical power or 0} \\
  P^\mathrm{aux} &\leftarrow \text{auxiliary active-power signal or 0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  H &\leftarrow H_\mathrm{dam} \\
  g &\leftarrow \text{root of } k_\mathrm{base}P_\mathrm{m} = H_\mathrm{dam}N_P\left(\sqrt{H_\mathrm{dam}}\,N_A(g)\right) - D_\mathrm{turb}\omega g \text{ in } [G^{\min}, G^{\max}] \\
  v &\leftarrow \text{clamp}^{-1}(0;\, v^{\min}, V_\mathrm{elm}) \\
  g_C &\leftarrow g + \dfrac{1}{K_G}v \\
  b_C &\leftarrow N_B(g_C) \\
  b_H, b_B &\leftarrow b_C \\
  a_F &\leftarrow N_A(g) \\
  q &\leftarrow \sqrt{H_\mathrm{dam}}\,a_F \\
  P_T &\leftarrow N_P(q) \\
  u_I &\leftarrow \text{clamp}^{-1}(g_C;\, G^{\min}, G^{\max}) \\
  x_\mathrm{e} &\leftarrow k_\mathrm{base}P_\mathrm{e} \\
  x_\omega &\leftarrow \omega + s_f(f - 1 - \omega) \\
  x_D &\leftarrow x_\omega \\
  e_P &\leftarrow s_D R_e x_\mathrm{e} \\
  x_I &\leftarrow u_I - K_P e_P \\
  x_R &\leftarrow x_\omega + e_P + (1 - s_D)R_g g_C - k_\mathrm{base}P^\mathrm{aux}
\end{aligned}
```

Initialization rejects a power that no gate in $[G^{\min}, G^{\max}]$ gives, a
gate below $B_\mathrm{uf}$ when $B_\mathrm{uv} = 0$, and $g_C$ or $u_I$ outside
$(G^{\min}, G^{\max})$.

### Output Initialization

```math
\begin{aligned}
  P^\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}x_R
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
`blade`       | [p.u.] | Blade position          | $b_B$
`flow`        | [p.u.] | Turbine flow            | $q$ (component base)
`head`        | [p.u.] | Turbine head            | $H$ (component base)

## Appendix A: Turbine Curves

The blade cam curve $N_B$ passes through the points
$(G_V^{(k)}, B_\mathrm{GV}^{(k)})$. The turbine power curve $N_P$ passes through
$(Q^{(k)}, P_\mathrm{GV}^{(k)})$, where $Q^{(k)}$ is the steady flow at rated head,
and falls by $P_\mathrm{GC}$ from $Q^{(0)}$ to zero flow. Both use the smooth
[`linseg`](../../../../CommonMath.md#linear-segment).

```math
\begin{aligned}
  N_B(g) &=
    B_\mathrm{GV}^{(0)}
    + \sum_{k=0}^{8} \text{linseg}\left(g;\, G_V^{(k)}, G_V^{(k+1)}, B_\mathrm{GV}^{(k+1)} - B_\mathrm{GV}^{(k)}\right) \\
  N_P(q) &=
    P_\mathrm{GV}^{(0)} - P_\mathrm{GC}
    + \text{linseg}\left(q;\, 0, Q^{(0)}, P_\mathrm{GC}\right)
    + \sum_{k=0}^{8} \text{linseg}\left(q;\, Q^{(k)}, Q^{(k+1)}, P_\mathrm{GV}^{(k+1)} - P_\mathrm{GV}^{(k)}\right) \\
  N_A(g) &=
    \text{max}\left(g\left[B_\mathrm{GV}^{\min} + (1 - B_\mathrm{GV}^{\min})N_B(g_C)\right], A_F^{\min}\right)
\end{aligned}
```

$N_A$ is the flow area at rest, with $g_C$ from the initial values. The motoring
segment is absent when $Q^{(0)}$ is zero. The deadbands of the blade servo are
evaluated in percent of stroke, so their smooth corners stay narrow.
