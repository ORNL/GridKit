# IEEEG3GE

IEEEG3GE is the PSLF form IEEEG3_GE of the IEEE type 3 speed-governor model for
hydro units, with a speed deadband, a rate-limited gate servo, permanent and
transient droop, a nonlinear gain curve, and a linear penstock.

## Notes

- `db1` is in Hz and applies to speed on the system frequency base
  $f^\mathrm{sys}$. PowerWorld Simulator reads `db1` but does not apply it.
- The deadband hysteresis `Eps` and the gate backlash `db2` are not modeled and
  must be zero.
- The unused PowerWorld parameter `Spare` is omitted.

## Block Diagram

![IEEEG3GE governor block diagram](../../../../../docs/Figures/PhasorDynamics/IEEEG3GE/diagram.png)

Figure 1: IEEEG3GE governor model. Figure courtesy of the
[PowerWorld IEEEG3GE model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20IEEEG3_GE.htm).

## Model Parameters

Symbol                | Units    | JSON    | Description                         | Typical Value | Note
----------------------|----------|---------|-------------------------------------|---------------|--------------------------------
$T^\mathrm{rate}$     | [MW]     | `Trate` | Turbine-rating power base           | 100.0         | Required
$T_G$                 | [s]      | `Tg`    | Gate servo time constant            | 0.2           |
$T_P$                 | [s]      | `Tp`    | Pilot servo valve time constant     | 0.04          |
$U_O$                 | [p.u./s] | `Uo`    | Maximum valve opening velocity      | 0.1           |
$U_C$                 | [p.u./s] | `Uc`    | Maximum valve closing velocity      | -0.1          | Negative
$P^{\max}$            | [p.u.]   | `Pmax`  | Maximum gate opening                | 1.0           |
$P^{\min}$            | [p.u.]   | `Pmin`  | Minimum gate opening                | 0.0           |
$R_\mathrm{perm}$     | [p.u.]   | `Rperm` | Permanent droop                     | 0.05          |
$R_\mathrm{temp}$     | [p.u.]   | `Rtemp` | Temporary droop                     | 0.3           |
$T_R$                 | [s]      | `Tr`    | Dashpot time constant               | 5.0           |
$T_W$                 | [s]      | `Tw`    | Water inertia time constant         | 1.0           |
$K_\mathrm{turb}$     | [p.u.]   | `Kturb` | Turbine gain                        | 1.0           |
$A_\mathrm{turb}$     | [-]      | `Aturb` | Turbine lead factor                 | -1.0          |
$B_\mathrm{turb}$     | [-]      | `Bturb` | Turbine lag factor                  | 0.5           |
$D_1$                 | [Hz]     | `db1`   | Speed deadband half-width           | 0.0           |
$\epsilon$            | [Hz]     | `Eps`   | Deadband hysteresis                 | 0.0           | Nonzero values are rejected
$D_2$                 | [MW]     | `db2`   | Gate backlash width                 | 0.0           | Nonzero values are rejected
$G_V^{(1)}$           | [p.u.]   | `Gv1`   | Gate position of gain curve point 1 | 0.0           | All points zero: identity curve
$P_\mathrm{GV}^{(1)}$ | [p.u.]   | `Pgv1`  | Power of gain curve point 1         | 0.0           |
$G_V^{(2)}$           | [p.u.]   | `Gv2`   | Gate position of gain curve point 2 | 0.0           |
$P_\mathrm{GV}^{(2)}$ | [p.u.]   | `Pgv2`  | Power of gain curve point 2         | 0.0           |
$G_V^{(3)}$           | [p.u.]   | `Gv3`   | Gate position of gain curve point 3 | 0.0           |
$P_\mathrm{GV}^{(3)}$ | [p.u.]   | `Pgv3`  | Power of gain curve point 3         | 0.0           |
$G_V^{(4)}$           | [p.u.]   | `Gv4`   | Gate position of gain curve point 4 | 0.0           |
$P_\mathrm{GV}^{(4)}$ | [p.u.]   | `Pgv4`  | Power of gain curve point 4         | 0.0           |
$G_V^{(5)}$           | [p.u.]   | `Gv5`   | Gate position of gain curve point 5 | 0.0           |
$P_\mathrm{GV}^{(5)}$ | [p.u.]   | `Pgv5`  | Power of gain curve point 5         | 0.0           |
$G_V^{(6)}$           | [p.u.]   | `Gv6`   | Gate position of gain curve point 6 | 0.0           |
$P_\mathrm{GV}^{(6)}$ | [p.u.]   | `Pgv6`  | Power of gain curve point 6         | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_G, T_P, T_R, T_W\} \\
  T^\mathrm{rate} &> 0 \\
  D_1 &\ge 0 \\
  U_C &< 0 < U_O \\
  P^{\min} &< P^{\max} \\
  K_\mathrm{turb}, B_\mathrm{turb} &> 0 \\
  G_V^{(k)} &< G_V^{(k+1)} \quad k \in \{1, \ldots, 5\},\ \text{curve supplied} \\
  P_\mathrm{GV}^{(k)} &\le P_\mathrm{GV}^{(k+1)} \quad k \in \{1, \ldots, 5\} \\
  P_\mathrm{GV}^{(1)} &< P_\mathrm{GV}^{(6)} \quad \text{curve supplied} \\
  G_V^{(1)} &\le P^{\min}, \quad P^{\max} \le G_V^{(6)} \quad \text{curve supplied} \\
  \epsilon &= 0 \\
  D_2 &= 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{T^\mathrm{rate}} \\
  N_\mathrm{GV}(x) &= \begin{cases} x & \text{all curve points zero} \\
  P_\mathrm{GV}^{(1)} + \displaystyle\sum_{k=1}^{5} \text{linseg}\left(x;\, G_V^{(k)}, G_V^{(k+1)}, P_\mathrm{GV}^{(k+1)} - P_\mathrm{GV}^{(k)}\right) & \text{otherwise} \end{cases}
\end{aligned}
```

## Model Ports

Name    | Port   | Init    | Description
--------|--------|---------|----------------------------------
`speed` | Input  | Known   | Machine speed deviation
`pref`  | Input  | Unknown | Active-power reference
`paux`  | Input  | Known   | Auxiliary power input
`pmech` | Output | Known   | Mechanical power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description                | Note
-------|--------|----------------------------|----------------------------------
$x_T$  | [p.u.] | Turbine and penstock state | State 1 in Fig. 1; component base
$x_P$  | [p.u.] | Pilot valve position       | State 2 in Fig. 1
$g$    | [p.u.] | Gate position              | State 3 in Fig. 1; component base
$x_R$  | [p.u.] | Transient droop state      | State 4 in Fig. 1; component base

#### Algebraic

Symbol          | Units  | Description      | Note
----------------|--------|------------------|---------------------------------------
$P_\mathrm{GV}$ | [p.u.] | Gain-curve power | Component base
$P_\mathrm{m}$  | [p.u.] | Mechanical power | System base; published through `pmech`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description             | Note
-----------------|--------|-------------------------|--------------------------------
$\omega$         | [p.u.] | Machine speed deviation | Signal port `speed`
$P^\mathrm{ref}$ | [p.u.] | Active-power reference  | Signal port `pref`; system base
$P^\mathrm{aux}$ | [p.u.] | Auxiliary power input   | Signal port `paux`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`deadband1`](../../../../CommonMath.md#type-i-deadband), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  \omega_\mathrm{db} &= \dfrac{1}{f^\mathrm{sys}}\text{deadband1}(f^\mathrm{sys}\omega;\, -D_1, D_1) \\
  e &= k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - \omega_\mathrm{db} - R_\mathrm{perm}g - R_\mathrm{temp}(g - x_R)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_T + \dfrac{1}{B_\mathrm{turb}T_W}(P_\mathrm{GV} - x_T) \\
  0 &= -\dot{x}_P + \dfrac{1}{T_P}(e - x_P) \\
  0 &= -\dot{g} + \text{antiwindup}\left(g, \text{clamp}\left(\dfrac{1}{T_G}x_P;\, U_C, U_O\right);\, P^{\min}, P^{\max}\right) \\
  0 &= -\dot{x}_R + \dfrac{1}{T_R}(g - x_R)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -P_\mathrm{GV} + N_\mathrm{GV}(g) \\
  0 &= -k_\mathrm{base} P_\mathrm{m} + K_\mathrm{turb}\,\text{leadlag}(P_\mathrm{GV}, x_T; A_\mathrm{turb}T_W, B_\mathrm{turb}T_W)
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
  P^\mathrm{aux} &\leftarrow \text{auxiliary power input or 0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  P_\mathrm{GV} &\leftarrow \dfrac{k_\mathrm{base}}{K_\mathrm{turb}}P_\mathrm{m} \\
  x_T &\leftarrow P_\mathrm{GV} \\
  g &\leftarrow N_\mathrm{GV}^{-1}(P_\mathrm{GV}) \\
  x_R &\leftarrow g \\
  x_P &\leftarrow T_G\,\text{clamp}^{-1}(0;\, U_C, U_O) \\
  \omega_\mathrm{db} &\leftarrow \dfrac{1}{f^\mathrm{sys}}\text{deadband1}(f^\mathrm{sys}\omega;\, -D_1, D_1)
\end{aligned}
```

Initialization rejects $P_\mathrm{GV}$ outside the gain curve and $g$ outside
$[P^{\min}, P^{\max}]$.

### Output Initialization

```math
\begin{aligned}
  P^\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}(\omega_\mathrm{db} + R_\mathrm{perm}g + x_P) - P^\mathrm{aux}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor | Units  | Description             | Note
--------|--------|-------------------------|-----------------------------
`pmech` | [p.u.] | Mechanical power output | $P_\mathrm{m}$ (system base)
`gate`  | [p.u.] | Gate position           | $g$ (component base)
`pilot` | [p.u.] | Pilot valve position    | $x_P$
