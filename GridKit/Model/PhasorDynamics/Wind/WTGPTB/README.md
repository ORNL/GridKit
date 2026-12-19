# WTGPTB

WTGPTB regulates Type 3 turbine speed and power through blade pitch.

## Block Diagram

[WECC WTGP_B, Figure 9](https://www.wecc.org/sites/default/files/documents/products/2024/Memo_RES_Modeling_Updates_021623_Rev27b.pdf#page=23)

## Model Parameters

Symbol                                              | Units          | JSON                     | Description                        | Typical Value | Note
----------------------------------------------------|----------------|--------------------------|------------------------------------|---------------|-----
$S^\mathrm{base}$                                   | [MVA]          | `mva`                    | Turbine power base                 | Required      |
$K_\mathrm{pw},K_\mathrm{pc}$                       | [deg/p.u.]     | `Kpw`, `Kpc`             | Speed and power proportional gains | Required      |
$K_\mathrm{iw},K_\mathrm{ic}$                       | [deg/(p.u. s)] | `Kiw`, `Kic`             | Speed and power integral gains     | Required      |
$K_\mathrm{cc}$                                     | [p.u.]         | `Kcc`                    | Power-to-speed coupling gain       | Required      |
$T_\theta$                                          | [s]            | `Ttheta`                 | Pitch actuator time constant       | 0.3           |
$\theta_\mathrm{w}^{\min},\theta_\mathrm{w}^{\max}$ | [deg]          | `Thetawmin`, `Thetawmax` | Speed controller limits            | −5.0, 30.0    |
$\theta_\mathrm{c}^{\min},\theta_\mathrm{c}^{\max}$ | [deg]          | `Thetacmin`, `Thetacmax` | Power controller limits            | −5.0, 30.0    |
$\theta^{\min},\theta^{\max}$                       | [deg]          | `Thetamin`, `Thetamax`   | Pitch limits                       | 0.0, 30.0     |
$R_\theta^{\min},R_\theta^{\max}$                   | [deg/s]        | `dThetamin`, `dThetamax` | Pitch rate limits                  | −10.0, 10.0   |

### Parameter Validation

```math
\begin{aligned}
  S^\mathrm{base},T_\theta &> 0 \\
  K_\mathrm{pw},K_\mathrm{iw},K_\mathrm{pc},K_\mathrm{ic} &\ge 0 \\
  \theta_j^{\min} &< \theta_j^{\max},\quad j\in\{\mathrm{w},\mathrm{c}\} \\
  \theta^{\min} &< \theta^{\max} \\
  R_\theta^{\min} &< 0 < R_\theta^{\max}
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}}
\end{aligned}
```

## Model Ports

Name       | Port   | Init  | Description
-----------|--------|-------|------------------------------
`tspeed`   | Input  | Known | Turbine speed deviation
`speedref` | Input  | Known | Speed reference deviation
`pord`     | Input  | Known | Active-power order from REECE
`pref`     | Input  | Known | Plant active-power command
`pitch`    | Output | Known | Blade pitch angle

## Model Variables

### Internal Variables

#### Differential

Symbol                     | Units | Description            | Note
---------------------------|-------|------------------------|-----
$x_\mathrm{w}^\mathrm{PI}$ | [deg] | Speed controller state |
$x_\mathrm{c}^\mathrm{PI}$ | [deg] | Power controller state |
$\theta$                   | [deg] | Blade pitch angle      |

#### Algebraic

Symbol              | Units  | Description             | Note
--------------------|--------|-------------------------|---------------
$e_P$               | [p.u.] | Power error             | Component base
$e_\omega$          | [p.u.] | Compensated speed error |
$\theta_\mathrm{w}$ | [deg]  | Speed controller output |
$\theta_\mathrm{c}$ | [deg]  | Power controller output |

### External Variables

#### Differential

None.

#### Algebraic

Symbol                          | Units  | Description                | Note
--------------------------------|--------|----------------------------|---------------------------------
$\omega_\mathrm{t}$             | [p.u.] | Turbine speed deviation    | Signal port `tspeed`
$\omega^\mathrm{ref}$           | [p.u.] | Speed reference deviation  | Signal port `speedref`
$P^\mathrm{ord}$                | [p.u.] | Active-power order         | Signal port `pord` (system base)
$P_\mathrm{plant}^\mathrm{ref}$ | [p.u.] | Plant active-power command | Signal port `pref` (system base)

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`aslew`](../../Controller/REECB/README.md#appendix-a-aslew).

```math
\begin{aligned}
  u &= \theta_\mathrm{w}+\theta_\mathrm{c} \\
  \theta^\mathrm{cmd} &= \min(\theta^{\max},\max(\theta^{\min},u)) \\
  A_\theta(f) &= \text{antiwindup}(u,f;\theta^{\min},\theta^{\max}) \\
  A_j(f) &= \text{antiwindup}(x_j^\mathrm{PI},f;\theta_j^{\min},\theta_j^{\max}),
    \quad j\in\{\mathrm{w},\mathrm{c}\}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_\mathrm{w}^\mathrm{PI}+A_\theta(A_\mathrm{w}(K_\mathrm{iw}e_\omega)) \\
  0 &= -\dot{x}_\mathrm{c}^\mathrm{PI}+A_\theta(A_\mathrm{c}(K_\mathrm{ic}e_P)) \\
  0 &= -\dot{\theta}+\text{aslew}\!\left(
    \dfrac{\theta^\mathrm{cmd}-\theta}{T_\theta};R_\theta^{\min},R_\theta^{\max}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_P+k_\mathrm{base}(P^\mathrm{ord}-P_\mathrm{plant}^\mathrm{ref}) \\
  0 &= -e_\omega+\omega_\mathrm{t}-\omega^\mathrm{ref}+K_\mathrm{cc}e_P \\
  0 &= -\theta_\mathrm{w}+\text{clamp}(K_\mathrm{pw}e_\omega+x_\mathrm{w}^\mathrm{PI};\theta_\mathrm{w}^{\min},\theta_\mathrm{w}^{\max}) \\
  0 &= -\theta_\mathrm{c}+\text{clamp}(K_\mathrm{pc}e_P+x_\mathrm{c}^\mathrm{PI};\theta_\mathrm{c}^{\min},\theta_\mathrm{c}^{\max})
\end{aligned}
```

### External Equations

None.

## Initialization

Require $e_P=e_\omega=0$ and $\theta^{\min}\le\theta\le\theta^{\max}$.
Use the feasible power controller output closest to zero. Reject $\ell>u$.

```math
\begin{aligned}
  \ell &= \max(\theta_\mathrm{c}^{\min},\theta-\theta_\mathrm{w}^{\max}) \\
  u &= \min(\theta_\mathrm{c}^{\max},\theta-\theta_\mathrm{w}^{\min}) \\
  \theta_\mathrm{c} &\leftarrow \min(u,\max(\ell,0)) \\
  \theta_\mathrm{w} &\leftarrow \theta-\theta_\mathrm{c} \\
  x_j^\mathrm{PI} &\leftarrow \text{iclamp}(\theta_j;\theta_j^{\min},\theta_j^{\max}),
    \quad j\in\{\mathrm{w},\mathrm{c}\}
\end{aligned}
```

[`iclamp`](../../../../CommonMath.md#inverse-clamp) inverts the smooth clamp.

## Monitors

Monitor  | Units | Description             | Note
---------|-------|-------------------------|--------------------
`pitch`  | [deg] | Blade pitch angle       | $\theta$
`pitchw` | [deg] | Speed controller output | $\theta_\mathrm{w}$
`pitchc` | [deg] | Power controller output | $\theta_\mathrm{c}$
