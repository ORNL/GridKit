# OEL3C

OEL3C is the IEEE 421.5 summation-point over-excitation limiter. An integrator
of the field-signal error sets an inverse-time delay, after which a PI action
lowers the excitation.

## Notes

- $V_\mathrm{oel}$ is negative when limiting and suits a summing junction, not
  a low-value gate. An inactive limiter publishes the smaller of
  $V_{\mathrm{OEL}1}^{\max}$ and $V_{\mathrm{OEL}2}^{\max}$.
- The integrator travels from $V_{\mathrm{OEL}1}^{\max} + 0.15$ to 0 before the
  limiter acts. A large $V_{\mathrm{OEL}1}^{\max}$ makes the smoothing offset
  0.15 negligible.
- $K_\mathrm{SCALE}$ converts the input signal to per unit of its rated value.

## Block Diagram

![OEL3C limiter block diagram](../../../../../docs/Figures/PhasorDynamics/OEL3C/diagram.png)

Figure 1: OEL3C limiter model. Figure courtesy of the
[PowerWorld OEL3C model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Over%20Excitation%20Limiter%20OEL3C.htm).

## Model Parameters

Symbol                     | Units     | JSON       | Description                       | Typical Value | Note
---------------------------|-----------|------------|-----------------------------------|---------------|-------------------------------------------------------------
$I_\mathrm{in}$            | [integer] | `OELInput` | Limited signal                    | 0             | 0: field current, 1: field voltage, 2: exciter field current
$I_\mathrm{TF}$            | [p.u.]    | `ITFpu`    | Pickup level                      | 1.05          | Per unit of the rated value
$K_\mathrm{SCALE}$         | [p.u.]    | `Kscale`   | Input signal scaling factor       | 0.37          | Inverse of the rated value
$T_F$                      | [s]       | `TF`       | Measurement time constant         | 0.02          |
$K_1$                      | [integer] | `K1`       | Exponent of the error calculation | 2             | 1 to 4
$K_\mathrm{OEL}$           | [p.u.]    | `Koel`     | Limiter gain                      | 10.0          |
$T_\mathrm{OEL}$           | [s]       | `Toel`     | Integral time constant            | 30.0          |
$K_\mathrm{POEL}$          | [p.u.]    | `KPoel`    | Proportional gain                 | 0.02          |
$V_{\mathrm{OEL}1}^{\max}$ | [p.u.]    | `VOELmax1` | Maximum integrator output         | 10.0          |
$V_{\mathrm{OEL}1}^{\min}$ | [p.u.]    | `VOELmin1` | Minimum integrator output         | -0.2          |
$V_{\mathrm{OEL}2}^{\max}$ | [p.u.]    | `VOELmax2` | Maximum limiter output            | 0.0           |
$V_{\mathrm{OEL}2}^{\min}$ | [p.u.]    | `VOELmin2` | Minimum limiter output            | -0.2          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_F, T_\mathrm{OEL}\} \\
  K_\mathrm{POEL}, V_{\mathrm{OEL}1}^{\max}, V_{\mathrm{OEL}2}^{\max} &\ge 0 \\
  I_\mathrm{in} &\in \{0, 1, 2\} \\
  K_1 &\in \{1, 2, 3, 4\} \\
  I_\mathrm{TF}, K_\mathrm{SCALE}, K_\mathrm{OEL} &> 0 \\
  V_{\mathrm{OEL}1}^{\min}, V_{\mathrm{OEL}2}^{\min} &< 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  s_{\mathrm{in},k} &= \begin{cases} 1 & I_\mathrm{in} = k \\
  0 & \text{otherwise} \end{cases}, \quad k \in \{0, 1, 2\} \\
  s_n &= \begin{cases} 1 & K_1 \ge n \\
  0 & \text{otherwise} \end{cases}, \quad n \in \{2, 3, 4\} \\
  s_1 &= \begin{cases} 1 & V_{\mathrm{OEL}1}^{\max} < V_{\mathrm{OEL}2}^{\max} \\
  0 & \text{otherwise} \end{cases}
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

Symbol            | Units  | Description           | Note
------------------|--------|-----------------------|-----------------------------------------------
$x_\mathrm{TF}$   | [p.u.] | Filtered field signal | State 1 in Fig. 1; per unit of the rated value
$V_\mathrm{IOEL}$ | [p.u.] | Integrator output     | State 2 in Fig. 1

#### Algebraic

Symbol           | Units  | Description                  | Note
-----------------|--------|------------------------------|-------------------------
$e_F$            | [p.u.] | Amplified field-signal error | Negative above pickup
$V_\mathrm{oel}$ | [p.u.] | Limiter output               | Published through `voel`

### External Variables

#### Differential

None.

#### Algebraic

Symbol          | Units  | Description                  | Note
----------------|--------|------------------------------|------------------
$I_\mathrm{fd}$ | [p.u.] | Machine field current        | Signal port `ifd`
$E_\mathrm{fd}$ | [p.u.] | Machine field voltage        | Signal port `efd`
$V_\mathrm{FE}$ | [p.u.] | Exciter field-current signal | Signal port `vfe`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`below`](../../../../CommonMath.md#below), [`clamp`](../../../../CommonMath.md#clamp), [`min`](../../../../CommonMath.md#minimum).

```math
\begin{aligned}
  u_F &= s_{\mathrm{in},0} I_\mathrm{fd} + s_{\mathrm{in},1} E_\mathrm{fd} + s_{\mathrm{in},2} V_\mathrm{FE} \\
  s_\mathrm{SW1} &= \text{below}(V_\mathrm{IOEL};\, 0) \\
  V_I &= V_\mathrm{IOEL} + s_1\left[\text{min}(V_\mathrm{IOEL}, V_{\mathrm{OEL}1}^{\max}) - V_\mathrm{IOEL}\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_\mathrm{TF} + \dfrac{1}{T_F}(K_\mathrm{SCALE} u_F - x_\mathrm{TF}) \\
  0 &= -\dot{V}_\mathrm{IOEL} + \dfrac{1}{T_\mathrm{OEL}}\,\text{antiwindup}(V_\mathrm{IOEL}, e_F;\, V_{\mathrm{OEL}1}^{\min}, V_{\mathrm{OEL}1}^{\max})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_F + K_\mathrm{OEL}\left(I_\mathrm{TF}^{K_1} - x_\mathrm{TF}^{K_1}\right) \\
  0 &= -V_\mathrm{oel} + \text{clamp}(V_I + K_\mathrm{POEL} s_\mathrm{SW1} e_F;\, V_{\mathrm{OEL}2}^{\min}, V_{\mathrm{OEL}2}^{\max})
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
  x_\mathrm{TF} &\leftarrow K_\mathrm{SCALE} u_F \\
  e_F &\leftarrow K_\mathrm{OEL}\left(I_\mathrm{TF}^{K_1} - x_\mathrm{TF}^{K_1}\right) \\
  V_\mathrm{IOEL} &\leftarrow V_{\mathrm{OEL}1}^{\max} + 0.15
\end{aligned}
```

## Monitors

Monitor | Units  | Description                  | Note
--------|--------|------------------------------|------------------
`voel`  | [p.u.] | Limiter output               | $V_\mathrm{oel}$
`vioel` | [p.u.] | Integrator output            | $V_\mathrm{IOEL}$
`ef`    | [p.u.] | Amplified field-signal error | $e_F$
