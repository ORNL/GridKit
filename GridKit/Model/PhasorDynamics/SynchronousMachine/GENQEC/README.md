# GENQEC

GENQEC is a sixth-order synchronous machine model, equal to GENROU without
saturation and with $X''_q = X''_d$. Saturation scales the inductances, time
constants, field voltage, and field current of both axes, and $K_w$ raises the
field current with $I_d$.

## Notes

- $T'_{q0} = 0$ or $X'_q = 0$ selects one amortisseur winding per axis and no
  other rotor winding on the quadrature axis.
- $T''_{d0} = 0$ or $T''_{q0} = 0$ selects a machine without amortisseur
  windings.
- The acceleration factor `Accel` of the PowerWorld network iteration does not
  apply.
- The voltage-compensation parameters `RComp` and `XComp` do not apply because
  exciters read the terminal bus voltage.

## Block Diagram

![GENQEC machine block diagram](../../../../../docs/Figures/PhasorDynamics/GENQEC/diagram.png)

Figure 1: GENQEC machine model. Figure courtesy of the
[PowerWorld GENQEC model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Machine%20Model%20GENQEC.htm).

## Model Parameters

Symbol            | Units     | JSON      | Description                                              | Typical Value | Note
------------------|-----------|-----------|----------------------------------------------------------|---------------|---------------------------------------------------------
$H$               | [s]       | `H`       | Rotor inertia constant                                   | 3.0           |
$D$               | [p.u.]    | `D`       | Damping coefficient                                      | 0.0           |
$R_\mathrm{a}$    | [p.u.]    | `Ra`      | Stator resistance                                        | 0.0           |
$T'_{d0}$         | [s]       | `Tdop`    | Open circuit direct axis transient time constant         | 7.0           |
$T''_{d0}$        | [s]       | `Tdopp`   | Open circuit direct axis sub-transient time constant     | 0.04          | Zero without the winding
$T'_{q0}$         | [s]       | `Tqop`    | Open circuit quadrature axis transient time constant     | 0.75          | Zero without the winding
$T''_{q0}$        | [s]       | `Tqopp`   | Open circuit quadrature axis sub-transient time constant | 0.05          | Zero without the winding
$X_d$             | [p.u.]    | `Xd`      | Direct axis synchronous reactance                        | 2.1           |
$X'_{d}$          | [p.u.]    | `Xdp`     | Direct axis transient reactance                          | 0.2           |
$X''_{d}$         | [p.u.]    | `Xdpp`    | Direct axis sub-transient reactance                      | 0.18          |
$X_q$             | [p.u.]    | `Xq`      | Quadrature axis synchronous reactance                    | 2.0           |
$X'_{q}$          | [p.u.]    | `Xqp`     | Quadrature axis transient reactance                      | 0.5           | Zero selects $X_q$
$X''_{q}$         | [p.u.]    | `Xqpp`    | Quadrature axis sub-transient reactance                  | 0.18          |
$X_{\ell}$        | [p.u.]    | `Xl`      | Stator leakage reactance                                 | 0.15          |
$S_{10}$          | [p.u.]    | `S10`     | Saturation factor at 1.0 pu flux                         | 0.0           |
$S_{12}$          | [p.u.]    | `S12`     | Saturation factor at 1.2 pu flux                         | 0.0           |
$K_w$             | [p.u.]    | `Kw`      | Direct axis current multiplier of the field current      | 0.0           |
$s_\mathrm{sat}$  | [integer] | `SatFunc` | Saturation curve                                         | 0             | 1: scaled quadratic, 2: quadratic, otherwise exponential
$S^\mathrm{base}$ | [MVA]     | `mva`     | Machine power base                                       | 100.0         |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T'_{d0}\} \\
  S^\mathrm{base} &> 0 \\
  R_\mathrm{a}, T''_{d0}, T'_{q0}, T''_{q0}, X'_{q}, S_{10}, S_{12} &\ge 0 \\
  H &> 0 \\
  0 \le X_\ell < X'_d &\le X_d \\
  X_\ell < \bar{X}'_q &\le X_q \\
  \bar{X}''_d > 0,\quad X_\ell \le \bar{X}''_d &\le X'_d \\
  \bar{X}''_q > 0,\quad X_\ell \le \bar{X}''_q &\le \bar{X}'_q \\
  S_{10} &< S_{12} \text{ unless both are zero} \\
  S_{10} &> 0 \text{ when } S_{12} > 0 \text{ and } s_\mathrm{sat} \notin \{1, 2\}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  \bar{X}''_d &= \begin{cases}
      X''_d & T''_{d0}, T''_{q0} > 0 \\
      X'_d & \text{otherwise}
    \end{cases} \\
  \bar{X}'_q &= \begin{cases}
      X'_q & T'_{q0}, T''_{d0}, T''_{q0}, X'_q > 0 \\
      X_q & \text{otherwise}
    \end{cases} \\
  \bar{X}''_q &= \begin{cases}
      X''_q & T''_{d0}, T''_{q0} > 0 \\
      X_q & \text{otherwise}
    \end{cases} \\
  \bar{T}''_{d0} &= \max(T''_{d0}, \epsilon_T) \\
  \bar{T}'_{q0} &= \max(T'_{q0}, \epsilon_T) \\
  \bar{T}''_{q0} &= \max(T''_{q0}, \epsilon_T) \\
  X_{d1} &= X_d - X'_d \\
  X_{d2} &= X'_d - X_\ell \\
  X_{d3} &= \dfrac{X'_d - \bar{X}''_d}{X_{d2}^2} \\
  X_{d4} &= \dfrac{X'_d - \bar{X}''_d}{X_{d2}} \\
  X_{d5} &= \dfrac{\bar{X}''_d - X_\ell}{X_{d2}} \\
  X_{q1} &= X_q - \bar{X}'_q \\
  X_{q2} &= \bar{X}'_q - X_\ell \\
  X_{q3} &= \dfrac{\bar{X}'_q - \bar{X}''_q}{X_{q2}^2} \\
  X_{q4} &= \dfrac{\bar{X}'_q - \bar{X}''_q}{X_{q2}} \\
  X_{q5} &= \dfrac{\bar{X}''_q - X_\ell}{X_{q2}} \\
  S_E &= \begin{cases}
      S_{10} & s_\mathrm{sat} \notin \{1, 2\} \\
      0 & \text{otherwise}
    \end{cases} \\
  n_\mathrm{sat} &= \dfrac{\ln(S_{12}/S_{10})}{\ln 1.2} \\
  S_A &= \begin{cases}
      \dfrac{1.2\sqrt{S_{10}/(1.2 S_{12})} - 1}{\sqrt{S_{10}/(1.2 S_{12})} - 1} & s_\mathrm{sat} = 1 \\
      \dfrac{1.2\sqrt{S_{10}/S_{12}} - 1}{\sqrt{S_{10}/S_{12}} - 1} & s_\mathrm{sat} = 2
    \end{cases} \\
  S_B &= \begin{cases}
      \dfrac{S_{12}}{(1.2 - S_A)^2} & s_\mathrm{sat} = 2 \\
      0 & \text{otherwise}
    \end{cases} \\
  S_C &= \begin{cases}
      \dfrac{1.2 S_{12}}{(1.2 - S_A)^2} & s_\mathrm{sat} = 1 \\
      0 & \text{otherwise}
    \end{cases}
\end{aligned}
```

The saturation constants are zero with $S_{10} = S_{12} = 0$.

## Model Ports

Name    | Port   | Init  | Description
--------|--------|-------|-------------------------------------
`bus`   | Bus    | Known | Terminal bus voltage
`pmech` | Input  | Known | Mechanical power input
`efd`   | Input  | Known | Field-voltage input
`speed` | Output | Known | Machine speed deviation
`ifd`   | Output | Known | Machine field current
`pelec` | Output | Known | Electrical power output
`ir`    | Output | Known | Terminal-current real component
`ii`    | Output | Known | Terminal-current imaginary component

## Model Variables

### Internal Variables

#### Differential

Symbol    | Units  | Description                        | Note
----------|--------|------------------------------------|--------------------------
$\delta$  | [rad]  | Rotor angle                        |
$\omega$  | [p.u.] | Speed deviation                    | Published through `speed`
$E'_q$    | [p.u.] | Quadrature axis transient flux     | State 3 in Fig. 1
$\psi'_d$ | [p.u.] | Direct axis sub-transient flux     | State 4 in Fig. 1
$E'_d$    | [p.u.] | Direct axis transient flux         | State 5 in Fig. 1
$\psi'_q$ | [p.u.] | Quadrature axis sub-transient flux | State 6 in Fig. 1

#### Algebraic

Symbol           | Units  | Description                              | Note
-----------------|--------|------------------------------------------|------------------------------------------------------------------------------------------------
$\psi''_d$       | [p.u.] | Total direct axis sub-transient flux     |
$\psi''_q$       | [p.u.] | Total quadrature axis sub-transient flux |
$k_\mathrm{sat}$ | [p.u.] | Saturation coefficient                   | $S_a$ in Fig. 1
$T_\mathrm{e}$   | [p.u.] | Electrical torque                        | Machine base
$I_d$            | [p.u.] | Direct axis terminal current             | Machine base
$I_q$            | [p.u.] | Quadrature axis terminal current         | Machine base
$I_r$            | [p.u.] | Terminal current, real component         | System base; published through `ir`
$I_i$            | [p.u.] | Terminal current, imaginary component    | System base; published through `ii`
$I_\mathrm{fd}$  | [p.u.] | Field current                            | $L_\mathrm{ad}I_\mathrm{fd}$, equal to $E_\mathrm{fd}$ at steady state; published through `ifd`
$P_\mathrm{e}$   | [p.u.] | Terminal electrical power                | System base; published through `pelec`

### External Variables

#### Differential

None.

#### Algebraic

Symbol          | Units  | Description                           | Note
----------------|--------|---------------------------------------|---------------------------------
$V_r$           | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$           | [p.u.] | Terminal voltage, imaginary component | Bus input
$P_\mathrm{m}$  | [p.u.] | Mechanical power input                | Signal port `pmech`; system base
$E_\mathrm{fd}$ | [p.u.] | Field-voltage input                   | Signal port `efd`

## Model Equations

Functions: [`clamp`](../../../../CommonMath.md#clamp), [`qramp`](../../../../CommonMath.md#quadratic-ramp).

```math
\begin{aligned}
  V_d^\mathrm{t} &= V_r\sin\delta - V_i\cos\delta \\
  V_q^\mathrm{t} &= V_r\cos\delta + V_i\sin\delta \\
  \psi_\mathrm{ag} &= \dfrac{1}{1 + \omega}\sqrt{(V_q^\mathrm{t} + R_\mathrm{a}I_q + X_\ell I_d)^2 + (V_d^\mathrm{t} + R_\mathrm{a}I_d - X_\ell I_q)^2} \\
  S_d &= 1 + k_\mathrm{sat} \\
  X_d^\mathrm{s} &= X_\ell + \dfrac{\bar{X}''_d - X_\ell}{S_d} \\
  X_q^\mathrm{s} &= X_\ell + \dfrac{\bar{X}''_q - X_\ell}{S_d} \\
  \Delta_d &= S_d(E'_q - \psi'_d) - X_{d2}I_d \\
  \Delta_q &= S_d(E'_d - \psi'_q) + X_{q2}I_q \\
  K_\mathrm{idw} &= \text{clamp}(K_w I_d;\, -0.4, 0.4)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{\delta} + 2\pi f_\mathrm{base}\,\omega \\
  0 &= -\dot{\omega} + \dfrac{1}{2H}\left(\dfrac{k_\mathrm{base}P_\mathrm{m} - D\omega}{1 + \omega} - T_\mathrm{e}\right) \\
  0 &= -\dot{E}'_q + \dfrac{1}{T'_{d0}}(E_\mathrm{fd} - I_\mathrm{fd}) \\
  0 &= -\dot{\psi}'_d + \dfrac{1}{\bar{T}''_{d0}}\Delta_d \\
  0 &= -\dot{E}'_d + \dfrac{1}{\bar{T}'_{q0}}\left[-S_d E'_d + X_{q1}(I_q - X_{q3}\Delta_q)\right] \\
  0 &= -\dot{\psi}'_q + \dfrac{1}{\bar{T}''_{q0}}\Delta_q
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -\psi''_d + X_{d5}E'_q + X_{d4}\psi'_d \\
  0 &= -\psi''_q - X_{q5}E'_d - X_{q4}\psi'_q \\
  0 &= -k_\mathrm{sat} + S_E\,\psi_\mathrm{ag}^{n_\mathrm{sat}} + \left(S_B + \dfrac{S_C}{\psi_\mathrm{ag}}\right)\text{qramp}(\psi_\mathrm{ag} - S_A) \\
  0 &= -T_\mathrm{e} + (\psi''_d - X_d^\mathrm{s}I_d)I_q - (\psi''_q - X_q^\mathrm{s}I_q)I_d \\
  0 &= -I_d + k_\mathrm{base}(I_r\sin\delta - I_i\cos\delta) \\
  0 &= -I_q + k_\mathrm{base}(I_r\cos\delta + I_i\sin\delta) \\
  0 &= -V_d^\mathrm{t} + (1 + \omega)(-\psi''_q) - R_\mathrm{a} I_d + X_q^\mathrm{s} I_q \\
  0 &= -V_q^\mathrm{t} + (1 + \omega)\psi''_d - R_\mathrm{a} I_q - X_d^\mathrm{s} I_d \\
  0 &= -I_\mathrm{fd} + \dfrac{1}{1 - K_\mathrm{idw}}\left[S_d E'_q + X_{d1}(I_d + X_{d3}\Delta_d)\right] \\
  0 &= -P_\mathrm{e} + V_r I_r + V_i I_i
\end{aligned}
```

### External Equations

```math
\begin{aligned}
  \Delta I_r^\mathrm{bus} &+= I_r \\
  \Delta I_i^\mathrm{bus} &+= I_i
\end{aligned}
```

## Initialization

### Initial Values

Symbol          | Units  | JSON         | Description                                                    | Default
----------------|--------|--------------|----------------------------------------------------------------|--------
$I_r$           | [p.u.] | `ir`         | Initial real terminal current into the bus on system base      |
$I_i$           | [p.u.] | `ii`         | Initial imaginary terminal current into the bus on system base |
                | -      | `in_service` | Initial service status                                         | `true`
$\omega$        | [p.u.] | `speed`      | Machine speed deviation                                        |
$I_\mathrm{fd}$ | [p.u.] | `ifd`        | Machine field current                                          |
$P_\mathrm{e}$  | [p.u.] | `pelec`      | Electrical power output                                        |
$P_\mathrm{m}$  | [p.u.] | `pmech`      | Mechanical power input                                         | 0.0
$E_\mathrm{fd}$ | [p.u.] | `efd`        | Field-voltage input                                            | 0.0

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
  I^\mathrm{m} &\leftarrow k_\mathrm{base}(I_r + \mathrm{j}I_i) \\
  \psi_\mathrm{ag} &\leftarrow \left|V_r + \mathrm{j}V_i + (R_\mathrm{a} + \mathrm{j}X_\ell)I^\mathrm{m}\right| \\
  k_\mathrm{sat} &\leftarrow S_E\,\psi_\mathrm{ag}^{n_\mathrm{sat}} + \left(S_B + \dfrac{S_C}{\psi_\mathrm{ag}}\right)\text{qramp}(\psi_\mathrm{ag} - S_A) \\
  S_d &\leftarrow 1 + k_\mathrm{sat} \\
  \delta &\leftarrow \arg\left(V_r + \mathrm{j}V_i + \left[R_\mathrm{a} + \mathrm{j}X_\ell + \mathrm{j}\dfrac{X_q - X_\ell}{S_d}\right]I^\mathrm{m}\right) \\
  I_d &\leftarrow k_\mathrm{base}(I_r\sin\delta - I_i\cos\delta) \\
  I_q &\leftarrow k_\mathrm{base}(I_r\cos\delta + I_i\sin\delta) \\
  V_q^\mathrm{t} &\leftarrow V_r\cos\delta + V_i\sin\delta \\
  X_d^\mathrm{s} &\leftarrow X_\ell + \dfrac{\bar{X}''_d - X_\ell}{S_d} \\
  \psi''_d &\leftarrow V_q^\mathrm{t} + R_\mathrm{a}I_q + X_d^\mathrm{s}I_d \\
  E'_d &\leftarrow \dfrac{X_{q1}}{S_d}I_q \\
  \psi'_q &\leftarrow E'_d + \dfrac{X_{q2}}{S_d}I_q \\
  \psi''_q &\leftarrow -X_{q5}E'_d - X_{q4}\psi'_q \\
  X_q^\mathrm{s} &\leftarrow X_\ell + \dfrac{\bar{X}''_q - X_\ell}{S_d} \\
  T_\mathrm{e} &\leftarrow (\psi''_d - X_d^\mathrm{s}I_d)I_q - (\psi''_q - X_q^\mathrm{s}I_q)I_d \\
  \psi'_d &\leftarrow \psi''_d - \dfrac{\bar{X}''_d - X_\ell}{S_d}I_d \\
  E'_q &\leftarrow \psi'_d + \dfrac{X_{d2}}{S_d}I_d
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|-----------------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | $P_\mathrm{e}$ (system base)
`q`     | [p.u.] | Reactive power into the bus           | System base
`delta` | [rad]  | Rotor angle                           | $\delta$
`omega` | [p.u.] | Speed deviation                       | $\omega$
`ifd`   | [p.u.] | Field current                         | $I_\mathrm{fd}$
