# GENTPJ

GENTPJ is a sixth-order synchronous machine model in which saturation scales
the inductances and depends on the stator current. It equals GENTPF when
$K_\mathrm{is} = 0$.

## Notes

- Fig. 1 shows GENTPF; GENTPJ adds the stator-current term to the saturation
  flux.
- A salient-pole machine uses $X'_q = X_q$.
- The voltage-compensation parameters `RComp` and `XComp` do not apply because
  exciters read the terminal bus voltage.

## Block Diagram

![GENTPJ machine block diagram](../../../../../docs/Figures/PhasorDynamics/GENTPJ/diagram.png)

Figure 1: GENTPJ machine model. Figure courtesy of the
[PowerWorld GENTPJ model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Machine%20Model%20GENTPJ.htm).

## Model Parameters

Symbol            | Units  | JSON    | Description                                              | Typical Value | Note
------------------|--------|---------|----------------------------------------------------------|---------------|-----
$H$               | [s]    | `H`     | Rotor inertia constant                                   | 3.0           |
$D$               | [p.u.] | `D`     | Damping coefficient                                      | 0.0           |
$R_\mathrm{a}$    | [p.u.] | `Ra`    | Stator resistance                                        | 0.0           |
$T'_{d0}$         | [s]    | `Tdop`  | Open circuit direct axis transient time constant         | 7.0           |
$T''_{d0}$        | [s]    | `Tdopp` | Open circuit direct axis sub-transient time constant     | 0.04          |
$T'_{q0}$         | [s]    | `Tqop`  | Open circuit quadrature axis transient time constant     | 0.75          |
$T''_{q0}$        | [s]    | `Tqopp` | Open circuit quadrature axis sub-transient time constant | 0.05          |
$X_d$             | [p.u.] | `Xd`    | Direct axis synchronous reactance                        | 2.1           |
$X'_{d}$          | [p.u.] | `Xdp`   | Direct axis transient reactance                          | 0.2           |
$X''_{d}$         | [p.u.] | `Xdpp`  | Direct axis sub-transient reactance                      | 0.18          |
$X_q$             | [p.u.] | `Xq`    | Quadrature axis synchronous reactance                    | 2.0           |
$X'_{q}$          | [p.u.] | `Xqp`   | Quadrature axis transient reactance                      | 0.5           |
$X''_{q}$         | [p.u.] | `Xqpp`  | Quadrature axis sub-transient reactance                  | 0.18          |
$X_{\ell}$        | [p.u.] | `Xl`    | Stator leakage reactance                                 | 0.15          |
$S_{10}$          | [p.u.] | `S10`   | Saturation factor at 1.0 pu flux                         | 0.0           |
$S_{12}$          | [p.u.] | `S12`   | Saturation factor at 1.2 pu flux                         | 0.0           |
$K_\mathrm{is}$   | [p.u.] | `Kis`   | Current multiplier of the saturation flux                | 0.0           |
$S^\mathrm{base}$ | [MVA]  | `mva`   | Machine power base                                       | 100.0         |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T'_{d0}, T''_{d0}, T'_{q0}, T''_{q0}\} \\
  S^\mathrm{base} &> 0 \\
  R_\mathrm{a}, S_{10}, S_{12}, K_\mathrm{is} &\ge 0 \\
  H &> 0 \\
  0 \le X_\ell &\le X''_d, X''_q \\
  X''_d &< X'_d \le X_d \\
  X''_q &< X'_q \le X_q \\
  S_{10} &< S_{12} \text{ unless both are zero}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  X_{d1} &= \dfrac{X_d - X'_d}{X'_d - X''_d} \\
  X_{q1} &= \dfrac{X_q - X'_q}{X'_q - X''_q} \\
  S_A &= \dfrac{1.2\sqrt{S_{10}/S_{12}} - 1}{\sqrt{S_{10}/S_{12}} - 1} \\
  S_B &= \dfrac{S_{12}}{(1.2 - S_A)^2}
\end{aligned}
```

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

Symbol   | Units  | Description                        | Note
---------|--------|------------------------------------|--------------------------
$\delta$ | [rad]  | Rotor angle                        |
$\omega$ | [p.u.] | Speed deviation                    | Published through `speed`
$E'_q$   | [p.u.] | Quadrature axis transient flux     | State 3 in Fig. 1
$E''_q$  | [p.u.] | Quadrature axis sub-transient flux | State 4 in Fig. 1
$E'_d$   | [p.u.] | Direct axis transient flux         | State 5 in Fig. 1
$E''_d$  | [p.u.] | Direct axis sub-transient flux     | State 6 in Fig. 1

#### Algebraic

Symbol           | Units  | Description                           | Note
-----------------|--------|---------------------------------------|------------------------------------------------------------------------------------------------
$k_\mathrm{sat}$ | [p.u.] | Saturation coefficient                |
$T_\mathrm{e}$   | [p.u.] | Electrical torque                     | Machine base
$I_d$            | [p.u.] | Direct axis terminal current          | Machine base
$I_q$            | [p.u.] | Quadrature axis terminal current      | Machine base
$I_r$            | [p.u.] | Terminal current, real component      | System base; published through `ir`
$I_i$            | [p.u.] | Terminal current, imaginary component | System base; published through `ii`
$I_\mathrm{fd}$  | [p.u.] | Field current                         | $L_\mathrm{ad}I_\mathrm{fd}$, equal to $E_\mathrm{fd}$ at steady state; published through `ifd`
$P_\mathrm{e}$   | [p.u.] | Terminal electrical power             | System base; published through `pelec`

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

Functions: [`qramp`](../../../../CommonMath.md#quadratic-ramp).

```math
\begin{aligned}
  V_d^\mathrm{t} &= V_r\sin\delta - V_i\cos\delta \\
  V_q^\mathrm{t} &= V_r\cos\delta + V_i\sin\delta \\
  \psi_\mathrm{ag} &= \sqrt{(V_q^\mathrm{t} + R_\mathrm{a}I_q + X_\ell I_d)^2 + (V_d^\mathrm{t} + R_\mathrm{a}I_d - X_\ell I_q)^2} \\
  S_d &= 1 + k_\mathrm{sat} \\
  S_q &= 1 + \dfrac{X_q}{X_d}k_\mathrm{sat} \\
  X_d^\mathrm{s} &= X_\ell + \dfrac{X''_d - X_\ell}{S_d} \\
  X_q^\mathrm{s} &= X_\ell + \dfrac{X''_q - X_\ell}{S_q}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{\delta} + 2\pi f_\mathrm{base}\,\omega \\
  0 &= -\dot{\omega} + \dfrac{1}{2H}\left(\dfrac{k_\mathrm{base}P_\mathrm{m} - D\omega}{1 + \omega} - T_\mathrm{e}\right) \\
  0 &= -\dot{E}'_q + \dfrac{1}{T'_{d0}}(E_\mathrm{fd} - I_\mathrm{fd}) \\
  0 &= -\dot{E}''_q + \dfrac{1}{T''_{d0}}\left[S_d(E'_q - E''_q) - (X'_d - X''_d)I_d\right] \\
  0 &= -\dot{E}'_d - \dfrac{S_q}{T'_{q0}}\left[(1 + X_{q1})E'_d - X_{q1}E''_d\right] \\
  0 &= -\dot{E}''_d + \dfrac{1}{T''_{q0}}\left[S_q(E'_d - E''_d) + (X'_q - X''_q)I_q\right]
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{sat} + S_B\,\text{qramp}\left(\psi_\mathrm{ag} + K_\mathrm{is}\sqrt{I_d^2 + I_q^2} - S_A\right) \\
  0 &= -T_\mathrm{e} + (E''_q - X_d^\mathrm{s}I_d)I_q + (E''_d + X_q^\mathrm{s}I_q)I_d \\
  0 &= -I_d + k_\mathrm{base}(I_r\sin\delta - I_i\cos\delta) \\
  0 &= -I_q + k_\mathrm{base}(I_r\cos\delta + I_i\sin\delta) \\
  0 &= -V_d^\mathrm{t} + (1 + \omega)E''_d - R_\mathrm{a} I_d + X_q^\mathrm{s} I_q \\
  0 &= -V_q^\mathrm{t} + (1 + \omega)E''_q - R_\mathrm{a} I_q - X_d^\mathrm{s} I_d \\
  0 &= -I_\mathrm{fd} + S_d\left[(1 + X_{d1})E'_q - X_{d1}E''_q\right] \\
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
  k_\mathrm{sat} &\leftarrow S_B\,\text{qramp}\left(\psi_\mathrm{ag} + K_\mathrm{is}|I^\mathrm{m}| - S_A\right) \\
  S_q &\leftarrow 1 + \dfrac{X_q}{X_d}k_\mathrm{sat} \\
  \delta &\leftarrow \arg\left(V_r + \mathrm{j}V_i + \left[R_\mathrm{a} + \mathrm{j}X_\ell + \mathrm{j}\dfrac{X_q - X_\ell}{S_q}\right]I^\mathrm{m}\right) \\
  I_d &\leftarrow k_\mathrm{base}(I_r\sin\delta - I_i\cos\delta) \\
  I_q &\leftarrow k_\mathrm{base}(I_r\cos\delta + I_i\sin\delta) \\
  E''_d &\leftarrow \dfrac{X_q - X''_q}{S_q}I_q \\
  E'_d &\leftarrow \dfrac{X_q - X'_q}{S_q}I_q \\
  V_q^\mathrm{t} &\leftarrow V_r\cos\delta + V_i\sin\delta \\
  S_d &\leftarrow 1 + k_\mathrm{sat} \\
  X_d^\mathrm{s} &\leftarrow X_\ell + \dfrac{X''_d - X_\ell}{S_d} \\
  E''_q &\leftarrow V_q^\mathrm{t} + R_\mathrm{a}I_q + X_d^\mathrm{s}I_d \\
  X_q^\mathrm{s} &\leftarrow X_\ell + \dfrac{X''_q - X_\ell}{S_q} \\
  T_\mathrm{e} &\leftarrow (E''_q - X_d^\mathrm{s}I_d)I_q + (E''_d + X_q^\mathrm{s}I_q)I_d \\
  E'_q &\leftarrow E''_q + \dfrac{X'_d - X''_d}{S_d}I_d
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
