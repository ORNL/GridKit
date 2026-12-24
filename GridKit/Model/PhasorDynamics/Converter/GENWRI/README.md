# GENWRI

GENWRI is a wound-rotor induction generator with rotor flux dynamics,
saturation, a variable external rotor resistance, and its own swing equation.

## Notes

- The rotor speed is a deviation, 0 at synchronous speed, and positive when
  generating.
- The external rotor resistance `rext` is supplied by EXWTG1 or WT2E.
- `D` is not used by the model and is not a parameter here.
- The rotor reactance $X_\mathrm{r}$ takes $(L_s - L_\ell)^2$; Fig. 1 omits the
  square, which contradicts $T'_0 = X_\mathrm{r}/(\omega_0 R)$.
- `spdrot` sets the initial speed. The initial external resistance follows from
  it and from the terminal power.
- The shunt susceptance $B_\mathrm{sh}$ supplies the difference between the
  initial and machine reactive power.
- `Acc` tunes an iteration of the source program and is not a parameter here.

## Block Diagram

![GENWRI induction generator block diagram](../../../../../docs/Figures/PhasorDynamics/GENWRI/diagram.png)

Figure 1: GENWRI induction generator model. Figure courtesy of the
[PowerWorld GENWRI model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Machine%20Model%20GENWRI.htm).

## Model Parameters

Symbol                | Units  | JSON     | Description                      | Typical Value | Note
----------------------|--------|----------|----------------------------------|---------------|----------------------------
$S^\mathrm{base}$     | [MVA]  | `mva`    | Component power base             | 100.0         |
$L_s$                 | [p.u.] | `Ls`     | Synchronous reactance            | 3.9           |
$L'$                  | [p.u.] | `Lp`     | Transient reactance              | 0.18          |
$L_\ell$              | [p.u.] | `Ll`     | Stator leakage reactance         | 0.1           |
$R_a$                 | [p.u.] | `Ra`     | Stator resistance                | 0.0           |
$T'_\mathrm{po}$      | [s]    | `Tpo`    | Transient rotor time constant    | 1.5           | Without external resistance
$H$                   | [s]    | `H`      | Inertia constant                 | 4.0           |
$S_1$                 | [p.u.] | `S1`     | Saturation factor at 1.0 pu flux | 0.03          |
$S_{12}$              | [p.u.] | `S12`    | Saturation factor at 1.2 pu flux | 0.18          |
$\omega_\mathrm{rot}$ | [p.u.] | `spdrot` | Initial electrical rotor speed   | 1.02          | Absolute

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  S^\mathrm{base} &> 0 \\
  L_\ell, R_a, S_1, S_{12} &\ge 0 \\
  L_\ell < L' &< L_s \\
  T'_\mathrm{po} &> 0 \\
  H &> 0 \\
  S_1 &< S_{12} \text{ unless both are zero} \\
  \omega_\mathrm{rot} &> 1
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  C &= \sqrt{\dfrac{1.2\,S_{12}}{S_1}} \\
  S_A &= \dfrac{C - 1.2}{C - 1} \\
  S_B &= \dfrac{S_1}{(1 - S_A)^2} \\
  \Delta L &= L_s - L' \\
  X_\mathrm{r} &= \dfrac{(L_s - L_\ell)^2}{\Delta L} \\
  G &= \dfrac{R_a}{R_a^2 + (L')^2} \\
  B &= -\dfrac{L'}{R_a^2 + (L')^2}
\end{aligned}
```

$S_1 = 0$ places $S_A$ at 1 with $S_B = 30\,S_{12}$.

## Model Ports

Name      | Port   | Init    | Description
----------|--------|---------|--------------------------------------
`bus`     | Bus    | Known   | Terminal bus voltage
`pmech`   | Input  | Unknown | Mechanical power
`rext`    | Input  | Unknown | External rotor resistance
`speed`   | Output | Known   | Rotor speed deviation
`ir`      | Output | Known   | Terminal current, real component
`ii`      | Output | Known   | Terminal current, imaginary component
`pbranch` | Output | Known   | Active power into the bus
`qbranch` | Output | Known   | Reactive power into the bus

## Model Variables

### Internal Variables

#### Differential

Symbol   | Units  | Description                            | Note
---------|--------|----------------------------------------|-----------------------------------------------------
$E'_r$   | [p.u.] | Transient voltage, real component      | State 1 in Fig. 1
$E'_i$   | [p.u.] | Transient voltage, imaginary component | State 2 in Fig. 1
$\omega$ | [p.u.] | Rotor speed deviation                  | State 3 in Fig. 1 minus 1; published through `speed`

#### Algebraic

Symbol          | Units  | Description                           | Note
----------------|--------|---------------------------------------|-----------------------------------------
$I_r$           | [p.u.] | Terminal current, real component      | System base; published through `ir`
$I_i$           | [p.u.] | Terminal current, imaginary component | System base; published through `ii`
$P^\mathrm{br}$ | [p.u.] | Active power into the bus             | System base; published through `pbranch`
$Q^\mathrm{br}$ | [p.u.] | Reactive power into the bus           | System base; published through `qbranch`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                           | Note
-----------------|--------|---------------------------------------|--------------------------------------------------------
$V_r$            | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$            | [p.u.] | Terminal voltage, imaginary component | Bus input
$P_\mathrm{m}$   | [p.u.] | Mechanical power                      | Signal port `pmech`; system base
$R_\mathrm{ext}$ | [p.u.] | External rotor resistance             | Signal port `rext`; component base; $R_{2ex}$ in Fig. 1

## Model Equations

Functions: [`qramp`](../../../../CommonMath.md#quadratic-ramp).

```math
\begin{aligned}
  \omega_0 &= 2\pi f_\mathrm{base} \\
  I_{\mathrm{g},r} &= G(E'_r - V_r) - B(E'_i - V_i) \\
  I_{\mathrm{g},i} &= B(E'_r - V_r) + G(E'_i - V_i) \\
  E' &= \sqrt{(E'_r)^2 + (E'_i)^2} \\
  k_\mathrm{sat} &= 1 + \dfrac{S_B}{E'}\,\text{qramp}(E' - S_A) \\
  \dfrac{1}{T'_0} &= \dfrac{1}{T'_\mathrm{po}} + \dfrac{\omega_0}{X_\mathrm{r}}R_\mathrm{ext}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{E}'_r - \dfrac{1}{T'_0}(k_\mathrm{sat}E'_r - \Delta L I_{\mathrm{g},i}) - \omega_0\omega E'_i \\
  0 &= -\dot{E}'_i - \dfrac{1}{T'_0}(k_\mathrm{sat}E'_i + \Delta L I_{\mathrm{g},r}) + \omega_0\omega E'_r \\
  0 &= -\dot{\omega} + \dfrac{k_\mathrm{base}}{2H(1 + \omega)}(P_\mathrm{m} - P^\mathrm{br})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{base} I_r + I_{\mathrm{g},r} + B_\mathrm{sh}V_i \\
  0 &= -k_\mathrm{base} I_i + I_{\mathrm{g},i} - B_\mathrm{sh}V_r \\
  0 &= -P^\mathrm{br} + V_r I_r + V_i I_i \\
  0 &= -Q^\mathrm{br} + V_i I_r - V_r I_i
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

### Input Initialization

```math
\begin{aligned}
  V_r, V_i &\leftarrow \text{terminal bus voltage} \\
  I_r, I_i &\leftarrow \text{terminal current of the state file}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  P^\mathrm{br} &\leftarrow V_r I_r + V_i I_i \\
  Q^\mathrm{br} &\leftarrow V_i I_r - V_r I_i \\
  P &\leftarrow k_\mathrm{base}P^\mathrm{br} \\
  \omega &\leftarrow \omega_\mathrm{rot} - 1 \\
  E' &\leftarrow \text{largest root of } \left\lvert D\right\rvert E' = E_C \\
  D &\leftarrow 1 + \dfrac{1}{\Delta L}(L'k_\mathrm{sat} - R_a\theta) - \dfrac{\mathrm{j}}{\Delta L}(L'\theta + R_a k_\mathrm{sat}) \\
  \theta &\leftarrow \text{smaller root of } \theta - \dfrac{R_a}{\Delta L}(\theta^2 + k_\mathrm{sat}^2) = \dfrac{\Delta L P}{(E')^2} \\
  E'_r &\leftarrow \text{Re}\,\dfrac{V_r + \mathrm{j}V_i}{D} \\
  E'_i &\leftarrow \text{Im}\,\dfrac{V_r + \mathrm{j}V_i}{D} \\
  B_\mathrm{sh} &\leftarrow \dfrac{1}{E_C^2}\left[k_\mathrm{base}Q^\mathrm{br} - (V_i I_{\mathrm{g},r} - V_r I_{\mathrm{g},i})\right] \\
  R_\mathrm{ext} &\leftarrow X_\mathrm{r}\left(\dfrac{\omega}{\theta} - \dfrac{1}{\omega_0 T'_\mathrm{po}}\right)
\end{aligned}
```

The initial rotor time constant is $T'_0 = \theta/(\omega_0\omega)$.

Initialization rejects $P \le 0$, $P$ above the pull-out power, and
$R_\mathrm{ext} < 0$, which means that `spdrot` is below the speed of the
short-circuited rotor.

### Output Initialization

```math
\begin{aligned}
  P_\mathrm{m} &\leftarrow P^\mathrm{br} \\
  R_\mathrm{ext} &\leftarrow R_\mathrm{ext}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|------------------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | $P^\mathrm{br}$ (system base)
`q`     | [p.u.] | Reactive power into the bus           | $Q^\mathrm{br}$ (system base)
`speed` | [p.u.] | Rotor speed deviation                 | $\omega$
