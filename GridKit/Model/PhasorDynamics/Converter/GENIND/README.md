# GENIND

GENIND is a directly connected single- or double-cage induction generator with
rotor flux dynamics, air-gap saturation, and its own swing equation.

## Notes

- The machine equations are those of WT1G.
- The rotor fluxes are states in the network frame, with $E_k =
  \mathrm{j}(\Psi_{drk} + \mathrm{j}\Psi_{qrk})$ and $E_\mathrm{m} =
  \mathrm{j}(\Psi_{md} + \mathrm{j}\Psi_{mq})$ of Fig. 1.
- The swing equation is not in the diagram. The page gives no equation for `D`;
  it is taken as the damping torque of GENROU.
- `Tppo` = 0 or `Lpp` = `Lp` selects a single cage.
- The saturation points 1.0 and 1.2 p.u. of air-gap flux are assumed, as in
  WT1G.
- The state file gives the shunt susceptance `bsh`. $B_\mathrm{sh}$ supplies
  the difference between the initial and machine reactive power.
- Undervoltage tripping (`VT`, `TV`) is not modeled. `Acc`, `ndelt`, and
  `wdelt` tune the iteration and time step of the source program and are not
  parameters here.

## Block Diagram

![GENIND induction generator block diagram](../../../../../docs/Figures/PhasorDynamics/GENIND/diagram.png)

Figure 1: GENIND induction generator model. Figure courtesy of the
[PowerWorld GENIND model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Machine%20Model%20GENIND.htm).

## Model Parameters

Symbol            | Units  | JSON   | Description                       | Typical Value | Note
------------------|--------|--------|-----------------------------------|---------------|------------------------
$S^\mathrm{base}$ | [MVA]  | `mva`  | Component power base              | 100.0         |
$L_s$             | [p.u.] | `Ls`   | Synchronous reactance             | 3.9           |
$L'$              | [p.u.] | `Lp`   | Transient reactance               | 0.18          |
$R_a$             | [p.u.] | `Ra`   | Stator resistance                 | 0.0           |
$T'_o$            | [s]    | `Tpo`  | Transient rotor time constant     | 0.85          |
$H$               | [s]    | `H`    | Inertia constant                  | 3.5           |
$D$               | [p.u.] | `D`    | Damping coefficient               | 0.0           |
$S_{E1}$          | [p.u.] | `SE1`  | Saturation factor at 1.0 pu flux  | 0.03          |
$S_{E2}$          | [p.u.] | `SE2`  | Saturation factor at 1.2 pu flux  | 0.18          |
$L''$             | [p.u.] | `Lpp`  | Sub-transient reactance           | 0.18          |
$L_\ell$          | [p.u.] | `Ll`   | Stator leakage reactance          | 0.1           |
$T''_o$           | [s]    | `Tppo` | Sub-transient rotor time constant | 0.0           | 0 selects a single cage

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  S^\mathrm{base} &> 0 \\
  R_a, D, S_{E1}, S_{E2}, T''_o &\ge 0 \\
  0 < L_\ell < L' &< L_s \\
  L_\ell < L'' &\le L' \quad \text{if } T''_o > 0 \\
  T'_o &> 0 \\
  H &> 0 \\
  S_{E1} &< S_{E2} \text{ unless both are zero}
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  C &= \sqrt{\dfrac{1.2\,S_{E2}}{S_{E1}}} \\
  S_A &= \dfrac{C - 1.2}{C - 1} \\
  S_B &= \dfrac{S_{E1}}{(1 - S_A)^2} \\
  L_m &= L_s - L_\ell \\
  b_1 &= \dfrac{1}{L_{lr1}} = \dfrac{1}{L' - L_\ell} - \dfrac{1}{L_m} \\
  b_2 &= \dfrac{1}{L_{lr2}} = \begin{cases} \dfrac{1}{L'' - L_\ell} - \dfrac{1}{L' - L_\ell} & T''_o > 0 \\
  0 & T''_o = 0 \end{cases} \\
  a_1 &= \dfrac{\omega_0 R_{r1}}{L_{lr1}} = \dfrac{1 + L_m b_1}{T'_o} \\
  a_2 &= \dfrac{\omega_0 R_{r2}}{L_{lr2}} = \dfrac{1 + (L' - L_\ell)b_2}{\max(T''_o, 10^{-3}\ \text{s})} \\
  G &= \dfrac{R_a}{R_a^2 + L_\ell^2} \\
  B &= -\dfrac{L_\ell}{R_a^2 + L_\ell^2}
\end{aligned}
```

$S_{E1} = 0$ places $S_A$ at 1 with $S_B = 30\,S_{E2}$. The second cage flux
has no effect with a single cage, where $b_2 = 0$.

## Model Ports

Name      | Port   | Init  | Description
----------|--------|-------|--------------------------------------
`bus`     | Bus    | Known | Terminal bus voltage
`pmech`   | Input  | Known | Mechanical power
`speed`   | Output | Known | Machine speed deviation
`ir`      | Output | Known | Terminal current, real component
`ii`      | Output | Known | Terminal current, imaginary component
`pbranch` | Output | Known | Active power into the bus
`qbranch` | Output | Known | Reactive power into the bus

## Model Variables

### Internal Variables

#### Differential

Symbol   | Units  | Description                                   | Note
---------|--------|-----------------------------------------------|------------------------------------------------------------
$E_{1r}$ | [p.u.] | First cage flux voltage, real component       | State 1 in Fig. 1; $-\Psi_{qr1}$
$E_{1i}$ | [p.u.] | First cage flux voltage, imaginary component  | State 2 in Fig. 1; $\Psi_{dr1}$
$E_{2r}$ | [p.u.] | Second cage flux voltage, real component      | State 3 in Fig. 1; $-\Psi_{qr2}$
$E_{2i}$ | [p.u.] | Second cage flux voltage, imaginary component | State 4 in Fig. 1; $\Psi_{dr2}$
$\omega$ | [p.u.] | Speed deviation                               | State 5 in Fig. 1 minus 1; -SLIP; published through `speed`

#### Algebraic

Symbol            | Units  | Description                           | Note
------------------|--------|---------------------------------------|-----------------------------------------
$E_{\mathrm{m}r}$ | [p.u.] | Air-gap voltage, real component       | $-\Psi_{mq}$ in Fig. 1
$E_{\mathrm{m}i}$ | [p.u.] | Air-gap voltage, imaginary component  | $\Psi_{md}$ in Fig. 1
$I_r$             | [p.u.] | Terminal current, real component      | System base; published through `ir`
$I_i$             | [p.u.] | Terminal current, imaginary component | System base; published through `ii`
$P^\mathrm{br}$   | [p.u.] | Active power into the bus             | System base; published through `pbranch`
$Q^\mathrm{br}$   | [p.u.] | Reactive power into the bus           | System base; published through `qbranch`

### External Variables

#### Differential

None.

#### Algebraic

Symbol         | Units  | Description                           | Note
---------------|--------|---------------------------------------|---------------------------------
$V_r$          | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$          | [p.u.] | Terminal voltage, imaginary component | Bus input
$P_\mathrm{m}$ | [p.u.] | Mechanical power                      | Signal port `pmech`; system base

## Model Equations

Functions: [`qramp`](../../../../CommonMath.md#quadratic-ramp).

```math
\begin{aligned}
  \omega_0 &= 2\pi f_\mathrm{base} \\
  I_{\mathrm{g},r} &= G(E_{\mathrm{m}r} - V_r) - B(E_{\mathrm{m}i} - V_i) \\
  I_{\mathrm{g},i} &= B(E_{\mathrm{m}r} - V_r) + G(E_{\mathrm{m}i} - V_i) \\
  E_\mathrm{m} &= \sqrt{E_{\mathrm{m}r}^2 + E_{\mathrm{m}i}^2} \\
  K_\mathrm{sat} &= 1 + \dfrac{S_B}{E_\mathrm{m}}\,\text{qramp}(E_\mathrm{m} - S_A) \\
  L''_{m\,\mathrm{sat}} &= \left(\dfrac{K_\mathrm{sat}}{L_m} + b_1 + b_2\right)^{-1} \\
  T_\mathrm{e} &= E_{\mathrm{m}r}I_{\mathrm{g},r} + E_{\mathrm{m}i}I_{\mathrm{g},i}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{E}_{1r} + a_1(E_{\mathrm{m}r} - E_{1r}) - \omega_0\omega E_{1i} \\
  0 &= -\dot{E}_{1i} + a_1(E_{\mathrm{m}i} - E_{1i}) + \omega_0\omega E_{1r} \\
  0 &= -\dot{E}_{2r} + a_2(E_{\mathrm{m}r} - E_{2r}) - \omega_0\omega E_{2i} \\
  0 &= -\dot{E}_{2i} + a_2(E_{\mathrm{m}i} - E_{2i}) + \omega_0\omega E_{2r} \\
  0 &= -\dot{\omega} + \dfrac{1}{2H}\left(\dfrac{k_\mathrm{base}P_\mathrm{m} - D\omega}{1 + \omega} - T_\mathrm{e}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -E_{\mathrm{m}r} + L''_{m\,\mathrm{sat}}(b_1 E_{1r} + b_2 E_{2r} + I_{\mathrm{g},i}) \\
  0 &= -E_{\mathrm{m}i} + L''_{m\,\mathrm{sat}}(b_1 E_{1i} + b_2 E_{2i} - I_{\mathrm{g},r}) \\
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

### Initial Values

Symbol          | Units  | JSON         | Description                                                    | Default
----------------|--------|--------------|----------------------------------------------------------------|--------
$I_r$           | [p.u.] | `ir`         | Initial real terminal current into the bus on system base      |
$I_i$           | [p.u.] | `ii`         | Initial imaginary terminal current into the bus on system base |
                | -      | `in_service` | Initial service status                                         | `true`
$\omega$        | [p.u.] | `speed`      | Machine speed deviation                                        |
$P^\mathrm{br}$ | [p.u.] | `pbranch`    | Active power into the bus                                      |
$Q^\mathrm{br}$ | [p.u.] | `qbranch`    | Reactive power into the bus                                    |
$P_\mathrm{m}$  | [p.u.] | `pmech`      | Mechanical power                                               | 0.0
$B_\mathrm{sh}$ | [p.u.] | `bsh`        | Shunt susceptance on component base                            |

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
  E_{\mathrm{m}i} &\leftarrow V_i + R_aI_{\mathrm{g},i} + L_\ell I_{\mathrm{g},r} \\
  E_{\mathrm{m}r} &\leftarrow V_r + R_aI_{\mathrm{g},r} - L_\ell I_{\mathrm{g},i} \\
  \omega_0 &\leftarrow 2\pi f_\mathrm{base} \\
  w &\leftarrow \omega_0\omega \\
  E_{kr} + \mathrm{j}E_{ki} &\leftarrow \dfrac{a_k}{a_k - \mathrm{j}w}(E_{\mathrm{m}r} + \mathrm{j}E_{\mathrm{m}i}) \quad k \in \{1, 2\}
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|------------------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | $P^\mathrm{br}$ (system base)
`q`     | [p.u.] | Reactive power into the bus           | $Q^\mathrm{br}$ (system base)
`speed` | [p.u.] | Speed deviation                       | $\omega$
