# Machine Model

`Machine` represents a three-phase round-rotor synchronous machine
in instantaneous phase coordinates with fundamental per-unit winding
parameters. The rotor carries the field winding $\mathrm{fd}$, one d-axis
damper $\mathrm{1d}$, and two q-axis dampers $\mathrm{1q}$ and $\mathrm{2q}$.
Current $\mathbf{i}$ is injected from the machine into the EMT bus.

Winding equations use the rotor $dq0$ frame. Terminal voltages are transformed
directly. The inverse Park transform gives the stator phase currents.

> [!NOTE]
> Internal machine quantities use the rated machine per-unit bases.
> Saturation applies a factor to the magnetizing inductance of each axis
> from the air-gap flux linkage of that axis. Differential leakage between
> same-axis rotor windings is neglected. The winding equations follow the
> MathWorks Synchronous Machine block with round rotor and fundamental
> parameters. Saturation by axis and the iron-loss resistance follow the
> PSCAD synchronous machine.

## Block Diagram

![Machine model block diagram](../../../../../../docs/Figures/EMT/Machine/diagram.png)

Figure 1: Machine model

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$S_\mathrm{b}$ | [VA] | `S` | Rated three-phase apparent power | Required, positive
$V_\mathrm{b}$ | [V] | `V` | Rated line-to-line RMS voltage | Required, positive
$f_\mathrm{b}$ | [Hz] | `f` | Rated electrical frequency | Required, positive
$H$ | [s] | `H` | Inertia constant | Required, positive
$F$ | [p.u.] | `F` | Friction torque factor | Nonnegative
$R_s$ | [p.u.] | `Rs` | Stator winding resistance | Nonnegative
$L_l$ | [p.u.] | `Ll` | Stator leakage inductance | Positive
$L_\mathrm{md}$ | [p.u.] | `Lmd` | Unsaturated d-axis magnetizing inductance | Positive
$L_\mathrm{mq}$ | [p.u.] | `Lmq` | Unsaturated q-axis magnetizing inductance | Positive
$L_0$ | [p.u.] | `L0` | Zero-sequence inductance | Positive, defaults to $L_l$
$R_\mathrm{fd}$ | [p.u.] | `Rfd` | Field winding resistance | Positive
$L_\mathrm{lfd}$ | [p.u.] | `Llfd` | Field leakage inductance | Positive
$R_\mathrm{1d}$ | [p.u.] | `R1d` | d-axis damper resistance | Positive
$L_\mathrm{l1d}$ | [p.u.] | `Ll1d` | d-axis damper leakage inductance | Positive
$R_\mathrm{1q}$ | [p.u.] | `R1q` | q-axis damper 1 resistance | Positive
$L_\mathrm{l1q}$ | [p.u.] | `Ll1q` | q-axis damper 1 leakage inductance | Positive
$R_\mathrm{2q}$ | [p.u.] | `R2q` | q-axis damper 2 resistance | Positive
$L_\mathrm{l2q}$ | [p.u.] | `Ll2q` | q-axis damper 2 leakage inductance | Positive
$S(1.0)$ | [p.u.] | `S10` | Saturation factor at $1.0$ per-unit flux | Nonnegative
$S(1.2)$ | [p.u.] | `S12` | Saturation factor at $1.2$ per-unit flux | Nonnegative
$R_\mathrm{fe}$ | [p.u.] | `Rfe` | Iron-loss resistance | Nonnegative, zero for none

### Parameter Validation

```math
\begin{aligned}
S_\mathrm{b} &> 0 \\
V_\mathrm{b} &> 0 \\
f_\mathrm{b} &> 0 \\
H &> 0 \\
F &\ge 0 \\
R_s &\ge 0 \\
L_l, L_\mathrm{md}, L_\mathrm{mq}, L_0 &> 0 \\
L_\mathrm{lfd}, L_\mathrm{l1d}, L_\mathrm{l1q}, L_\mathrm{l2q} &> 0 \\
R_\mathrm{fd}, R_\mathrm{1d}, R_\mathrm{1q}, R_\mathrm{2q} &> 0 \\
S(1.0), S(1.2) &\ge 0 \\
R_\mathrm{fe} &\ge 0
\end{aligned}
```

### Model Derived Parameters

The phase count is fixed at $N=3$, with $\mathcal{N}=\{1,2,3\}$. With the
system power base $S^\mathrm{base}$ [VA],

```math
\begin{aligned}
\omega_\mathrm{b} &= 2\pi f_\mathrm{b} \\
V_\mathrm{pk} &= \sqrt{2/3}\,V_\mathrm{b} \\
I_\mathrm{pk} &= \dfrac{\sqrt{2}\,S_\mathrm{b}}{\sqrt{3}\,V_\mathrm{b}} \\
k_\mathrm{fd} &= \dfrac{R_\mathrm{fd}}{L_\mathrm{md}} \\
k_\mathrm{m} &= \dfrac{S^\mathrm{base}}{S_\mathrm{b}}
\end{aligned}
```

The scaled-quadratic saturation coefficients $S_A$ and $S_B$ follow from
$S(1.0)$ and $S(1.2)$: with $s = \sqrt{S(1.0)/S(1.2)}$,

```math
S_A = \min\left(\dfrac{1.2 s + 1}{s + 1},\;
                \dfrac{1.2 s - 1}{s - 1}\right),
\qquad
S_B = \dfrac{S(1.2)}{(S_A - 1.2)^2},
```

and both are zero when $S(1.2) = 0$. The iron-loss conductance of a phase is

```math
G_\mathrm{fe} = \dfrac{S_\mathrm{b}}{R_\mathrm{fe}\,V_\mathrm{b}^2},
```

and is zero when $R_\mathrm{fe} = 0$.

## Model Ports

Symbol | Port | Type | Units | Description | Note
------ | ---- | ---- | ----- | ----------- | ----
$\mathbf{v}$, $\mathbf{i}$ | `bus` | Bus | [V], [A] | Reads the bus voltage and injects the machine current | $\mathbf{v}, \mathbf{i} \in \mathbb{R}^N$
$E_\mathrm{fd}$ | `efd` | Input | [p.u.] | Field voltage on the exciter base | Scalar
$P_m$ | `pm` | Input | [p.u.] | Mechanical power on the system base | Scalar
$i_d$ | `id` | Output | [p.u.] | d-axis stator current | Positive out of the machine
$i_q$ | `iq` | Output | [p.u.] | q-axis stator current | Positive out of the machine
$i_0$ | `i0` | Output | [p.u.] | Zero-sequence stator current |
$L_\mathrm{md}\,i_\mathrm{fd}$ | `ifd` | Output | [p.u.] | Field current on the exciter base |
$i_\mathrm{1d}$ | `i1d` | Output | [p.u.] | d-axis damper current |
$i_\mathrm{1q}$ | `i1q` | Output | [p.u.] | q-axis damper 1 current |
$i_\mathrm{2q}$ | `i2q` | Output | [p.u.] | q-axis damper 2 current |
$T_e$ | `te` | Output | [p.u.] | Electrical torque |
$\mathbf{i}$ | `i` | Output | [A] | Currents into the bus | $\mathbf{i} \in \mathbb{R}^N$

## Submodels

None.

### Submodel Validation

None.

### Submodel Wiring

None.

## Model Variables

### Internal Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$\theta$ | [rad] | Electrical rotor angle | d-axis relative to the phase-a magnetic axis
$\omega_r$ | [p.u.] | Rotor speed |
$\psi_d$ | [p.u.] | d-axis stator flux linkage |
$\psi_q$ | [p.u.] | q-axis stator flux linkage |
$\psi_0$ | [p.u.] | Zero-sequence stator flux linkage |
$\psi_\mathrm{fd}$ | [p.u.] | Field flux linkage |
$\psi_\mathrm{1d}$ | [p.u.] | d-axis damper flux linkage |
$\psi_\mathrm{1q}$ | [p.u.] | q-axis damper 1 flux linkage |
$\psi_\mathrm{2q}$ | [p.u.] | q-axis damper 2 flux linkage |

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$\psi_\mathrm{ad}$ | [p.u.] | d-axis air-gap flux linkage |
$\psi_\mathrm{aq}$ | [p.u.] | q-axis air-gap flux linkage |

### External Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$v_n$ | [V] | Bus phase voltage | A residual uses $\mathrm{d}v_n/\mathrm{d}t$
$E_\mathrm{fd}$ | [p.u.] | Field voltage on the exciter base | A residual uses $\mathrm{d}E_\mathrm{fd}/\mathrm{d}t$
$P_m$ | [p.u.] | Mechanical power on the system base | A residual uses $\mathrm{d}P_m/\mathrm{d}t$

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$v_n$ | [V] | Bus phase voltage | No residual uses $\mathrm{d}v_n/\mathrm{d}t$
$E_\mathrm{fd}$ | [p.u.] | Field voltage on the exciter base | No residual uses $\mathrm{d}E_\mathrm{fd}/\mathrm{d}t$
$P_m$ | [p.u.] | Mechanical power on the system base | No residual uses $\mathrm{d}P_m/\mathrm{d}t$

## Model Equations

The Park transformation uses the phase offsets
$\gamma_a = 0$, $\gamma_b = -2\pi/3$, and $\gamma_c = +2\pi/3$.
For a phase quantity $\mathbf{x}$,

```math
x_d = \dfrac{2}{3}\sum_{n \in \mathcal{N}} x_n \cos(\theta + \gamma_n),
\qquad
x_q = -\dfrac{2}{3}\sum_{n \in \mathcal{N}} x_n \sin(\theta + \gamma_n),
\qquad
x_0 = \dfrac{1}{3}\sum_{n \in \mathcal{N}} x_n.
```

The terminal voltage enters in machine per unit as
$\mathbf{v}_\mathrm{pu} = \mathbf{v} / V_\mathrm{pk}$, with $v_d$, $v_q$, and
$v_0$ its Park projections. The field voltage enters on the reciprocal base
as $e_\mathrm{fd} = k_\mathrm{fd} E_\mathrm{fd}$, and the mechanical torque is
$T_m = k_\mathrm{m} P_m / \omega_r$. The saturated magnetizing inductances are

```math
L_\mathrm{ad} = K_\mathrm{sd} L_\mathrm{md},
\qquad
L_\mathrm{aq} = K_\mathrm{sq} L_\mathrm{mq}.
```

The winding quantities follow from the variables. For axis
$u=d$ or $q$, let $j,k$ be its two rotor windings
($\mathrm{fd},\mathrm{1d}$ or $\mathrm{1q},\mathrm{2q}$). Saturation uses the
shared [quadratic ramp](../../../../../CommonMath.md#primitives) and is even
in the air-gap flux linkage of the axis.

```math
\begin{aligned}
K_{\mathrm{s}u}^{-1} &= 1 + S_B\left(\text{qramp}(\psi_{\mathrm{a}u} - S_A)
     + \text{qramp}(-\psi_{\mathrm{a}u} - S_A)\right) \\
i_u &= (\psi_{\mathrm{a}u}-\psi_u)/L_l, \qquad
i_j = (\psi_j-\psi_{\mathrm{a}u})/L_{lj}, \qquad
i_k = (\psi_k-\psi_{\mathrm{a}u})/L_{lk} \\
i_0 &= -\psi_0/L_0 \\
T_e &= \psi_d\,i_q - \psi_q\,i_d \\
i_{s,n} &= i_d \cos(\theta + \gamma_n) - i_q \sin(\theta + \gamma_n) + i_0,
     \quad n \in \mathcal{N}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
0 &= \dfrac{\mathrm{d}\theta}{\mathrm{d}t} - \omega_\mathrm{b}\,\omega_r \\
0 &= 2H\dfrac{\mathrm{d}\omega_r}{\mathrm{d}t}
     - \dfrac{k_\mathrm{m} P_m}{\omega_r} + T_e + F\,\omega_r \\
0 &= \dfrac{1}{\omega_\mathrm{b}}\dfrac{\mathrm{d}\psi_d}{\mathrm{d}t}
     - \omega_r\,\psi_q - R_s\,i_d - v_d \\
0 &= \dfrac{1}{\omega_\mathrm{b}}\dfrac{\mathrm{d}\psi_q}{\mathrm{d}t}
     + \omega_r\,\psi_d - R_s\,i_q - v_q \\
0 &= \dfrac{1}{\omega_\mathrm{b}}\dfrac{\mathrm{d}\psi_0}{\mathrm{d}t}
     - R_s\,i_0 - v_0 \\
0 &= \dfrac{1}{\omega_\mathrm{b}}\dfrac{\mathrm{d}\psi_\mathrm{fd}}{\mathrm{d}t}
     + R_\mathrm{fd}\,i_\mathrm{fd} - e_\mathrm{fd} \\
0 &= \dfrac{1}{\omega_\mathrm{b}}\dfrac{\mathrm{d}\psi_\mathrm{1d}}{\mathrm{d}t}
     + R_\mathrm{1d}\,i_\mathrm{1d} \\
0 &= \dfrac{1}{\omega_\mathrm{b}}\dfrac{\mathrm{d}\psi_\mathrm{1q}}{\mathrm{d}t}
     + R_\mathrm{1q}\,i_\mathrm{1q} \\
0 &= \dfrac{1}{\omega_\mathrm{b}}\dfrac{\mathrm{d}\psi_\mathrm{2q}}{\mathrm{d}t}
     + R_\mathrm{2q}\,i_\mathrm{2q}
\end{aligned}
```

#### Algebraic

For each axis $u$ with rotor windings $j,k$,

```math
0 = \psi_{\mathrm{a}u} -
\frac{\psi_u/L_l + \psi_j/L_{lj} + \psi_k/L_{lk}}
     {1/(K_{\mathrm{s}u} L_{\mathrm{m}u}) + 1/L_l + 1/L_{lj} + 1/L_{lk}}
```

### External Equations

Stator and damper current outputs and electrical torque use the system power
base, scaled by $S_\mathrm{b}/S^\mathrm{base}$ from the winding equations.
Field current $L_\mathrm{md}\,i_\mathrm{fd}$ uses the exciter base.

The machine is a device of the
[bus current balance](../../../Bus/README.md#model-equations):

```math
\mathbf{i} \leftarrow I_\mathrm{pk}\,\mathbf{i}_s - G_\mathrm{fe}\,\mathbf{v}
```

## Initialization

Supply `theta`, `omega`, `pm`, `efd` and all outputs. The stator voltage and currents determine the rotor-frame flux linkages. The field voltage sets the field flux linkage.

## Monitors

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`theta` | [rad] | Electrical rotor angle |
`omega` | [p.u.] | Rotor speed |
`psid` | [p.u.] | d-axis stator flux linkage |
`psiq` | [p.u.] | q-axis stator flux linkage |
`psi0` | [p.u.] | Zero-sequence stator flux linkage |
`psifd` | [p.u.] | Field flux linkage |
`psi1d` | [p.u.] | d-axis damper flux linkage |
`psi1q` | [p.u.] | q-axis damper 1 flux linkage |
`psi2q` | [p.u.] | q-axis damper 2 flux linkage |
`psiad` | [p.u.] | d-axis air-gap flux linkage |
`psiaq` | [p.u.] | q-axis air-gap flux linkage |
`id` | [p.u.] | d-axis stator current | Output, positive out of the machine
`iq` | [p.u.] | q-axis stator current | Output, positive out of the machine
`i0` | [p.u.] | Zero-sequence stator current | Output
`ifd` | [p.u.] | Field current on the exciter base | Output
`i1d` | [p.u.] | d-axis damper current | Output
`i1q` | [p.u.] | q-axis damper 1 current | Output
`i2q` | [p.u.] | q-axis damper 2 current | Output
`te` | [p.u.] | Electrical torque | Output
`i` | [A] | Currents into the bus | Output, $\mathbf{i} \in \mathbb{R}^N$
