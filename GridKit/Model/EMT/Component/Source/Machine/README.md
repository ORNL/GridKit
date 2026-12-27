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
$F$ | [p.u.] | `F` | Friction torque factor | Nonnegative, defaults to $0$
$R_s$ | [p.u.] | `Rs` | Stator winding resistance | Nonnegative, defaults to $0$
$L_l$ | [p.u.] | `Ll` | Stator leakage inductance | Required, positive
$L_\mathrm{md}$ | [p.u.] | `Lmd` | Unsaturated d-axis magnetizing inductance | Required, positive
$L_\mathrm{mq}$ | [p.u.] | `Lmq` | Unsaturated q-axis magnetizing inductance | Required, positive
$L_0$ | [p.u.] | `L0` | Zero-sequence inductance | Positive, defaults to $L_l$
$R_\mathrm{fd}$ | [p.u.] | `Rfd` | Field winding resistance | Required, positive
$L_\mathrm{lfd}$ | [p.u.] | `Llfd` | Field leakage inductance | Required, positive
$R_\mathrm{1d}$ | [p.u.] | `R1d` | d-axis damper resistance | Required, positive
$L_\mathrm{l1d}$ | [p.u.] | `Ll1d` | d-axis damper leakage inductance | Required, positive
$R_\mathrm{1q}$ | [p.u.] | `R1q` | q-axis damper 1 resistance | Required, positive
$L_\mathrm{l1q}$ | [p.u.] | `Ll1q` | q-axis damper 1 leakage inductance | Required, positive
$R_\mathrm{2q}$ | [p.u.] | `R2q` | q-axis damper 2 resistance | Required, positive
$L_\mathrm{l2q}$ | [p.u.] | `Ll2q` | q-axis damper 2 leakage inductance | Required, positive
$S(1.0)$ | [p.u.] | `S10` | Saturation factor at $1.0$ per-unit flux | Nonnegative, defaults to $0$
$S(1.2)$ | [p.u.] | `S12` | Saturation factor at $1.2$ per-unit flux | At least $1.44\ S(1.0)$, defaults to $0$
$R_\mathrm{fe}$ | [p.u.] | `Rfe` | Iron-loss resistance | Nonnegative, defaults to $0$ for no iron loss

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
S(1.2) &\ge 1.44\,S(1.0) \ge 0 \\
R_\mathrm{fe} &\ge 0
\end{aligned}
```

### Model Derived Parameters

With the system power base $S^\mathrm{sys}$ [VA],

```math
\begin{aligned}
\omega_\mathrm{b} &= 2\pi f_\mathrm{b} \\
V_\mathrm{pk} &= \sqrt{2/3}\,V_\mathrm{b} \\
I_\mathrm{pk} &= \dfrac{2 S_\mathrm{b}}{3 V_\mathrm{pk}} \\
k_\mathrm{fd} &= \dfrac{R_\mathrm{fd}}{L_\mathrm{md}} \\
k_\mathrm{m} &= \dfrac{S^\mathrm{sys}}{S_\mathrm{b}}
\end{aligned}
```

The saturation coefficients $S_A$ and $S_B$ follow from $S(1.0)$ and $S(1.2)$:
with $s = \sqrt{S(1.0)/S(1.2)}$,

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
$\mathbf{v}$, $\mathbf{i}$ | `bus` | Bus | [V], [A] | Reads the bus voltage and injects the machine current, phases a, b and c | $\mathbf{v}, \mathbf{i} \in \mathbb{R}^3$
$P_\mathrm{m}$ | `pmech` | Input | [p.u.] | Mechanical power on the system base | Optional connection
$E_\mathrm{fd}$ | `efd` | Input | [p.u.] | Field voltage on the exciter base | Optional connection
$\omega$ | `speed` | Output | [p.u.] | Machine speed deviation | Optional connection
$I_\mathrm{fd}$ | `ifd` | Output | [p.u.] | Field current on the exciter base | Optional connection
$\mathbf{i}$ | `i` | Output | [A] | Current injection into the bus | Optional connection, $\mathbf{i} \in \mathbb{R}^3$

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
$\omega$ | [p.u.] | Machine speed deviation |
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
$I_\mathrm{fd}$ | [p.u.] | Field current on the exciter base |
$i_n$ | [A] | Current injection into the bus |

### External Variables

#### Differential

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$v_n$ | [V] | Bus phase voltage | A residual uses $\mathrm{d}v_n/\mathrm{d}t$

#### Algebraic

Symbol | Units | Description | Note
------ | ----- | ----------- | ----
$v_n$ | [V] | Bus phase voltage | No residual uses $\mathrm{d}v_n/\mathrm{d}t$
$P_\mathrm{m}$ | [p.u.] | Mechanical power on the system base | Signal input
$E_\mathrm{fd}$ | [p.u.] | Field voltage on the exciter base | Signal input

## Model Equations

The Park transformation $\mathbf{P}(\theta)$ uses the phase offsets
$\gamma_a = 0$, $\gamma_b = -2\pi/3$, and $\gamma_c = +2\pi/3$.
For a phase quantity $\mathbf{x}$, it gives

```math
x_d = \dfrac{2}{3}\sum_n x_n \cos(\theta + \gamma_n),
\qquad
x_q = -\dfrac{2}{3}\sum_n x_n \sin(\theta + \gamma_n),
\qquad
x_0 = \dfrac{1}{3}\sum_n x_n,
\quad n \in \{a, b, c\}.
```

The per-unit terminal voltage $\mathbf{v} / V_\mathrm{pk}$ has the projections
$v_d$, $v_q$ and $v_0$. The rotor speed is $\omega_r = 1 + \omega$, and the
field voltage enters on the reciprocal base as
$e_\mathrm{fd} = k_\mathrm{fd} E_\mathrm{fd}$. The currents follow from the
flux linkages:

```math
\begin{aligned}
i_d &= \dfrac{1}{L_l}(\psi_\mathrm{ad}-\psi_d) &
i_q &= \dfrac{1}{L_l}(\psi_\mathrm{aq}-\psi_q) &
i_0 &= -\dfrac{1}{L_0}\psi_0 \\
i_\mathrm{fd} &= \dfrac{1}{L_\mathrm{lfd}}(\psi_\mathrm{fd}-\psi_\mathrm{ad}) &
i_\mathrm{1d} &= \dfrac{1}{L_\mathrm{l1d}}(\psi_\mathrm{1d}-\psi_\mathrm{ad}) \\
i_\mathrm{1q} &= \dfrac{1}{L_\mathrm{l1q}}(\psi_\mathrm{1q}-\psi_\mathrm{aq}) &
i_\mathrm{2q} &= \dfrac{1}{L_\mathrm{l2q}}(\psi_\mathrm{2q}-\psi_\mathrm{aq})
\end{aligned}
```

The electrical torque, the stator phase currents and the saturation factor of
each axis $u \in \{d, q\}$, with the
[quadratic ramp](../../../../../CommonMath.md#quadratic-ramp) $q$, are

```math
\begin{aligned}
T_\mathrm{e} &= \psi_d\,i_q - \psi_q\,i_d \\
i_{s,n} &= i_d \cos(\theta + \gamma_n) - i_q \sin(\theta + \gamma_n) + i_0 \\
K_{\mathrm{s}u} &= \dfrac{1}{1 + S_B\left(q(\psi_{\mathrm{a}u} - S_A) + q(-\psi_{\mathrm{a}u} - S_A)\right)}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
0 &= -\dfrac{\mathrm{d}\theta}{\mathrm{d}t} + \omega_\mathrm{b}\,\omega_r \\
0 &= -2H\dfrac{\mathrm{d}\omega}{\mathrm{d}t}
     + \dfrac{k_\mathrm{m} P_\mathrm{m}}{\omega_r} - T_\mathrm{e} - F\,\omega_r \\
0 &= -\dfrac{1}{\omega_\mathrm{b}}\dfrac{\mathrm{d}\psi_d}{\mathrm{d}t}
     + \omega_r\,\psi_q + R_s\,i_d + v_d \\
0 &= -\dfrac{1}{\omega_\mathrm{b}}\dfrac{\mathrm{d}\psi_q}{\mathrm{d}t}
     - \omega_r\,\psi_d + R_s\,i_q + v_q \\
0 &= -\dfrac{1}{\omega_\mathrm{b}}\dfrac{\mathrm{d}\psi_0}{\mathrm{d}t}
     + R_s\,i_0 + v_0 \\
0 &= -\dfrac{1}{\omega_\mathrm{b}}\dfrac{\mathrm{d}\psi_\mathrm{fd}}{\mathrm{d}t}
     + e_\mathrm{fd} - R_\mathrm{fd}\,i_\mathrm{fd} \\
0 &= -\dfrac{1}{\omega_\mathrm{b}}\dfrac{\mathrm{d}\psi_\mathrm{1d}}{\mathrm{d}t}
     - R_\mathrm{1d}\,i_\mathrm{1d} \\
0 &= -\dfrac{1}{\omega_\mathrm{b}}\dfrac{\mathrm{d}\psi_\mathrm{1q}}{\mathrm{d}t}
     - R_\mathrm{1q}\,i_\mathrm{1q} \\
0 &= -\dfrac{1}{\omega_\mathrm{b}}\dfrac{\mathrm{d}\psi_\mathrm{2q}}{\mathrm{d}t}
     - R_\mathrm{2q}\,i_\mathrm{2q}
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
0 &= -\psi_\mathrm{ad} + K_\mathrm{sd} L_\mathrm{md}\,(i_\mathrm{fd} + i_\mathrm{1d} - i_d) \\
0 &= -\psi_\mathrm{aq} + K_\mathrm{sq} L_\mathrm{mq}\,(i_\mathrm{1q} + i_\mathrm{2q} - i_q) \\
0 &= -I_\mathrm{fd} + L_\mathrm{md}\,i_\mathrm{fd} \\
0 &= -i_n + I_\mathrm{pk}\,i_{s,n} - G_\mathrm{fe}\,v_n
\end{aligned}
```

### External Equations

The machine is device $d$ of the
[bus current balance](../../../Bus/README.md#model-equations):

```math
\mathbf{i}_d \leftarrow \mathbf{i}
```

## Initialization

### Initial Values

Symbol | Units | JSON | Description | Default
------ | ----- | ---- | ----------- | -------
$P_\mathrm{m}$ | [p.u.] | `pmech` | Mechanical power on the system base | Required
$E_\mathrm{fd}$ | [p.u.] | `efd` | Field voltage on the exciter base | Required
$\omega$ | [p.u.] | `speed` | Speed deviation | Required
$I_\mathrm{fd}$ | [p.u.] | `ifd` | Field current on the exciter base | Required
$\mathbf{i}$ | [A] | `i` | Phase current injections in terminal order | Required
$\theta$ | [rad] | `theta` | Electrical rotor angle | Required

### Initialization Validation

The rotor speed $1+\omega$ must be positive. The bus voltage and `i` are
balanced phasors at the rotor speed, so the flux linkages are constant and the dampers have no
current. With the projections $i_d$ and $i_q$ of the stator currents
$\dfrac{1}{I_\mathrm{pk}}(\mathbf{i} + G_\mathrm{fe}\mathbf{v})$,

```math
\begin{aligned}
\psi_d &\leftarrow \dfrac{1}{\omega_r}(v_q + R_s\,i_q) \\
\psi_q &\leftarrow -\dfrac{1}{\omega_r}(v_d + R_s\,i_d) \\
\psi_0 &\leftarrow 0 \\
\psi_\mathrm{ad}, \psi_\mathrm{1d} &\leftarrow \psi_d + L_l\,i_d \\
\psi_\mathrm{aq}, \psi_\mathrm{1q}, \psi_\mathrm{2q} &\leftarrow \psi_q + L_l\,i_q \\
\psi_\mathrm{fd} &\leftarrow \psi_\mathrm{ad} + \dfrac{L_\mathrm{lfd}}{L_\mathrm{md}} I_\mathrm{fd}
\end{aligned}
```

## Monitors

The stator and damper currents and the electrical torque are on the system
base, as $\dfrac{1}{k_\mathrm{m}} i_d$. The currents $i_d$, $i_q$ and $i_0$ are positive
out of the machine.

Monitor | Units | Description | Note
------- | ----- | ----------- | ----
`theta` | [rad] | Electrical rotor angle |
`omega` | [p.u.] | Machine speed deviation | Output `speed`
`speed` | [p.u.] | Per-unit machine speed | $1 + \omega$
`psid` | [p.u.] | d-axis stator flux linkage |
`psiq` | [p.u.] | q-axis stator flux linkage |
`psi0` | [p.u.] | Zero-sequence stator flux linkage |
`psifd` | [p.u.] | Field flux linkage |
`psi1d` | [p.u.] | d-axis damper flux linkage |
`psi1q` | [p.u.] | q-axis damper 1 flux linkage |
`psi2q` | [p.u.] | q-axis damper 2 flux linkage |
`psiad` | [p.u.] | d-axis air-gap flux linkage |
`psiaq` | [p.u.] | q-axis air-gap flux linkage |
`id` | [p.u.] | d-axis stator current |
`iq` | [p.u.] | q-axis stator current |
`i0` | [p.u.] | Zero-sequence stator current |
`ifd` | [p.u.] | Field current on the exciter base | Output
`i1d` | [p.u.] | d-axis damper current |
`i1q` | [p.u.] | q-axis damper 1 current |
`i2q` | [p.u.] | q-axis damper 2 current |
`te` | [p.u.] | Electrical torque |
`i` | [A] | Current injection into the bus | Output, $\mathbf{i} \in \mathbb{R}^3$
