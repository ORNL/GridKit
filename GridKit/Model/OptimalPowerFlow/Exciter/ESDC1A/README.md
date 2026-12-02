# ESDC1A

Steady state of the PhasorDynamics
[ESDC1A](../../../PhasorDynamics/Exciter/ESDC1A/README.md) at zero speed
deviation and with no stabilizer or limiter input: the regulator output and
reference that the field voltage of its machine requires.

## Model Parameters

Symbol             | Units     | Data     | Description                                                                  | Typical Value | Note
-------------------|-----------|----------|------------------------------------------------------------------------------|---------------|-------------
$K_A$              | [p.u.]    | `Ka`     | Voltage-regulator gain                                                       | 40            | Default 40
$K_E$              | [p.u.]    | `Ke`     | Exciter field resistance line slope margin; 0 requests automatic calculation | 0.1           | Default 0.1
$V_R^{\min}$       | [p.u.]    | `Vrmin`  | Minimum voltage-regulator output                                             | -1            | Default -1
$V_R^{\max}$       | [p.u.]    | `Vrmax`  | Maximum voltage-regulator output                                             | 1             | Default 1
$E_1$              | [p.u.]    | `E1`     | First saturation voltage point                                               | 2.8           | Default 2.8
$E_2$              | [p.u.]    | `E2`     | Second saturation voltage point                                              | 3.7           | Default 3.7
$S_E(E_1)$         | [p.u.]    | `Se1`    | Saturation coefficient at $E_1$                                              | 0.08          | Default 0.08
$S_E(E_2)$         | [p.u.]    | `Se2`    | Saturation coefficient at $E_2$                                              | 0.33          | Default 0.33
$I_{\mathrm{uel}}$ | [integer] | `UEL`    | Under-excitation limiter input-routing selector                              | 0             | Default 0
$s_{\mathrm{lim}}$ | [boolean] | `exclim` | Exciter field-voltage lower-limit flag                                       | `true`        | Default true

### Parameter Validation

- $K_A > 0$
- $V_R^{\min} \le V_R^{\max}$
- $I_{\mathrm{uel}} \in \{0, 1, 2, 3\}$
- $(S_E(E_1), S_E(E_2)) = (0, 0)$, or $E_1, E_2 > 0$, $S_E(E_1), S_E(E_2) \ge 0$, and $(E_2 - E_1)(S_E(E_2) - S_E(E_1)) > 0$

### Model Derived Parameters

$S_A$ and $S_B$ of ESDC1A.

## Model Ports

Name  | Port   | Description
------|--------|-----------------------------
`bus` | Bus    | Terminal bus
`efd` | Signal | Field voltage of the machine

## Model Variables

### Internal Variables

Symbol               | Units  | Description                              | Note
---------------------|--------|------------------------------------------|-----
$V_R$                | [p.u.] | Voltage regulator                        |
$K_E^{\mathrm{eff}}$ | [p.u.] | Effective field resistance slope margin  |
$k_\mathrm{sat}$     | [p.u.] | Scaled-quadratic saturation contribution |
$V_\mathrm{ref}$     | [p.u.] | Reference terminal voltage               |

### External Variables

Symbol            | Units  | Description       | Note
------------------|--------|-------------------|---------------------
$V_\mathrm{r}$    | [p.u.] | Real voltage      | Owned by the bus
$V_\mathrm{i}$    | [p.u.] | Imaginary voltage | Owned by the bus
$E_{\mathrm{fd}}$ | [p.u.] | Field voltage     | Owned by the machine

## Model Equations

Smooth functions: [`qramp`](../../../../CommonMath.md#quadratic-ramp).

### Objective

None.

### Internal Constraints

#### Equality

```math
\begin{aligned}
0 &= -V_R + K_A \left(V_\mathrm{ref} - \sqrt{V_\mathrm{r}^2 + V_\mathrm{i}^2}\right) \\
0 &= V_R - k_\mathrm{sat} - K_E^{\mathrm{eff}} E_{\mathrm{fd}} \\
0 &= -k_\mathrm{sat} + S_B \text{qramp}(E_{\mathrm{fd}} - S_A)
\end{aligned}
```

With $K_E \ne 0$:

```math
\begin{aligned}
0 &= -K_E^{\mathrm{eff}} + K_E
\end{aligned}
```

With $K_E = 0$:

```math
\begin{aligned}
0 &= -V_R + \dfrac{1}{10} V_R^{\max}
\end{aligned}
```

#### Inequality

With $K_E \ne 0$:

```math
\begin{aligned}
V_R^{\min} &\le V_R \le V_R^{\max}
\end{aligned}
```

With $K_E \ne 0$ and $I_{\mathrm{uel}} < 2$, the high-value gate passes the
regulator input only above the limiter input, which is zero:

```math
\begin{aligned}
0 &\le V_R
\end{aligned}
```

With $s_{\mathrm{lim}}$:

```math
\begin{aligned}
0 &\le E_{\mathrm{fd}}
\end{aligned}
```

### External Constraints

None.

## Initialization

```math
\begin{aligned}
V_R &\leftarrow 0 \\
K_E^{\mathrm{eff}} &\leftarrow K_E \\
k_\mathrm{sat} &\leftarrow 0 \\
V_\mathrm{ref} &\leftarrow 1
\end{aligned}
```
