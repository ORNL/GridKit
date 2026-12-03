# TGOV1

Steam turbine-governor model.

## Block Diagram

![](../../../../../docs/Figures/TGOV1.JPG)

Figure 1: Governor TGOV1 model. Figure courtesy of [PowerWorld](https://www.powerworld.com/WebHelp/)

## Model Parameters

Symbol              | Units  | JSON    | Description                     | Typical Value | Note
--------------------|--------|---------|---------------------------------|---------------|-----
$T_{\mathrm{rate}}$ | [MVA]  | `Trate` | Governor component power base   | 100.0         |
$R$                 | [p.u.] | `R`     | Permanent droop                 | 0.05          |
$T_1$               | [s]    | `T1`    | Steam-bowl time constant        | 0.5           |
$T_2$               | [s]    | `T2`    | Turbine numerator time constant | 2.5           |
$T_3$               | [s]    | `T3`    | Reheater time constant          | 7.5           |
$P_\mathrm{v}^{\max}$        | [p.u.] | `Pvmax` | Maximum valve position          | 1             |
$P_\mathrm{v}^{\min}$        | [p.u.] | `Pvmin` | Minimum valve position          | 0             |
$D_\mathrm{t}$               | [p.u.] | `Dt`    | Turbine damping coefficient     | 0             |

### Parameter Validation

A valid TGOV1 parameter set must satisfy the following conditions:

```math
T_\mathrm{rate},S_\mathrm{sys}>0,\qquad R\ne0,\qquad P_\mathrm{v}^{\min}\le P_\mathrm{v}^{\max}
```

Set $T_{\mathrm{rate}}$ equal to the connected machine MVA base. A zero
component power base is not supported.

### Model Derived Parameters

Let $\epsilon_T=10^{-3}\ \mathrm{s}$. A time constant below $\epsilon_T$ is
raised to that floor in place, so every equation below uses the raised value:

```math
\begin{aligned}
  T_x
    &\leftarrow \max\!(T_x,\epsilon_T),
       \quad x\in\{1,3\}
\end{aligned}
```

## Model Ports

Name    | Port   | Init    | Description
--------|--------|---------|------------
`speed` | Input  | Known   | Machine speed deviation; optional, defaults to zero
`pref`  | Input  | Unknown | Governor reference on system base; optional
`pmech` | Output | Known   | Mechanical-power signal seeded by the machine or the state

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description          | Note
-------|--------|----------------------|---------------
$P_\mathrm{v}$  | [p.u.] | Valve position       | Component base
$P_\mathrm{t}$  | [p.u.] | Turbine-block output | Component base

#### Algebraic

Symbol          | Units  | Description                       | Note
----------------|--------|-----------------------------------|-------
$P_\mathrm{m}$           | [p.u.] | Mechanical-power output           | System base; read by the machine model

### External Variables

#### Differential

Symbol          | Units  | Description                       | Note
----------------|--------|-----------------------------------|-------
$\omega$  | [p.u.] | Machine speed deviation           | Optional `speed` input; defaults to zero

#### Algebraic

Symbol          | Units  | Description                       | Note
----------------|--------|-----------------------------------|-------
$P_\mathrm{ref}$ | [p.u.] | Governor reference               | System base; optional `pref` input, otherwise held internally

## Model Equations

Smooth functions: [`antiwindup`](../../../../CommonMath.md#antiwindup).

For readability, define:

```math
g_v=-P_\mathrm{v}+\dfrac{1}{R}\left(\dfrac{S_\mathrm{sys}}{T_\mathrm{rate}}P_\mathrm{ref}-\omega\right)
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot P_\mathrm{v}
       + \dfrac{1}{T_1}\text{antiwindup}
         (P_\mathrm{v},g_v;P_\mathrm{v}^{\min},P_\mathrm{v}^{\max}) \\
  0 &= -\dot P_\mathrm{t}-\dfrac{P_\mathrm{t}-P_\mathrm{v}-T_2\dot P_\mathrm{v}}{T_3}
\end{aligned}
```

#### Algebraic

```math
0=-\dfrac{S_\mathrm{sys}}{T_\mathrm{rate}}P_\mathrm{m}
  +P_\mathrm{t}-D_\mathrm{t}\omega
```

### External Equations

None.

## Initialization

### Initial Values

Both [state](../../STATE.md) entries are optional:

Symbol           | Units  | JSON    | Description             | Note
-----------------|--------|---------|-------------------------|-------------
$P_\mathrm{m}$   | [p.u.] | `pmech` | Mechanical-power output | System base
$P_\mathrm{ref}$ | [p.u.] | `pref`  | Governor reference      | System base

```json
"gov_1":{
    "pmech": 0.4,
    "pref": 0.02
}
```

These two values are consistent for $R=0.05$, $D_\mathrm{t}=0$ and no speed
deviation; then $P_\mathrm{ref}=RP_\mathrm{m}$ on system base whatever the
turbine rating.

### Equations

$\omega$ is the `speed` input, or zero without it. When $P_\mathrm{m}$ is known,
from the machine or the state:

```math
\begin{aligned}
P_\mathrm{v} &\leftarrow \dfrac{S_\mathrm{sys}}{T_\mathrm{rate}}P_\mathrm{m}+D_\mathrm{t}\omega \\
P_\mathrm{t} &\leftarrow P_\mathrm{v} \\
P_\mathrm{ref} &\leftarrow \dfrac{T_\mathrm{rate}}{S_\mathrm{sys}}\left(\omega+RP_\mathrm{v}\right) \\
\dot P_\mathrm{v},\dot P_\mathrm{t} &\leftarrow 0
\end{aligned}
```

When only the state $P_\mathrm{ref}$ is known:

```math
\begin{aligned}
P_\mathrm{v} &\leftarrow \dfrac{1}{R}\left(\dfrac{S_\mathrm{sys}}{T_\mathrm{rate}}P_\mathrm{ref}-\omega\right) \\
P_\mathrm{t} &\leftarrow P_\mathrm{v} \\
P_\mathrm{m} &\leftarrow \dfrac{T_\mathrm{rate}}{S_\mathrm{sys}}\left(P_\mathrm{v}-D_\mathrm{t}\omega\right) \\
\dot P_\mathrm{v},\dot P_\mathrm{t} &\leftarrow 0
\end{aligned}
```

Either way every TGOV1 residual is zero at the initial point.

### Sources and Conflicts

- Without state values, the connected machine seeds $P_\mathrm{m}$ before
  TGOV1 initializes, as before.
- A state $P_\mathrm{m}$ seeds the `pmech` output when TGOV1 is allocated. A
  machine that initializes before TGOV1 overwrites it; initialization fails
  unless the two agree to a relative tolerance of $10^{-8}$, and then keeps the
  machine value. Once a machine has supplied $P_\mathrm{m}$, repeated
  initialization keeps taking it from the machine.
- A machine that initializes after TGOV1 overwrites the output after TGOV1 has
  used it. TGOV1 cannot detect a conflict in that pass; the next initialization
  pass rejects it. The state value must match the machine.
- With both $P_\mathrm{m}$ and a state $P_\mathrm{ref}$, initialization fails
    unless $P_\mathrm{ref}$ matches $\frac{T_\mathrm{rate}}{S_\mathrm{sys}}(\omega+RP_\mathrm{v})$
  to the same tolerance.
- A connected `pref` signal owns $P_\mathrm{ref}$. TGOV1 writes the derived
  $P_\mathrm{ref}$ to it, as before, and a state `pref` is rejected as a
  configuration error rather than overwriting the source.

Initialization rejects $P_\mathrm{v}$ outside the configured valve limits;
nonfinite or non-numeric initial values; a nonfinite `speed` signal or
machine-written $P_\mathrm{m}$; and derived values that overflow. It does not
move a saturated valve to its limit: the operating point must be feasible.

## Monitors

None.
