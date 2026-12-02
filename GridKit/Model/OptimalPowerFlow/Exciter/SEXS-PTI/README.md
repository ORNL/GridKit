# SEXS-PTI

Steady state of the PhasorDynamics
[SEXS-PTI](../../../PhasorDynamics/Exciter/SEXS-PTI/README.md) with no
stabilizer or limiter input: the reference that the field voltage of its
machine requires.

## Model Parameters

Symbol                   | Units  | Data     | Description               | Typical Value | Note
-------------------------|--------|----------|---------------------------|---------------|----------
$K$                      | [p.u.] | `K`      | Voltage regulator gain    |               | Default 0
$E_{\mathrm{fd}}^{\max}$ | [p.u.] | `Efdmax` | Maximum excitation output |               | Default 0
$E_{\mathrm{fd}}^{\min}$ | [p.u.] | `Efdmin` | Minimum excitation output |               | Default 0

### Parameter Validation

- $K > 0$
- $E_{\mathrm{fd}}^{\min} < E_{\mathrm{fd}}^{\max}$

### Model Derived Parameters

None.

## Model Ports

Name  | Port   | Description
------|--------|-----------------------------
`bus` | Bus    | Terminal bus
`efd` | Signal | Field voltage of the machine

## Model Variables

### Internal Variables

Symbol             | Units  | Description       | Note
-------------------|--------|-------------------|-----
$V_{\mathrm{ref}}$ | [p.u.] | Reference voltage |

### External Variables

Symbol            | Units  | Description       | Note
------------------|--------|-------------------|---------------------
$V_\mathrm{r}$    | [p.u.] | Real voltage      | Owned by the bus
$V_\mathrm{i}$    | [p.u.] | Imaginary voltage | Owned by the bus
$E_{\mathrm{fd}}$ | [p.u.] | Field voltage     | Owned by the machine

## Model Equations

### Objective

None.

### Internal Constraints

#### Equality

```math
\begin{aligned}
0 &= -E_{\mathrm{fd}} + K \left(V_{\mathrm{ref}} - \sqrt{V_\mathrm{r}^2 + V_\mathrm{i}^2}\right)
\end{aligned}
```

#### Inequality

```math
\begin{aligned}
E_{\mathrm{fd}}^{\min} &\le E_{\mathrm{fd}} \le E_{\mathrm{fd}}^{\max}
\end{aligned}
```

### External Constraints

None.

## Initialization

```math
\begin{aligned}
V_{\mathrm{ref}} &\leftarrow 1
\end{aligned}
```
