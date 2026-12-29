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
\begin{aligned}
  T_\mathrm{rate},S_\mathrm{sys} &> 0 \\
  R &\ne 0 \\
  P_\mathrm{v}^{\min} &\le P_\mathrm{v}^{\max}
\end{aligned}
```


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

Name    | Port   | Description
--------|--------|------------
`speed` | Input  | Optional machine speed deviation
`pref`  | Input  | Optional governor reference
`pmech` | Output | Required mechanical power output

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description          | Note
-------|--------|----------------------|---------------
$P_\mathrm{v}$  | [p.u.] | Valve position       | Component base
$x_\mathrm{turb}$ | [p.u.] | Turbine lead–lag state | Component base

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
$P_\mathrm{ref}$ | [p.u.] | Governor reference               | System base, optional `pref` input, otherwise held internally

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`leadlag`](../../../../CommonMath.md#lead-lag).

For readability, define:

```math
\begin{aligned}
  g_v &= -P_\mathrm{v}+\dfrac{(S_\mathrm{sys}/T_\mathrm{rate})P_\mathrm{ref}-\omega}{R} \\
  P_\mathrm{t} &= \text{leadlag}(P_\mathrm{v},x_\mathrm{turb};T_2,T_3)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -T_1 \dot P_\mathrm{v}
       + \text{antiwindup}(P_\mathrm{v},g_v;P_\mathrm{v}^{\min},P_\mathrm{v}^{\max}) \\
  0 &= -T_3 \dot x_\mathrm{turb} + P_\mathrm{v} - x_\mathrm{turb}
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

Symbol           | Units  | JSON    | Description             | Default
-----------------|--------|---------|-------------------------|--------
$P_\mathrm{m}$   | [p.u.] | `pmech` | Mechanical power        |
$\omega$         | [p.u.] | `speed` | Machine speed deviation | 0.0
$P_\mathrm{ref}$ | [p.u.] | `pref`  | Governor reference      |

### Internal Initialization

The machine supplies $P_\mathrm{m}$. TGOV1 computes the valve position
and reference at steady state.

```math
\begin{aligned}
P_\mathrm{v} &\leftarrow \dfrac{S_\mathrm{sys}}{T_\mathrm{rate}}P_\mathrm{m}+D_\mathrm{t}\omega \\
x_\mathrm{turb} &\leftarrow P_\mathrm{v} \\
P_\mathrm{ref} &\leftarrow \dfrac{T_\mathrm{rate}}{S_\mathrm{sys}}(\omega+RP_\mathrm{v}) \\
\dot P_\mathrm{v},\dot x_\mathrm{turb} &\leftarrow 0
\end{aligned}
```

### Initialization Validation

Initialization rejects $P_\mathrm{v}$ outside the configured valve limits.

## Monitors

None.
