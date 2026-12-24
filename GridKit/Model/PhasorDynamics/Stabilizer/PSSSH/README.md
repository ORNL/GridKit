# PSSSH

PSSSH is the Siemens H-infinity stabilizer, which passes the washed-out
electrical power through a chain of four integrators with common feedback and
adds the weighted integrator outputs.

## Notes

None.

## Block Diagram

![PSSSH stabilizer block diagram](../../../../../docs/Figures/PhasorDynamics/PSSSH/diagram.png)

Figure 1: PSSSH stabilizer model. Figure courtesy of the
[PowerWorld PSSSH model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Stabilizer%20PSSSH.htm).

## Model Parameters

Symbol            | Units  | JSON    | Description                     | Typical Value | Note
------------------|--------|---------|---------------------------------|---------------|-----
$S^\mathrm{mach}$ | [MVA]  | `mva`   | Machine power base              | 100.0         |
$K$               | [p.u.] | `K`     | Main gain                       | 1.0           |
$K_0$             | [p.u.] | `K0`    | Gain of the chain input         | 0.012         |
$K_1$             | [p.u.] | `K1`    | Gain of the first integrator    | 0.488         |
$K_2$             | [p.u.] | `K2`    | Gain of the second integrator   | 0.064         |
$K_3$             | [p.u.] | `K3`    | Gain of the third integrator    | 0.224         |
$K_4$             | [p.u.] | `K4`    | Gain of the fourth integrator   | 0.1           |
$T_d$             | [s]    | `Td`    | Input time constant             | 10.0          |
$T_1$             | [s]    | `T1`    | First integrator time constant  | 0.076         |
$T_2$             | [s]    | `T2`    | Second integrator time constant | 0.086         |
$T_3$             | [s]    | `T3`    | Third integrator time constant  | 1.068         |
$T_4$             | [s]    | `T4`    | Fourth integrator time constant | 1.913         |
$V_S^{\max}$      | [p.u.] | `Vsmax` | Maximum stabilizer output       | 0.1           |
$V_S^{\min}$      | [p.u.] | `Vsmin` | Minimum stabilizer output       | -0.1          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_d\} \\
  S^\mathrm{mach} &> 0 \\
  T_1, T_2, T_3, T_4 &> 0 \\
  V_S^{\min} &\le 0 \le V_S^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{mach}}
\end{aligned}
```

## Model Ports

Name     | Port   | Init  | Description
---------|--------|-------|-----------------------------------
`pelec`  | Input  | Known | Machine electrical power; required
`output` | Output | Known | Limited stabilizer signal

## Model Variables

### Internal Variables

#### Differential

Symbol | Units    | Description               | Note
-------|----------|---------------------------|----------------------------------------------
$x_1$  | [p.u.]   | Filtered electrical power | State 1 in Fig. 1; component base
$x_2$  | [p.u. s] | First integrator          | State 2 in Fig. 1 times $T_1$; component base
$x_3$  | [p.u. s] | Second integrator         | State 3 in Fig. 1 times $T_2$; component base
$x_4$  | [p.u. s] | Third integrator          | State 4 in Fig. 1 times $T_3$; component base
$x_5$  | [p.u. s] | Fourth integrator         | State 5 in Fig. 1 times $T_4$; component base

#### Algebraic

Symbol          | Units  | Description               | Note
----------------|--------|---------------------------|---------------------------
$V_\mathrm{ss}$ | [p.u.] | Limited stabilizer signal | Published through `output`

### External Variables

#### Differential

None.

#### Algebraic

Symbol         | Units  | Description              | Note
---------------|--------|--------------------------|---------------------------------
$P_\mathrm{e}$ | [p.u.] | Machine electrical power | Signal port `pelec`; system base

## Model Equations

Functions: [`clamp`](../../../../CommonMath.md#clamp).

```math
\begin{aligned}
  v_1 &= x_1 - k_\mathrm{base} P_\mathrm{e} - \dfrac{1}{T_1} x_2 - \dfrac{1}{T_2} x_3 - \dfrac{1}{T_3} x_4 - \dfrac{1}{T_4} x_5 \\
  v_2 &= K\left(K_0 v_1 + \dfrac{K_1}{T_1} x_2 + \dfrac{K_2}{T_2} x_3 + \dfrac{K_3}{T_3} x_4 + \dfrac{K_4}{T_4} x_5\right)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_1 + \dfrac{1}{T_d}(k_\mathrm{base} P_\mathrm{e} - x_1) \\
  0 &= -\dot{x}_2 + v_1 \\
  0 &= -\dot{x}_3 + \dfrac{1}{T_1} x_2 \\
  0 &= -\dot{x}_4 + \dfrac{1}{T_2} x_3 \\
  0 &= -\dot{x}_5 + \dfrac{1}{T_3} x_4
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_\mathrm{ss} + \text{clamp}(v_2;\, V_S^{\min}, V_S^{\max})
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol          | Units  | JSON     | Description               | Default
----------------|--------|----------|---------------------------|--------
$V_\mathrm{ss}$ | [p.u.] | `output` | Limited stabilizer signal |
$P_\mathrm{e}$  | [p.u.] | `pelec`  | Machine electrical power  | 0.0

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  x_1 &\leftarrow k_\mathrm{base} P_\mathrm{e} \\
  x_2 &\leftarrow 0 \\
  x_3 &\leftarrow 0 \\
  x_4 &\leftarrow 0 \\
  x_5 &\leftarrow 0
\end{aligned}
```

## Monitors

Monitor | Units  | Description               | Note
--------|--------|---------------------------|----------------
`vss`   | [p.u.] | Limited stabilizer signal | $V_\mathrm{ss}$
