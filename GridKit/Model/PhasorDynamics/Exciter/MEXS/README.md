# MEXS

MEXS is a manual excitation control, a slow low-gain voltage regulator behind
an effective output resistance.

## Notes

None.

## Block Diagram

![MEXS exciter block diagram](../../../../../docs/Figures/PhasorDynamics/MEXS/diagram.png)

Figure 1: MEXS exciter model. Figure courtesy of the
[PowerWorld MEXS model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20MEXS.htm).

## Model Parameters

Symbol          | Units  | JSON  | Description                 | Typical Value | Note
----------------|--------|-------|-----------------------------|---------------|-----
$K_A$           | [p.u.] | `Ka`  | Regulator gain              | 1.0           |
$T_A$           | [s]    | `Ta`  | Regulator time constant     | 10.0          |
$R_\mathrm{ex}$ | [p.u.] | `Rex` | Effective output resistance | 0.1           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_A\} \\
  R_\mathrm{ex} &\ge 0 \\
  K_A &> 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

None.

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|-------------------------------
`bus`  | Bus    | Known | Terminal bus voltage
`ifd`  | Input  | Known | Machine field current
`vref` | Input  | Known | Voltage-control reference
`vs`   | Input  | Known | Stabilizer input signal
`efd`  | Output | Known | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description      | Note
-------|--------|------------------|------------------
$V_A$  | [p.u.] | Regulator output | State 1 in Fig. 1

#### Algebraic

Symbol          | Units  | Description   | Note
----------------|--------|---------------|------------------------
$E_\mathrm{fd}$ | [p.u.] | Field voltage | Published through `efd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                           | Note
-----------------|--------|---------------------------------------|-------------------
$V_r$            | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$            | [p.u.] | Terminal voltage, imaginary component | Bus input
$I_\mathrm{fd}$  | [p.u.] | Machine field current                 | Signal port `ifd`
$V_\mathrm{ref}$ | [p.u.] | Voltage-control reference             | Signal port `vref`
$V_S$            | [p.u.] | Stabilizer input signal               | Signal port `vs`

## Model Equations

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  e_V &= V_\mathrm{ref} + V_S - E_C
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_A + \dfrac{1}{T_A}(K_A e_V - V_A)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -E_\mathrm{fd} + V_A - R_\mathrm{ex} I_\mathrm{fd}
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol           | Units  | JSON   | Description               | Default
-----------------|--------|--------|---------------------------|--------
$E_\mathrm{fd}$  | [p.u.] | `efd`  | Field-voltage output      |
$I_\mathrm{fd}$  | [p.u.] | `ifd`  | Machine field current     | 0.0
$V_S$            | [p.u.] | `vs`   | Stabilizer input signal   | 0.0
$V_\mathrm{ref}$ | [p.u.] | `vref` | Voltage-control reference | 0.0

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
  e_V &\leftarrow V_\mathrm{ref} + V_S - E_C \\
  V_A &\leftarrow K_A e_V
\end{aligned}
```

## Monitors

Monitor | Units  | Description          | Note
--------|--------|----------------------|----------------
`efd`   | [p.u.] | Field-voltage output | $E_\mathrm{fd}$
`va`    | [p.u.] | Regulator output     | $V_A$
