# SCRX

SCRX is a static excitation-system model with a voltage-error lead-lag, a
limited exciter lag, and a source selector that scales the exciter output by
the terminal voltage or by a constant source.

## Notes

- PowerWorld lists the ratio `Ta_Tb`; $T_A$ is that ratio times $T_B$.
- `Rc_Rfd` is accepted with the source data and is not used, because Fig. 1 has
  no block for it.
- PSS/E SCRX data correspond to `Cswitch` 1.

## Block Diagram

![SCRX exciter block diagram](../../../../../docs/Figures/PhasorDynamics/SCRX/diagram.png)

Figure 1: SCRX exciter model. Figure courtesy of the
[PowerWorld SCRX model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20SCRX.htm).

## Model Parameters

Symbol                 | Units     | JSON      | Description                                           | Typical Value | Note
-----------------------|-----------|-----------|-------------------------------------------------------|---------------|-------------------------
$T_A$                  | [s]       | `Ta`      | Lead-lag numerator time constant                      | 1.0           |
$T_B$                  | [s]       | `Tb`      | Lead-lag denominator time constant                    | 10.0          |
$K$                    | [p.u.]    | `K`       | Exciter gain                                          | 200.0         |
$T_E$                  | [s]       | `Te`      | Exciter time constant                                 | 0.05          |
$E_\mathrm{fd}^{\max}$ | [p.u.]    | `Efdmax`  | Maximum exciter output ahead of the source multiplier | 5.0           |
$E_\mathrm{fd}^{\min}$ | [p.u.]    | `Efdmin`  | Minimum exciter output ahead of the source multiplier | -5.0          |
$C_\mathrm{sw}$        | [integer] | `Cswitch` | Source multiplier selector                            | 0             | 0: bus-fed, 1: solid-fed
$R_c/R_\mathrm{fd}$    | [p.u.]    | `Rc_Rfd`  | Ratio of field discharge to field winding resistance  | 0.0           | Not used

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_B, T_E\} \\
  T_A &\ge 0 \\
  K &> 0 \\
  T_B &> \epsilon_T \text{ or } T_A = 0 \\
  E_\mathrm{fd}^{\min} &< E_\mathrm{fd}^{\max} \\
  C_\mathrm{sw} &\in \{0, 1\}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  s_\mathrm{uel} &= \begin{cases} 1 & \text{signal \texttt{vuel} attached} \\ 0 & \text{otherwise} \end{cases} \\
  s_\mathrm{oel} &= \begin{cases} 1 & \text{signal \texttt{voel} attached} \\ 0 & \text{otherwise} \end{cases}
\end{aligned}
```

## Model Ports

Name   | Port   | Init    | Description
-------|--------|---------|-------------------------------
`bus`  | Bus    | Known   | Terminal bus voltage
`vref` | Input  | Unknown | Voltage-control reference
`vuel` | Input  | Known   | Under-excitation limiter input
`vs`   | Input  | Known   | Stabilizer input signal
`voel` | Input  | Known   | Over-excitation limiter input
`efd`  | Output | Known   | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol           | Units  | Description                                   | Note
-----------------|--------|-----------------------------------------------|------------------
$x_\mathrm{LL}$  | [p.u.] | Lead-lag state                                | State 1 in Fig. 1
$E_\mathrm{fd}'$ | [p.u.] | Exciter output ahead of the source multiplier | State 2 in Fig. 1

#### Algebraic

Symbol           | Units  | Description       | Note
-----------------|--------|-------------------|------------------------
$e_V$            | [p.u.] | Voltage error     |
$V_\mathrm{LL}$  | [p.u.] | Lead-lag output   |
$M_\mathrm{src}$ | [p.u.] | Source multiplier |
$E_\mathrm{fd}$  | [p.u.] | Field voltage     | Published through `efd`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                           | Note
-----------------|--------|---------------------------------------|-------------------
$V_r$            | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$            | [p.u.] | Terminal voltage, imaginary component | Bus input
$V_\mathrm{ref}$ | [p.u.] | Voltage-control reference             | Signal port `vref`
$V_\mathrm{uel}$ | [p.u.] | Under-excitation limiter input        | Signal port `vuel`
$V_S$            | [p.u.] | Stabilizer input signal               | Signal port `vs`
$V_\mathrm{oel}$ | [p.u.] | Over-excitation limiter input         | Signal port `voel`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_\mathrm{LL} + \dfrac{1}{T_B}(e_V - x_\mathrm{LL}) \\
  0 &= -\dot{E}_\mathrm{fd}' + \text{antiwindup}\left(E_\mathrm{fd}', \dfrac{1}{T_E}(K V_\mathrm{LL} - E_\mathrm{fd}');\, E_\mathrm{fd}^{\min}, E_\mathrm{fd}^{\max}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + V_\mathrm{ref} + V_S + s_\mathrm{uel} V_\mathrm{uel} + s_\mathrm{oel} V_\mathrm{oel} - E_C \\
  0 &= -V_\mathrm{LL} + \text{leadlag}(e_V, x_\mathrm{LL}; T_A, T_B) \\
  0 &= -M_\mathrm{src} + (1 - C_\mathrm{sw}) E_C + C_\mathrm{sw} \\
  0 &= -E_\mathrm{fd} + M_\mathrm{src} E_\mathrm{fd}'
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  V_r, V_i &\leftarrow \text{terminal bus voltage} \\
  E_\mathrm{fd} &\leftarrow \text{field voltage} \\
  V_\mathrm{uel} &\leftarrow \text{under-excitation limiter input} \\
  V_S &\leftarrow \text{stabilizer input signal or 0} \\
  V_\mathrm{oel} &\leftarrow \text{over-excitation limiter input}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  M_\mathrm{src} &\leftarrow (1 - C_\mathrm{sw}) E_C + C_\mathrm{sw} \\
  E_\mathrm{fd}' &\leftarrow \dfrac{E_\mathrm{fd}}{M_\mathrm{src}} \\
  V_\mathrm{LL} &\leftarrow \dfrac{E_\mathrm{fd}'}{K} \\
  e_V &\leftarrow V_\mathrm{LL} \\
  x_\mathrm{LL} &\leftarrow e_V
\end{aligned}
```

Initialization rejects $E_\mathrm{fd}'$ outside its limits.

### Output Initialization

```math
\begin{aligned}
  V_\mathrm{ref} &\leftarrow e_V + E_C - V_\mathrm{uel} - V_S - V_\mathrm{oel}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor   | Units  | Description                                   | Note
----------|--------|-----------------------------------------------|-----------------
`efd`     | [p.u.] | Field-voltage output                          | $E_\mathrm{fd}$
`efd_pre` | [p.u.] | Exciter output ahead of the source multiplier | $E_\mathrm{fd}'$
`vll`     | [p.u.] | Lead-lag output                               | $V_\mathrm{LL}$
`msrc`    | [p.u.] | Source multiplier                             | $M_\mathrm{src}$
