# ESST6B

ESST6B is the IEEE ST6B static excitation-system model with a PID voltage
regulator, an inner field-voltage regulator with feedforward, and a
field-current limiter.

## Notes

- `Kda` and `Tda` are the ST6B derivative parameters; ESST6B has $K_{DA} = 0$.
- `Klr` of zero disables the field-current limiter.

## Block Diagram

![ESST6B exciter block diagram](../../../../../docs/Figures/PhasorDynamics/ESST6B/diagram.png)

Figure 1: ESST6B exciter model. Figure courtesy of the
[PowerWorld ESST6B model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20ESST6B%20and%20ST6B.htm).

## Model Parameters

Symbol           | Units     | JSON     | Description                             | Typical Value | Note
-----------------|-----------|----------|-----------------------------------------|---------------|----------------------------------------------------------
$T_R$            | [s]       | `Tr`     | Voltage transducer time constant        | 0.012         |
$K_{PA}$         | [p.u.]    | `Kpa`    | Regulator proportional gain             | 18.038        |
$K_{IA}$         | [p.u./s]  | `Kia`    | Regulator integral gain                 | 45.094        |
$K_{DA}$         | [s]       | `Kda`    | Regulator derivative gain               | 0.0           |
$T_{DA}$         | [s]       | `Tda`    | Regulator derivative time constant      | 0.0           |
$V_A^{\max}$     | [p.u.]    | `VaMax`  | Maximum voltage-regulator output        | 4.81          |
$V_A^{\min}$     | [p.u.]    | `VaMin`  | Minimum voltage-regulator output        | -3.85         |
$K_{FF}$         | [p.u.]    | `Kff`    | Inner regulator feedforward gain        | 1.0           |
$K_M$            | [p.u.]    | `Km`     | Inner regulator gain                    | 1.0           |
$K_G$            | [p.u.]    | `Kg`     | Field-voltage feedback gain             | 1.0           |
$T_G$            | [s]       | `Tg`     | Field-voltage feedback time constant    | 0.02          |
$V_R^{\max}$     | [p.u.]    | `Vrmax`  | Maximum inner regulator output          | 4.81          |
$V_R^{\min}$     | [p.u.]    | `Vrmin`  | Minimum inner regulator output          | -3.85         |
$s_\mathrm{vt}$  | [boolean] | `VRMult` | Terminal-voltage multiplier flag        | `true`        |
$I_\mathrm{oel}$ | [integer] | `OEL`    | Over-excitation limiter input location  | 1             | 0: ignored, 1: before the UEL gate, 2: after the UEL gate
$I_\mathrm{LR}$  | [p.u.]    | `Ilr`    | Field-current limiter setpoint          | 4.164         |
$K_\mathrm{CL}$  | [p.u.]    | `Kcl`    | Field-current limiter conversion factor | 1.0577        |
$K_\mathrm{LR}$  | [p.u.]    | `Klr`    | Field-current limiter gain              | 17.33         |
$T_S$            | [s]       | `Ts`     | Rectifier firing time constant          | 0.0           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_R, T_{DA}, T_G, T_S\} \\
  K_{FF}, K_M, K_\mathrm{LR} &\ge 0 \\
  s_\mathrm{vt} &\in \{0, 1\} \\
  K_{PA}, K_{IA} &> 0 \\
  K_{FF} + K_M &> 0 \\
  V_A^{\min} &< V_A^{\max} \\
  V_R^{\min} &< V_R^{\max} \\
  I_\mathrm{oel} &\in \{0, 1, 2\}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  s_{\mathrm{oel},k} &= \begin{cases} 1 & I_\mathrm{oel} = k\\ 0 & \text{otherwise} \end{cases}, \quad k \in \{1, 2\} \\
  s_\mathrm{LR} &= \begin{cases} 1 & K_\mathrm{LR} > 0\\ 0 & \text{otherwise} \end{cases} \\
  s_\mathrm{uel} &= \begin{cases} 1 & \text{signal \texttt{vuel} attached} \\ 0 & \text{otherwise} \end{cases}
\end{aligned}
```

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|-------------------------------
`bus`  | Bus    | Known | Terminal bus voltage
`ifd`  | Input  | Known | Machine field current
`vref` | Input  | Known | Voltage-control reference
`vs`   | Input  | Known | Stabilizer input signal
`vuel` | Input  | Known | Under-excitation limiter input
`voel` | Input  | Known | Over-excitation limiter input
`efd`  | Output | Known | Field-voltage output; required

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description                | Note
----------------|--------|----------------------------|-------------------------------------------
$E_\mathrm{fd}$ | [p.u.] | Field voltage              | State 1 in Fig. 1; published through `efd`
$V_C$           | [p.u.] | Filtered terminal voltage  | State 2 in Fig. 1
$x_I$           | [p.u.] | Regulator integral state   | State 3 in Fig. 1
$x_D$           | [p.u.] | Regulator derivative state | State 4 in Fig. 1
$V_G$           | [p.u.] | Field-voltage feedback     | State 5 in Fig. 1

#### Algebraic

Symbol | Units  | Description              | Note
-------|--------|--------------------------|-----
$e_P$  | [p.u.] | Regulator input          |
$V_A$  | [p.u.] | Voltage-regulator output |
$V_R$  | [p.u.] | Inner regulator output   |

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
$V_\mathrm{uel}$ | [p.u.] | Under-excitation limiter input        | Signal port `vuel`
$V_\mathrm{oel}$ | [p.u.] | Over-excitation limiter input         | Signal port `voel`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  e_V &= V_\mathrm{ref} - V_C - s_{\mathrm{oel},1} V_\mathrm{oel} \\
  V_\mathrm{HV} &= e_V + s_\mathrm{uel}\left[\dfrac{1}{K_{PA}}\text{max}(K_{PA} e_V, K_{PA} V_\mathrm{uel}) - e_V\right] \\
  V_\mathrm{PID} &= K_{PA} e_P + x_I + \dfrac{K_{DA}}{T_{DA}}(e_P - x_D) \\
  V_M &= \text{clamp}\left(K_{FF} V_A + K_M(V_A - V_G);\, V_R^{\min}, V_R^{\max}\right) \\
  V_\mathrm{LR} &= \text{max}\left(K_\mathrm{LR}(K_\mathrm{CL} I_\mathrm{LR} - I_\mathrm{fd}), V_R^{\min}\right) \\
  V_B &= 1 + s_\mathrm{vt}(E_C - 1)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{E}_\mathrm{fd} + \dfrac{1}{T_S}(V_R V_B - E_\mathrm{fd}) \\
  0 &= -\dot{V}_C + \dfrac{1}{T_R}(E_C - V_C) \\
  0 &= -\dot{x}_I + \text{antiwindup}\left(V_\mathrm{PID}, K_{IA} e_P;\, V_A^{\min}, V_A^{\max}\right) \\
  0 &= -\dot{x}_D + \dfrac{1}{T_{DA}}(e_P - x_D) \\
  0 &= -\dot{V}_G + \dfrac{1}{T_G}(K_G V_R V_B - V_G)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_P + V_\mathrm{HV} + V_S - s_{\mathrm{oel},2} V_\mathrm{oel} \\
  0 &= -V_A + \text{clamp}(V_\mathrm{PID};\, V_A^{\min}, V_A^{\max}) \\
  0 &= -V_R + V_M + s_\mathrm{LR}\left[\text{min}(V_M, V_\mathrm{LR}) - V_M\right]
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol           | Units  | JSON   | Description                    | Default
-----------------|--------|--------|--------------------------------|--------
$E_\mathrm{fd}$  | [p.u.] | `efd`  | Field-voltage output           |
$I_\mathrm{fd}$  | [p.u.] | `ifd`  | Machine field current          | 0.0
$V_S$            | [p.u.] | `vs`   | Stabilizer input signal        | 0.0
$V_\mathrm{uel}$ | [p.u.] | `vuel` | Under-excitation limiter input | 0.0
$V_\mathrm{oel}$ | [p.u.] | `voel` | Over-excitation limiter input  | 0.0
$V_\mathrm{ref}$ | [p.u.] | `vref` | Voltage-control reference      | 0.0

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
  V_C &\leftarrow E_C \\
  e_V &\leftarrow V_\mathrm{ref} - V_C - s_{\mathrm{oel},1} V_\mathrm{oel} \\
  V_\mathrm{HV} &\leftarrow e_V + s_\mathrm{uel}\left[\dfrac{1}{K_{PA}}\text{max}(K_{PA} e_V, K_{PA} V_\mathrm{uel}) - e_V\right] \\
  e_P &\leftarrow V_\mathrm{HV} + V_S - s_{\mathrm{oel},2} V_\mathrm{oel} \\
  x_D &\leftarrow e_P \\
  V_B &\leftarrow 1 + s_\mathrm{vt}(E_C - 1) \\
  V_R &\leftarrow \dfrac{E_\mathrm{fd}}{V_B} \\
  V_G &\leftarrow K_G V_R V_B \\
  V_M &\leftarrow V_R \\
  V_A &\leftarrow \dfrac{V_M + K_M V_G}{K_{FF} + K_M} \\
  x_I &\leftarrow V_A
\end{aligned}
```

## Monitors

Monitor | Units  | Description              | Note
--------|--------|--------------------------|----------------
`efd`   | [p.u.] | Field-voltage output     | $E_\mathrm{fd}$
`va`    | [p.u.] | Voltage-regulator output | $V_A$
`vr`    | [p.u.] | Inner regulator output   | $V_R$
`vg`    | [p.u.] | Field-voltage feedback   | $V_G$
