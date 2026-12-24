# WTGWGOA

WTGWGOA is the WECC weak grid option WTGWGO_A. A low terminal voltage lowers
the active-power reference of the converter to a first level. After the voltage
recovers, the reference ramps to a second level, stays there, and then ramps
back to the reference of the plant controller.

## Notes

- The model sits between a plant controller and an electrical control: `pref`
  drives the `pref` input of the electrical control, and `pref0` takes the
  `pref` output of the plant controller.
- The state $x_T$ is the time since the voltage recovered. A voltage below
  $V_\mathrm{wgo}$ returns it to 0 within 25 ms, also in the middle of a
  recovery, so a second dip restarts the sequence, whereas Fig. 1 states that
  the process goes through once started. The time does not advance between
  $V_\mathrm{wgo}$ and $V_\mathrm{wgo} + \epsilon$.
- Once the profile exceeds the plant reference, the sequence is over and $x_T$
  moves to its resting value.

## Block Diagram

![WTGWGOA controller block diagram](../../../../../docs/Figures/PhasorDynamics/WTGWGOA/diagram.png)

Figure 1: WTGWGOA controller model. Figure courtesy of the
[PowerWorld WTGWGOA model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Pref%20Controller%20WTGWGO_A.htm).

## Model Parameters

Symbol              | Units    | JSON    | Description                      | Typical Value | Note
--------------------|----------|---------|----------------------------------|---------------|---------------
$S^\mathrm{rate}$   | [MVA]    | `mva`   | Plant power base                 | 100.0         |
$V_\mathrm{wgo}$    | [p.u.]   | `Vwgo`  | Voltage that starts the sequence | 0.8           |
$P_{\mathrm{wgo}1}$ | [p.u.]   | `Pwgo1` | Reference during the fault       | 0.2           | Component base
$r_{\mathrm{pw}1}$  | [p.u./s] | `rpw1`  | Rate of the first ramp           | 1.0           | Component base
$P_{\mathrm{wgo}2}$ | [p.u.]   | `Pwgo2` | Reference after the first ramp   | 0.5           | Component base
$r_{\mathrm{pw}2}$  | [p.u./s] | `rpw2`  | Rate of the second ramp          | 0.5           | Component base
$T_\mathrm{hold}$   | [s]      | `Thold` | Duration of the second level     | 1.0           |
$\epsilon$          | [p.u.]   | `eps`   | Voltage margin of the recovery   | 0.02          |
$T_\mathrm{fltr}$   | [s]      | `Tfltr` | Voltage filter time constant     | 0.02          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{fltr}\} \\
  S^\mathrm{rate} &> 0 \\
  P_{\mathrm{wgo}1}, P_{\mathrm{wgo}2}, T_\mathrm{hold}, \epsilon &\ge 0 \\
  V_\mathrm{wgo} &> 0 \\
  r_{\mathrm{pw}1}, r_{\mathrm{pw}2} &> 0 \\
  P_{\mathrm{wgo}2} &\ge P_{\mathrm{wgo}1}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{rate}} \\
  T_1 &= \dfrac{P_{\mathrm{wgo}2} - P_{\mathrm{wgo}1}}{r_{\mathrm{pw}1}} \\
  T_2 &= T_1 + T_\mathrm{hold} \\
  T_\mathrm{end} &= T_2 + \dfrac{10}{r_{\mathrm{pw}2}} \\
  T_\mathrm{rest} &= T_\mathrm{end} + 0.2 \\
  \tau &= 5 \times 10^{-3} \\
  k_\mathrm{n} &= 15
\end{aligned}
```

## Model Ports

Name    | Port   | Init  | Description
--------|--------|-------|--------------------------------------------------
`bus`   | Bus    | Known | Terminal bus voltage
`pref0` | Input  | Known | Active-power reference of the plant
`pref`  | Output | Known | Active-power reference of the converter; required

## Model Variables

### Internal Variables

#### Differential

Symbol             | Units  | Description                      | Note
-------------------|--------|----------------------------------|------------------
$V_\mathrm{tfilt}$ | [p.u.] | Filtered terminal voltage        | State 1 in Fig. 1
$x_T$              | [s]    | Time since the voltage recovered |

#### Algebraic

Symbol           | Units  | Description                       | Note
-----------------|--------|-----------------------------------|--------------------------------------
$P_\mathrm{wgo}$ | [p.u.] | Reference of the weak grid option | Component base
$P_\mathrm{ref}$ | [p.u.] | Active-power reference            | System base; published through `pref`

### External Variables

#### Differential

None.

#### Algebraic

Symbol            | Units  | Description                           | Note
------------------|--------|---------------------------------------|---------------------------------
$V_r$             | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$             | [p.u.] | Terminal voltage, imaginary component | Bus input
$P_\mathrm{ref0}$ | [p.u.] | Active-power reference of the plant   | Signal port `pref0`; system base

## Model Equations

Functions: [`min`](../../../../CommonMath.md#minimum), [`ramp`](../../../../CommonMath.md#ramp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  s_\mathrm{low} &= \sigma\left(k_\mathrm{n}(V_\mathrm{wgo} - V_\mathrm{tfilt})\right) \\
  s_\mathrm{rec} &= \sigma\left(k_\mathrm{n}(V_\mathrm{tfilt} - V_\mathrm{wgo} - \epsilon)\right) \\
  s_\mathrm{end} &= \sigma\left(P_\mathrm{wgo} - k_\mathrm{base}P_\mathrm{ref0}\right)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}_\mathrm{tfilt} + \dfrac{1}{T_\mathrm{fltr}}(E_C - V_\mathrm{tfilt}) \\
  0 &= -\dot{x}_T + (1 - s_\mathrm{low})\left[s_\mathrm{rec} + \dfrac{s_\mathrm{end}}{\tau}(T_\mathrm{rest} - x_T)\right] - \dfrac{s_\mathrm{low}}{\tau}x_T
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -P_\mathrm{wgo} + P_{\mathrm{wgo}1} + (1 - s_\mathrm{low})\left\{r_{\mathrm{pw}1}\left[\text{ramp}(x_T) - \text{ramp}(x_T - T_1)\right] + r_{\mathrm{pw}2}\left[\text{ramp}(x_T - T_2) - \text{ramp}(x_T - T_\mathrm{end})\right]\right\} \\
  0 &= -k_\mathrm{base} P_\mathrm{ref} + \text{min}(P_\mathrm{wgo}, k_\mathrm{base}P_\mathrm{ref0})
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol            | Units  | JSON    | Description                             | Default
------------------|--------|---------|-----------------------------------------|--------
$P_\mathrm{ref}$  | [p.u.] | `pref`  | Active-power reference of the converter |
$P_\mathrm{ref0}$ | [p.u.] | `pref0` | Active-power reference of the plant     | 0.0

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
  V_\mathrm{tfilt} &\leftarrow E_C \\
  s_\mathrm{rec} &\leftarrow \sigma\left(k_\mathrm{n}(V_\mathrm{tfilt} - V_\mathrm{wgo} - \epsilon)\right) \\
  x_T &\leftarrow T_\mathrm{rest} + \tau s_\mathrm{rec} \\
  s_\mathrm{low} &\leftarrow \sigma\left(k_\mathrm{n}(V_\mathrm{wgo} - V_\mathrm{tfilt})\right) \\
  P_\mathrm{wgo} &\leftarrow P_{\mathrm{wgo}1} + (1 - s_\mathrm{low})\left\{r_{\mathrm{pw}1}\left[\text{ramp}(x_T) - \text{ramp}(x_T - T_1)\right] + r_{\mathrm{pw}2}\left[\text{ramp}(x_T - T_2) - \text{ramp}(x_T - T_\mathrm{end})\right]\right\}
\end{aligned}
```

## Monitors

Monitor  | Units  | Description                       | Note
---------|--------|-----------------------------------|----------------------------------
`pref`   | [p.u.] | Active-power reference            | $P_\mathrm{ref}$ (system base)
`pwgo`   | [p.u.] | Reference of the weak grid option | $P_\mathrm{wgo}$ (component base)
`vtfilt` | [p.u.] | Filtered terminal voltage         | $V_\mathrm{tfilt}$
