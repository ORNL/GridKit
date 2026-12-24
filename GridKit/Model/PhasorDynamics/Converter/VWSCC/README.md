# VWSCC

VWSCC is the WSCC static var device with line drop compensation, a two-stage
voltage regulator, and a fast override that sets the susceptance to its limits
at a large voltage error.

## Notes

- The device injects reactive current only. A positive susceptance supplies
  reactive power to the bus.
- The regulated voltage is the terminal voltage.
- Fig. 1 gives no power base for the susceptances. The model takes them on
  component base.
- `vs` is the stabilizer signal $V_\mathrm{scs}$, the output of
  [STBSVC](../../Stabilizer/STBSVC/README.md).
- The line drop compensation is subtracted, as in Fig. 1: a positive `Xc`
  raises the regulated voltage with the capacitive output.
- Fig. 1 does not define the fast override. The model uses the rule of
  [CSVGN5](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Machine%20Model%20CSVGN5.htm).
  The lower error limit is $-V_e^{\max}$.
- The controller delay is not modeled: `Tdelay` must be 0.

## Block Diagram

![VWSCC converter block diagram](../../../../../docs/Figures/PhasorDynamics/VWSCC/diagram.png)

Figure 1: VWSCC converter model. Figure courtesy of the
[PowerWorld VWSCC model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Machine%20Model%20VWSCC.htm).

## Model Parameters

Symbol            | Units  | JSON     | Description                           | Typical Value | Note
------------------|--------|----------|---------------------------------------|---------------|-----------------------------------------------------
$S^\mathrm{base}$ | [MVA]  | `mva`    | Component power base                  | 100.0         |
$T_{s1}$          | [s]    | `Ts1`    | Voltage transducer lag time constant  | 0.02          |
$V_e^{\max}$      | [p.u.] | `Vemax`  | Maximum error signal                  | 0.5           |
$T_{s2}$          | [s]    | `Ts2`    | First regulator lead time constant    | 0.0           |
$T_{s3}$          | [s]    | `Ts3`    | First regulator lag time constant     | 3.55          |
$a$               | [-]    | `a`      | First regulator lead gain             | 1.0           | Must be 1
$b$               | [-]    | `b`      | First regulator lag gain              | 1.0           | Must be 1
$T_{s4}$          | [s]    | `Ts4`    | Second regulator lead time constant   | 0.05          |
$T_{s5}$          | [s]    | `Ts5`    | Second regulator lag time constant    | 0.05          |
$K_\mathrm{SVS}$  | [p.u.] | `Ksvs`   | Regulator gain                        | 150.0         |
$K_\mathrm{SD}$   | [p.u.] | `Ksd`    | Discontinuous control gain            | 0.0           |
$B^{\max}$        | [p.u.] | `Bmax`   | Maximum susceptance                   | 1.0           |
$B_p^{\max}$      | [p.u.] | `Bpmax`  | Maximum controlled susceptance        | 1.0           |
$B_p^{\min}$      | [p.u.] | `Bpmin`  | Minimum controlled susceptance        | -0.5          |
$B^{\min}$        | [p.u.] | `Bmin`   | Minimum susceptance                   | -0.5          |
$T_{s6}$          | [s]    | `Ts6`    | Firing control time constant          | 0.03          |
$D_V$             | [p.u.] | `Dv`     | Fast override threshold               | 0.05          | 0 derives the thresholds from the susceptance limits
$X_C$             | [p.u.] | `Xc`     | Line drop compensating reactance      | 0.0           |
$T_C$             | [s]    | `Tc`     | Voltage transducer lead time constant | 0.0           |
$T_\mathrm{d}$    | [s]    | `Tdelay` | Controller delay                      | 0.0           | Must be 0

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_{s1}, T_{s3}, T_{s5}, T_{s6}\} \\
  S^\mathrm{base} &> 0 \\
  T_{s2}, T_{s4}, D_V, T_C, T_\mathrm{d} &\ge 0 \\
  K_\mathrm{SVS} &> 0 \\
  B_p^{\min} &< B_p^{\max} \\
  B^{\min} &< B^{\max} \\
  B_p^{\min} &< 0 < B_p^{\max} \quad D_V = 0 \\
  V_e^{\max} &> 0 \\
  a &= b = 1 \\
  T_\mathrm{d} &= 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  (D_V^{\min}, D_V^{\max}) &= \begin{cases} (-D_V, D_V) & D_V > 0 \\
  \left(\dfrac{B_p^{\min}}{K_\mathrm{SVS}}, \dfrac{B_p^{\max}}{K_\mathrm{SVS}}\right) & D_V = 0 \end{cases}
\end{aligned}
```

## Model Ports

Name      | Port   | Init  | Description
----------|--------|-------|--------------------------------------
`bus`     | Bus    | Known | Terminal bus voltage
`vref`    | Input  | Known | Voltage-control reference
`vs`      | Input  | Known | Auxiliary voltage signal
`ir`      | Output | Known | Terminal current, real component
`ii`      | Output | Known | Terminal current, imaginary component
`qbranch` | Output | Known | Reactive power into the bus

## Model Variables

### Internal Variables

#### Differential

Symbol           | Units  | Description              | Note
-----------------|--------|--------------------------|---------------------------------------------
$x_1$            | [p.u.] | Voltage transducer state | State 1 in Fig. 1
$x_2$            | [p.u.] | First regulator state    | State 2 in Fig. 1 scaled by $K_\mathrm{SVS}$
$x_3$            | [p.u.] | Second regulator state   | State 3 in Fig. 1 scaled by $K_\mathrm{SVS}$
$B_\mathrm{svs}$ | [p.u.] | Controlled susceptance   | State 4 in Fig. 1; component base

#### Algebraic

Symbol          | Units  | Description                           | Note
----------------|--------|---------------------------------------|-----------------------------------------
$B_R$           | [p.u.] | Regulator output                      | Component base
$I_r$           | [p.u.] | Terminal current, real component      | System base; published through `ir`
$I_i$           | [p.u.] | Terminal current, imaginary component | System base; published through `ii`
$Q^\mathrm{br}$ | [p.u.] | Reactive power into the bus           | System base; published through `qbranch`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                           | Note
-----------------|--------|---------------------------------------|-------------------
$V_r$            | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$            | [p.u.] | Terminal voltage, imaginary component | Bus input
$V_\mathrm{ref}$ | [p.u.] | Voltage-control reference             | Signal port `vref`
$V_S$            | [p.u.] | Auxiliary voltage signal              | Signal port `vs`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag), [`sigmoid`](../../../../CommonMath.md#logistic-function).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_\mathrm{in} &= E_C - X_C E_C B_\mathrm{svs} \\
  e_V &= V_\mathrm{ref} - \text{leadlag}(V_\mathrm{in}, x_1; T_C, T_{s1}) \\
  y_e &= \text{clamp}(K_\mathrm{SVS}(e_V + V_S);\, -K_\mathrm{SVS} V_e^{\max}, K_\mathrm{SVS} V_e^{\max}) \\
  y_1 &= \text{leadlag}(y_e, x_2; T_{s2}, T_{s3}) \\
  s^{\max} &= \text{sigmoid}(K_\mathrm{SVS}(e_V - D_V^{\max})) \\
  s^{\min} &= \text{sigmoid}(K_\mathrm{SVS}(D_V^{\min} - e_V)) \\
  B_R' &= B_R + s^{\max}\left[B_p^{\max} + K_\mathrm{SD}(e_V - D_V) - B_R\right] + s^{\min}(B_p^{\min} - B_R)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_1 + \dfrac{1}{T_{s1}}(V_\mathrm{in} - x_1) \\
  0 &= -\dot{x}_2 + \dfrac{1}{T_{s3}}(y_e - x_2) \\
  0 &= -\dot{x}_3 + \dfrac{1}{T_{s5}}(y_1 - x_3) \\
  0 &= -\dot{B}_\mathrm{svs} + \text{antiwindup}\left(B_\mathrm{svs}, \dfrac{1}{T_{s6}}(B_R' - B_\mathrm{svs});\, B^{\min}, B^{\max}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -B_R + \text{leadlag}(y_1, x_3; T_{s4}, T_{s5}) \\
  0 &= -k_\mathrm{base} I_r + V_i B_\mathrm{svs} \\
  0 &= -k_\mathrm{base} I_i - V_r B_\mathrm{svs} \\
  0 &= -Q^\mathrm{br} + V_i I_r - V_r I_i
\end{aligned}
```

### External Equations

```math
\begin{aligned}
  \Delta I_r^\mathrm{bus} &+= I_r \\
  \Delta I_i^\mathrm{bus} &+= I_i
\end{aligned}
```

## Initialization

### Initial Values

Symbol           | Units  | JSON         | Description                                                    | Default
-----------------|--------|--------------|----------------------------------------------------------------|--------
$I_r$            | [p.u.] | `ir`         | Initial real terminal current into the bus on system base      |
$I_i$            | [p.u.] | `ii`         | Initial imaginary terminal current into the bus on system base |
                 | -      | `in_service` | Initial service status                                         | `true`
$Q^\mathrm{br}$  | [p.u.] | `qbranch`    | Reactive power into the bus                                    |
$V_S$            | [p.u.] | `vs`         | Auxiliary voltage signal                                       | 0.0
$V_\mathrm{ref}$ | [p.u.] | `vref`       | Voltage-control reference                                      | 0.0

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
  B_\mathrm{svs} &\leftarrow \dfrac{k_\mathrm{base} Q^\mathrm{br}}{E_C^2} \\
  V_\mathrm{in} &\leftarrow E_C - X_C E_C B_\mathrm{svs} \\
  x_1 &\leftarrow V_\mathrm{in} \\
  e_V &\leftarrow V_\mathrm{ref} - x_1 \\
  y_e &\leftarrow \text{clamp}(K_\mathrm{SVS}(e_V + V_S);\, -K_\mathrm{SVS} V_e^{\max}, K_\mathrm{SVS} V_e^{\max}) \\
  x_2 &\leftarrow y_e \\
  y_1 &\leftarrow x_2 \\
  x_3 &\leftarrow y_1 \\
  B_R &\leftarrow x_3
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|----------------------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | System base
`q`     | [p.u.] | Reactive power into the bus           | $Q^\mathrm{br}$ (system base)
`b`     | [p.u.] | Controlled susceptance                | $B_\mathrm{svs}$ (component base)
