# SVCWSC

SVCWSC is the WSCC static var compensator with a two-stage voltage regulator, a
fast override, and a supplementary stabilizer with two input signals.

## Notes

- The device injects reactive current only. A positive susceptance supplies
  reactive power to the bus.
- The inputs `vsi1` and `vsi2` replace the signal codes `J1` and `J2`.
- The voltage clamp has no release delay or hysteresis: `V2vcl` must equal
  `V1vcl` and `Tdvcl` must be 0. The clamp is off with `V1vcl` = 0.
- The delayed switched shunt is not modeled: `Bshunt` must be 0, and `Dv2` and
  `Tdelay` are not parameters.
- Fig. 1 does not define the fast override. The model uses the rule of
  [CSVGN5](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Machine%20Model%20CSVGN5.htm).

## Block Diagram

![SVCWSC converter block diagram](../../../../../docs/Figures/PhasorDynamics/SVCWSC/diagram.png)

Figure 1: SVCWSC converter model. Figure courtesy of the
[PowerWorld SVCWSC model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Machine%20Model%20SVCWSC.htm).

## Model Parameters

Symbol                  | Units     | JSON      | Description                               | Typical Value | Note
------------------------|-----------|-----------|-------------------------------------------|---------------|-----------------------------------------------------
$S^\mathrm{base}$       | [MVA]     | `mva`     | Component power base                      | 100.0         |
$T_{s1}$                | [s]       | `Ts1`     | Voltage transducer lag time constant      | 0.02          |
$V_e^{\max}$            | [p.u.]    | `Vemax`   | Maximum error signal                      | 0.5           |
$V_e^{\min}$            | [p.u.]    | `Vemin`   | Minimum error signal                      | -0.5          |
$T_{s2}$                | [s]       | `Ts2`     | First regulator lead time constant        | 0.0           |
$T_{s3}$                | [s]       | `Ts3`     | First regulator lag time constant         | 3.55          |
$T_{s4}$                | [s]       | `Ts4`     | Second regulator lead time constant       | 0.0           |
$T_{s5}$                | [s]       | `Ts5`     | Second regulator lag time constant        | 0.0           |
$K_\mathrm{SVS}$        | [p.u.]    | `Ksvs`    | Regulator gain                            | 150.0         |
$K_\mathrm{SD}$         | [p.u.]    | `Ksd`     | Discontinuous control gain                | 0.0           |
$B^{\max}$              | [p.u.]    | `Bmax`    | Maximum susceptance                       | 1.0           |
$B_p^{\max}$            | [p.u.]    | `Bpmax`   | Maximum controlled susceptance            | 1.0           |
$B_p^{\min}$            | [p.u.]    | `Bpmin`   | Minimum controlled susceptance            | -0.5          |
$B^{\min}$              | [p.u.]    | `Bmin`    | Minimum susceptance                       | -0.5          |
$T_{s6}$                | [s]       | `Ts6`     | Firing control time constant              | 0.03          |
$D_V$                   | [p.u.]    | `Dv`      | Fast override threshold                   | 0.0           | 0 derives the thresholds from the susceptance limits
$V_1^{\max}$            | [p.u.]    | `V1max`   | Maximum first regulator output            | 0.5           |
$V_1^{\min}$            | [p.u.]    | `V1min`   | Minimum first regulator output            | -0.5          |
$V_2^{\max}$            | [p.u.]    | `V2max`   | Maximum second regulator output           | 0.5           |
$V_2^{\min}$            | [p.u.]    | `V2min`   | Minimum second regulator output           | -0.5          |
$X_C$                   | [p.u.]    | `Xc`      | Line drop compensating reactance          | 0.0           |
$T_C$                   | [s]       | `Tc`      | Voltage transducer lead time constant     | 0.0           |
$B_\mathrm{sh}$         | [p.u.]    | `Bshunt`  | Switched shunt susceptance                | 0.0           | Must be 0
$B_\mathrm{bias}$       | [p.u.]    | `Bias`    | Constant shunt susceptance                | 0.0           |
$K_{s1}$                | [p.u.]    | `Ks1`     | First stabilizer input gain               | 0.0           |
$T_{s7}$                | [s]       | `Ts7`     | First stabilizer input lag time constant  | 0.02          |
$T_{s8}$                | [s]       | `Ts8`     | First stabilizer lead time constant       | 0.1           |
$T_{s9}$                | [s]       | `Ts9`     | First stabilizer lag time constant        | 0.1           |
$T_{s13}$               | [s]       | `Ts13`    | Washout numerator time constant           | 5.0           |
$T_{s14}$               | [s]       | `Ts14`    | Washout denominator time constant         | 5.0           |
$K_{s3}$                | [p.u.]    | `Ks3`     | Stabilizer output gain                    | 1.0           |
$V_\mathrm{scs}^{\max}$ | [p.u.]    | `Vscsmax` | Maximum stabilizer output                 | 0.1           |
$K_{s2}$                | [p.u.]    | `Ks2`     | Second stabilizer input gain              | 0.0           |
$T_{s10}$               | [s]       | `Ts10`    | Second stabilizer input lag time constant | 0.02          |
$T_{s11}$               | [s]       | `Ts11`    | Second stabilizer lead time constant      | 0.1           |
$T_{s12}$               | [s]       | `Ts12`    | Second stabilizer lag time constant       | 0.1           |
$b$                     | [integer] | `b`       | Regulator selector                        | 1             | 0 integral; 1 proportional
$V_{1\mathrm{vcl}}$     | [p.u.]    | `V1vcl`   | Voltage clamp initiation voltage          | 0.0           |
$V_{2\mathrm{vcl}}$     | [p.u.]    | `V2vcl`   | Voltage clamp release voltage             | 0.0           | Must equal $V_{1\mathrm{vcl}}$
$T_\mathrm{dvcl}$       | [s]       | `Tdvcl`   | Voltage clamp release time                | 0.0           | Must be 0

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_{s1}, T_{s3}, T_{s5}, T_{s6}, T_{s7}, T_{s9}, T_{s14}, T_{s10}, T_{s12}\} \\
  S^\mathrm{base} &> 0 \\
  T_{s2}, T_{s4}, D_V, T_C, T_{s8}, T_{s13}, V_\mathrm{scs}^{\max}, T_{s11}, V_{1\mathrm{vcl}}, V_{2\mathrm{vcl}}, T_\mathrm{dvcl} &\ge 0 \\
  K_\mathrm{SVS} &> 0 \\
  V_e^{\min} &< V_e^{\max} \\
  V_1^{\min} &< V_1^{\max} \\
  V_2^{\min} &< V_2^{\max} \\
  B_p^{\min} &< B_p^{\max} \\
  B^{\min} &< B^{\max} \\
  b &\in \{0, 1\} \\
  V_e^{\min}, V_1^{\min} &< 0 < V_e^{\max}, V_1^{\max} \quad b = 0 \\
  B_\mathrm{sh} &= 0 \\
  V_{2\mathrm{vcl}} &= V_{1\mathrm{vcl}} \\
  T_\mathrm{dvcl} &= 0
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
`vs`      | Input  | Known | External stabilizer signal
`vsi1`    | Input  | Known | First stabilizer input
`vsi2`    | Input  | Known | Second stabilizer input
`ir`      | Output | Known | Terminal current, real component
`ii`      | Output | Known | Terminal current, imaginary component
`qbranch` | Output | Known | Reactive power into the bus

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description                       | Note
-------|--------|-----------------------------------|---------------------------------------------
$x_1$  | [p.u.] | Voltage transducer state          | State 1 in Fig. 1
$x_2$  | [p.u.] | First regulator state             | State 2 in Fig. 1 scaled by $K_\mathrm{SVS}$
$x_3$  | [p.u.] | Second regulator state            | State 3 in Fig. 1 scaled by $K_\mathrm{SVS}$
$x_4$  | [p.u.] | Firing control state              | State 4 in Fig. 1; component base
$x_5$  | [p.u.] | First stabilizer input lag state  | State 5 in Fig. 1
$x_6$  | [p.u.] | First stabilizer lead-lag state   | State 6 in Fig. 1
$x_7$  | [p.u.] | Second stabilizer input lag state | State 7 in Fig. 1
$x_8$  | [p.u.] | Second stabilizer lead-lag state  | State 8 in Fig. 1
$x_9$  | [p.u.] | Washout state                     | State 9 in Fig. 1

#### Algebraic

Symbol           | Units  | Description                           | Note
-----------------|--------|---------------------------------------|-----------------------------------------
$e_V$            | [p.u.] | Voltage error                         |
$V_\mathrm{scs}$ | [p.u.] | Stabilizer output                     |
$B_R$            | [p.u.] | Regulator output                      | Component base
$B_\mathrm{svs}$ | [p.u.] | Controlled susceptance                | Component base
$I_r$            | [p.u.] | Terminal current, real component      | System base; published through `ir`
$I_i$            | [p.u.] | Terminal current, imaginary component | System base; published through `ii`
$Q^\mathrm{br}$  | [p.u.] | Reactive power into the bus           | System base; published through `qbranch`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                           | Note
-----------------|--------|---------------------------------------|-------------------
$V_r$            | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$            | [p.u.] | Terminal voltage, imaginary component | Bus input
$V_\mathrm{ref}$ | [p.u.] | Voltage-control reference             | Signal port `vref`
$V_S$            | [p.u.] | External stabilizer signal            | Signal port `vs`
$V_\mathrm{SI1}$ | [p.u.] | First stabilizer input                | Signal port `vsi1`
$V_\mathrm{SI2}$ | [p.u.] | Second stabilizer input               | Signal port `vsi2`

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum), [`sigmoid`](../../../../CommonMath.md#logistic-function).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V_\mathrm{in} &= E_C - X_C E_C B_\mathrm{svs} \\
  V_\mathrm{st} &= \text{leadlag}(x_5, x_6; T_{s8}, T_{s9}) + \text{leadlag}(x_7, x_8; T_{s11}, T_{s12}) \\
  y_e &= \text{clamp}(K_\mathrm{SVS}(e_V + V_\mathrm{scs} + V_S);\, K_\mathrm{SVS} V_e^{\min}, K_\mathrm{SVS} V_e^{\max}) \\
  y_1 &= \text{clamp}(\text{leadlag}(y_e, x_2; T_{s2}, T_{s3});\, K_\mathrm{SVS} V_1^{\min}, K_\mathrm{SVS} V_1^{\max}) \\
  K_\mathrm{vc} &= \text{above}(E_C;\, V_{1\mathrm{vcl}}) \\
  f_3 &= \dfrac{1}{T_{s5}}(y_1 - b x_3) \\
  s^{\max} &= \text{sigmoid}(K_\mathrm{SVS}(e_V - D_V^{\max})) \\
  s^{\min} &= \text{sigmoid}(K_\mathrm{SVS}(D_V^{\min} - e_V)) \\
  B_R' &= B_R + s^{\max}\left[B_p^{\max} + K_\mathrm{SD}(e_V - D_V^{\max}) - B_R\right] + s^{\min}(B_p^{\min} - B_R)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_1 + \dfrac{1}{T_{s1}}(V_\mathrm{in} - x_1) \\
  0 &= -\dot{x}_2 + \dfrac{1}{T_{s3}}(y_e - x_2) \\
  0 &= -\dot{x}_3 + \text{min}\left(\text{max}\left(f_3, \dfrac{1}{\epsilon_T}(K_\mathrm{vc} K_\mathrm{SVS} V_2^{\min} - x_3)\right), \dfrac{1}{\epsilon_T}(K_\mathrm{vc} K_\mathrm{SVS} V_2^{\max} - x_3)\right) \\
  0 &= -\dot{x}_4 + \text{antiwindup}\left(x_4, \dfrac{1}{T_{s6}}(B_R' - x_4);\, B^{\min}, B^{\max}\right) \\
  0 &= -\dot{x}_5 + \dfrac{1}{T_{s7}}(K_{s1} V_\mathrm{SI1} - x_5) \\
  0 &= -\dot{x}_6 + \dfrac{1}{T_{s9}}(x_5 - x_6) \\
  0 &= -\dot{x}_7 + \dfrac{1}{T_{s10}}(K_{s2} V_\mathrm{SI2} - x_7) \\
  0 &= -\dot{x}_8 + \dfrac{1}{T_{s12}}(x_7 - x_8) \\
  0 &= -\dot{x}_9 + \dfrac{1}{T_{s14}}(V_\mathrm{st} - x_9)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + V_\mathrm{ref} - \text{leadlag}(V_\mathrm{in}, x_1; T_C, T_{s1}) \\
  0 &= -V_\mathrm{scs} + \dfrac{1}{K_\mathrm{SVS}}\,\text{clamp}\left(\dfrac{K_\mathrm{SVS} K_{s3} T_{s13}}{T_{s14}}(V_\mathrm{st} - x_9);\, -K_\mathrm{SVS} V_\mathrm{scs}^{\max}, K_\mathrm{SVS} V_\mathrm{scs}^{\max}\right) \\
  0 &= -B_R + \text{clamp}(x_3 + T_{s4} f_3;\, K_\mathrm{vc} K_\mathrm{SVS} V_2^{\min}, K_\mathrm{vc} K_\mathrm{SVS} V_2^{\max}) \\
  0 &= -B_\mathrm{svs} + \text{clamp}(x_4;\, B^{\min}, B^{\max}) \\
  0 &= -k_\mathrm{base} I_r + V_i(B_\mathrm{svs} + B_\mathrm{bias}) \\
  0 &= -k_\mathrm{base} I_i - V_r(B_\mathrm{svs} + B_\mathrm{bias}) \\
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
$V_S$            | [p.u.] | `vs`         | External stabilizer signal                                     | 0.0
$V_\mathrm{SI1}$ | [p.u.] | `vsi1`       | First stabilizer input                                         | 0.0
$V_\mathrm{SI2}$ | [p.u.] | `vsi2`       | Second stabilizer input                                        | 0.0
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
  B_\mathrm{svs} &\leftarrow \dfrac{k_\mathrm{base}Q^\mathrm{br}}{E_C^2} - B_\mathrm{bias} \\
  x_4 &\leftarrow B_\mathrm{SVS} \\
  V_\mathrm{in} &\leftarrow E_C - X_C E_C B_\mathrm{svs} \\
  x_1 &\leftarrow V_\mathrm{in} \\
  x_5 &\leftarrow K_{s1} V_\mathrm{SI1} \\
  x_6 &\leftarrow x_5 \\
  x_7 &\leftarrow K_{s2} V_\mathrm{SI2} \\
  x_8 &\leftarrow x_7 \\
  V_\mathrm{st} &\leftarrow x_6 + x_8 \\
  x_9 &\leftarrow V_\mathrm{st} \\
  V_\mathrm{scs} &\leftarrow 0 \\
  e_V &\leftarrow V_\mathrm{ref} - x_1 \\
  y_e &\leftarrow \text{clamp}(K_\mathrm{SVS}(e_V + V_\mathrm{scs} + V_S);\, K_\mathrm{SVS} V_e^{\min}, K_\mathrm{SVS} V_e^{\max}) \\
  x_2 &\leftarrow y_e \\
  y_1 &\leftarrow \text{clamp}(x_2;\, K_\mathrm{SVS} V_1^{\min}, K_\mathrm{SVS} V_1^{\max}) \\
  x_3 &\leftarrow \begin{cases} y_1 & b = 1 \\ x_4 & b = 0 \end{cases} \\
  K_\mathrm{vc} &\leftarrow \text{above}(E_C;\, V_{1\mathrm{vcl}}) \\
  B_R &\leftarrow \text{clamp}(x_3;\, K_\mathrm{vc} K_\mathrm{SVS} V_2^{\min}, K_\mathrm{vc} K_\mathrm{SVS} V_2^{\max})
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
