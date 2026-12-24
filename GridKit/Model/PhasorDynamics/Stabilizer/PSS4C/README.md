# PSS4C

PSS4C is the IEEE 421.5-2016 multi-band stabilizer. The very low, low, and
intermediate bands act on the machine speed and the high band on the electrical
power, each through a pair of differential filters.

## Notes

- States 1 and 20 to 32 belong to the transducers and notch filters, which the
  PowerWorld reference shows in a separate diagram.
- The power transducer is $G_H s^2 / (A_H s^2 + B_H s + G_H)$ with $G_H = 80$,
  as in PSS4B.
- The machine inertia is not visible to the model, so a zero `H` is rejected.
- A notch filter with zero bandwidth passes its input.

## Block Diagram

![PSS4C stabilizer block diagram](../../../../../docs/Figures/PhasorDynamics/PSS4C/diagram.png)

Figure 1: PSS4C stabilizer model. Figure courtesy of the
[PowerWorld PSS4C model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Stabilizer%20PSS4C.htm).

## Model Parameters

Symbol                 | Units   | JSON     | Description                                          | Typical Value | Note
-----------------------|---------|----------|------------------------------------------------------|---------------|-----
$S^\mathrm{mach}$      | [MVA]   | `mva`    | Machine power base                                   | 100.0         |
$C_\mathrm{LI}$        | [s^2]   | `CLI`    | Speed transducer numerator coefficient               | 0.0           |
$D_\mathrm{LI}$        | [s]     | `DLI`    | Speed transducer numerator coefficient               | 0.001759      |
$A_\mathrm{LI}$        | [s^2]   | `ALI`    | Speed transducer denominator coefficient             | 0.00012739    |
$B_\mathrm{LI}$        | [s]     | `BLI`    | Speed transducer denominator coefficient             | 0.017823      |
$B_\mathrm{LI1}$       | [rad/s] | `BWLI1`  | First low-band notch filter bandwidth                | 0.0           |
$\omega_\mathrm{LI1}$  | [rad/s] | `WLI1`   | First low-band notch filter frequency                | 0.0           |
$B_\mathrm{LI2}$       | [rad/s] | `BWLI2`  | Second low-band notch filter bandwidth               | 0.0           |
$\omega_\mathrm{LI2}$  | [rad/s] | `WLI2`   | Second low-band notch filter frequency               | 0.0           |
$T_H$                  | [s]     | `TH`     | Power transducer lag time constant                   | 1.0           |
$A_H$                  | [s^2]   | `AH`     | Power transducer denominator coefficient             | 1.0           |
$B_H$                  | [s]     | `BH`     | Power transducer denominator coefficient             | 81.0          |
$H$                    | [s]     | `H`      | Inertia constant of the power path lag               | 3.5           |
$B_\mathrm{H1}$        | [rad/s] | `BWH1`   | First high-band notch filter bandwidth               | 0.0           |
$\omega_\mathrm{H1}$   | [rad/s] | `WH1`    | First high-band notch filter frequency               | 0.0           |
$B_\mathrm{H2}$        | [rad/s] | `BWH2`   | Second high-band notch filter bandwidth              | 0.0           |
$\omega_\mathrm{H2}$   | [rad/s] | `WH2`    | Second high-band notch filter frequency              | 0.0           |
$K_{L1}$               | [p.u.]  | `KL1`    | Low band first branch gain                           | 66.0          |
$K_{L11}$              | [p.u.]  | `KL11`   | Low band first branch lead-lag coefficient           | 1.0           |
$T_{L1}$               | [s]     | `TL1`    | Low band numerator time constant 1                   | 1.73          |
$T_{L2}$               | [s]     | `TL2`    | Low band denominator time constant 2                 | 2.075         |
$T_{L3}$               | [s]     | `TL3`    | Low band numerator time constant 3                   | 0.0           |
$T_{L4}$               | [s]     | `TL4`    | Low band denominator time constant 4                 | 0.0           |
$T_{L5}$               | [s]     | `TL5`    | Low band numerator time constant 5                   | 0.0           |
$T_{L6}$               | [s]     | `TL6`    | Low band denominator time constant 6                 | 0.0           |
$K_{L2}$               | [p.u.]  | `KL2`    | Low band second branch gain                          | 66.0          |
$K_{L17}$              | [p.u.]  | `KL17`   | Low band second branch lead-lag coefficient          | 1.0           |
$T_{L7}$               | [s]     | `TL7`    | Low band numerator time constant 7                   | 2.075         |
$T_{L8}$               | [s]     | `TL8`    | Low band denominator time constant 8                 | 2.491         |
$T_{L9}$               | [s]     | `TL9`    | Low band numerator time constant 9                   | 0.0           |
$T_{L10}$              | [s]     | `TL10`   | Low band denominator time constant 10                | 0.0           |
$T_{L11}$              | [s]     | `TL11`   | Low band numerator time constant 11                  | 0.0           |
$T_{L12}$              | [s]     | `TL12`   | Low band denominator time constant 12                | 0.0           |
$K_L$                  | [p.u.]  | `KL`     | Low band gain                                        | 7.5           |
$V_L^{\max}$           | [p.u.]  | `VLmax`  | Low band upper limit                                 | 0.075         |
$V_L^{\min}$           | [p.u.]  | `VLmin`  | Low band lower limit                                 | -0.075        |
$K_{I1}$               | [p.u.]  | `KI1`    | Intermediate band first branch gain                  | 66.0          |
$K_{I11}$              | [p.u.]  | `KI11`   | Intermediate band first branch lead-lag coefficient  | 1.0           |
$T_{I1}$               | [s]     | `TI1`    | Intermediate band numerator time constant 1          | 0.173         |
$T_{I2}$               | [s]     | `TI2`    | Intermediate band denominator time constant 2        | 0.2075        |
$T_{I3}$               | [s]     | `TI3`    | Intermediate band numerator time constant 3          | 0.0           |
$T_{I4}$               | [s]     | `TI4`    | Intermediate band denominator time constant 4        | 0.0           |
$T_{I5}$               | [s]     | `TI5`    | Intermediate band numerator time constant 5          | 0.0           |
$T_{I6}$               | [s]     | `TI6`    | Intermediate band denominator time constant 6        | 0.0           |
$K_{I2}$               | [p.u.]  | `KI2`    | Intermediate band second branch gain                 | 66.0          |
$K_{I17}$              | [p.u.]  | `KI17`   | Intermediate band second branch lead-lag coefficient | 1.0           |
$T_{I7}$               | [s]     | `TI7`    | Intermediate band numerator time constant 7          | 0.2075        |
$T_{I8}$               | [s]     | `TI8`    | Intermediate band denominator time constant 8        | 0.2491        |
$T_{I9}$               | [s]     | `TI9`    | Intermediate band numerator time constant 9          | 0.0           |
$T_{I10}$              | [s]     | `TI10`   | Intermediate band denominator time constant 10       | 0.0           |
$T_{I11}$              | [s]     | `TI11`   | Intermediate band numerator time constant 11         | 0.0           |
$T_{I12}$              | [s]     | `TI12`   | Intermediate band denominator time constant 12       | 0.0           |
$K_I$                  | [p.u.]  | `KI`     | Intermediate band gain                               | 30.0          |
$V_I^{\max}$           | [p.u.]  | `VImax`  | Intermediate band upper limit                        | 0.6           |
$V_I^{\min}$           | [p.u.]  | `VImin`  | Intermediate band lower limit                        | -0.6          |
$K_{H1}$               | [p.u.]  | `KH1`    | High band first branch gain                          | 66.0          |
$K_{H11}$              | [p.u.]  | `KH11`   | High band first branch lead-lag coefficient          | 1.0           |
$T_{H1}$               | [s]     | `TH1`    | High band numerator time constant 1                  | 0.01513       |
$T_{H2}$               | [s]     | `TH2`    | High band denominator time constant 2                | 0.01816       |
$T_{H3}$               | [s]     | `TH3`    | High band numerator time constant 3                  | 0.0           |
$T_{H4}$               | [s]     | `TH4`    | High band denominator time constant 4                | 0.0           |
$T_{H5}$               | [s]     | `TH5`    | High band numerator time constant 5                  | 0.0           |
$T_{H6}$               | [s]     | `TH6`    | High band denominator time constant 6                | 0.0           |
$K_{H2}$               | [p.u.]  | `KH2`    | High band second branch gain                         | 66.0          |
$K_{H17}$              | [p.u.]  | `KH17`   | High band second branch lead-lag coefficient         | 1.0           |
$T_{H7}$               | [s]     | `TH7`    | High band numerator time constant 7                  | 0.01816       |
$T_{H8}$               | [s]     | `TH8`    | High band denominator time constant 8                | 0.02179       |
$T_{H9}$               | [s]     | `TH9`    | High band numerator time constant 9                  | 0.0           |
$T_{H10}$              | [s]     | `TH10`   | High band denominator time constant 10               | 0.0           |
$T_{H11}$              | [s]     | `TH11`   | High band numerator time constant 11                 | 0.0           |
$T_{H12}$              | [s]     | `TH12`   | High band denominator time constant 12               | 0.0           |
$K_H$                  | [p.u.]  | `KH`     | High band gain                                       | 120.0         |
$V_H^{\max}$           | [p.u.]  | `VHmax`  | High band upper limit                                | 0.6           |
$V_H^{\min}$           | [p.u.]  | `VHmin`  | High band lower limit                                | -0.6          |
$V_\mathrm{ST}^{\max}$ | [p.u.]  | `VSTmax` | Maximum stabilizer output                            | 0.15          |
$V_\mathrm{ST}^{\min}$ | [p.u.]  | `VSTmin` | Minimum stabilizer output                            | -0.15         |
$K_{\mathrm{VL},1}$    | [p.u.]  | `KVL1`   | Very low band first branch gain                      | 66.0          |
$K_{\mathrm{VL},11}$   | [p.u.]  | `KVL11`  | Very low band first branch lead-lag coefficient      | 1.0           |
$T_{\mathrm{VL},1}$    | [s]     | `TVL1`   | Very low band numerator time constant 1              | 12.1          |
$T_{\mathrm{VL},2}$    | [s]     | `TVL2`   | Very low band denominator time constant 2            | 14.53         |
$T_{\mathrm{VL},3}$    | [s]     | `TVL3`   | Very low band numerator time constant 3              | 0.0           |
$T_{\mathrm{VL},4}$    | [s]     | `TVL4`   | Very low band denominator time constant 4            | 0.0           |
$T_{\mathrm{VL},5}$    | [s]     | `TVL5`   | Very low band numerator time constant 5              | 0.0           |
$T_{\mathrm{VL},6}$    | [s]     | `TVL6`   | Very low band denominator time constant 6            | 0.0           |
$K_{\mathrm{VL},2}$    | [p.u.]  | `KVL2`   | Very low band second branch gain                     | 66.0          |
$K_{\mathrm{VL},17}$   | [p.u.]  | `KVL17`  | Very low band second branch lead-lag coefficient     | 1.0           |
$T_{\mathrm{VL},7}$    | [s]     | `TVL7`   | Very low band numerator time constant 7              | 14.53         |
$T_{\mathrm{VL},8}$    | [s]     | `TVL8`   | Very low band denominator time constant 8            | 17.43         |
$T_{\mathrm{VL},9}$    | [s]     | `TVL9`   | Very low band numerator time constant 9              | 0.0           |
$T_{\mathrm{VL},10}$   | [s]     | `TVL10`  | Very low band denominator time constant 10           | 0.0           |
$T_{\mathrm{VL},11}$   | [s]     | `TVL11`  | Very low band numerator time constant 11             | 0.0           |
$T_{\mathrm{VL},12}$   | [s]     | `TVL12`  | Very low band denominator time constant 12           | 0.0           |
$K_\mathrm{VL}$        | [p.u.]  | `KVL`    | Very low band gain                                   | 0.5           |
$V_\mathrm{VL}^{\max}$ | [p.u.]  | `VVLmax` | Very low band upper limit                            | 0.05          |
$V_\mathrm{VL}^{\min}$ | [p.u.]  | `VVLmin` | Very low band lower limit                            | -0.05         |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_H, T_{L2}, T_{L4}, T_{L6}, T_{L8}, T_{L10}, T_{L12}, T_{I2}, T_{I4}, T_{I6}, T_{I8}, T_{I10}, T_{I12}, T_{H2}, T_{H4}, T_{H6}, T_{H8}, T_{H10}, T_{H12}, T_{\mathrm{VL},2}, T_{\mathrm{VL},4}, T_{\mathrm{VL},6}, T_{\mathrm{VL},8}, T_{\mathrm{VL},10}, T_{\mathrm{VL},12}\} \\
  S^\mathrm{mach} &> 0 \\
  B_\mathrm{LI1}, \omega_\mathrm{LI1}, B_\mathrm{LI2}, \omega_\mathrm{LI2}, B_\mathrm{H1}, \omega_\mathrm{H1}, B_\mathrm{H2}, \omega_\mathrm{H2}, T_{L1}, T_{L3}, T_{L5}, T_{L7}, T_{L9}, T_{L11}, T_{I1}, T_{I3}, T_{I5}, T_{I7}, T_{I9}, T_{I11}, T_{H1}, T_{H3}, T_{H5}, T_{H7}, T_{H9}, T_{H11}, T_{\mathrm{VL},1}, T_{\mathrm{VL},3}, T_{\mathrm{VL},5}, T_{\mathrm{VL},7}, T_{\mathrm{VL},9}, T_{\mathrm{VL},11} &\ge 0 \\
  H &> 0 \\
  A_\mathrm{LI}, B_\mathrm{LI} &> 0 \\
  A_H, B_H &> 0 \\
  \omega_n &> 0 \quad \text{if } B_n > 0, \; n \in \{\mathrm{LI1}, \mathrm{LI2}, \mathrm{H1}, \mathrm{H2}\} \\
  V_L^{\min} &\le 0 \le V_L^{\max} \\
  V_I^{\min} &\le 0 \le V_I^{\max} \\
  V_H^{\min} &\le 0 \le V_H^{\max} \\
  V_\mathrm{VL}^{\min} &\le 0 \le V_\mathrm{VL}^{\max} \\
  V_\mathrm{ST}^{\min} &\le 0 \le V_\mathrm{ST}^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{mach}} \\
  G_H &= 80 \\
  s_n &= \begin{cases} 1 & B_n > 0 \\
  0 & B_n = 0 \end{cases} \quad n \in \{\mathrm{LI1}, \mathrm{LI2}, \mathrm{H1}, \mathrm{H2}\}
\end{aligned}
```

## Model Ports

Name     | Port   | Init  | Description
---------|--------|-------|-----------------------------------
`speed`  | Input  | Known | Machine speed deviation; required
`pelec`  | Input  | Known | Machine electrical power; required
`output` | Output | Known | Limited stabilizer signal

## Model Variables

### Internal Variables

#### Differential

Symbol   | Units    | Description                                      | Note
---------|----------|--------------------------------------------------|------------------------------------------
$x_1$    | [p.u.]   | Power path lag state                             | State 1 of the reference
$x_2$    | [p.u.]   | Low band first branch lead-lag state 1           | State 2 in Fig. 1
$x_3$    | [p.u.]   | Low band first branch lead-lag state 2           | State 3 in Fig. 1
$x_4$    | [p.u.]   | Low band first branch lead-lag state 3           | State 4 in Fig. 1
$x_5$    | [p.u.]   | Low band second branch lead-lag state 1          | State 5 in Fig. 1
$x_6$    | [p.u.]   | Low band second branch lead-lag state 2          | State 6 in Fig. 1
$x_7$    | [p.u.]   | Low band second branch lead-lag state 3          | State 7 in Fig. 1
$x_8$    | [p.u.]   | Intermediate band first branch lead-lag state 1  | State 8 in Fig. 1
$x_9$    | [p.u.]   | Intermediate band first branch lead-lag state 2  | State 9 in Fig. 1
$x_{10}$ | [p.u.]   | Intermediate band first branch lead-lag state 3  | State 10 in Fig. 1
$x_{11}$ | [p.u.]   | Intermediate band second branch lead-lag state 1 | State 11 in Fig. 1
$x_{12}$ | [p.u.]   | Intermediate band second branch lead-lag state 2 | State 12 in Fig. 1
$x_{13}$ | [p.u.]   | Intermediate band second branch lead-lag state 3 | State 13 in Fig. 1
$x_{14}$ | [p.u.]   | High band first branch lead-lag state 1          | State 14 in Fig. 1
$x_{15}$ | [p.u.]   | High band first branch lead-lag state 2          | State 15 in Fig. 1
$x_{16}$ | [p.u.]   | High band first branch lead-lag state 3          | State 16 in Fig. 1
$x_{17}$ | [p.u.]   | High band second branch lead-lag state 1         | State 17 in Fig. 1
$x_{18}$ | [p.u.]   | High band second branch lead-lag state 2         | State 18 in Fig. 1
$x_{19}$ | [p.u.]   | High band second branch lead-lag state 3         | State 19 in Fig. 1
$x_{20}$ | [p.u./s] | Speed transducer rate                            | State 20 of the reference
$x_{21}$ | [p.u.]   | Speed transducer state                           | State 21 of the reference
$x_{22}$ | [p.u./s] | First low-band notch internal state              | State 22 of the reference
$x_{23}$ | [p.u.]   | First low-band notch component                   | State 23 of the reference
$x_{24}$ | [p.u./s] | Second low-band notch internal state             | State 24 of the reference
$x_{25}$ | [p.u.]   | Second low-band notch component                  | State 25 of the reference
$x_{26}$ | [p.u./s] | Power transducer rate                            | State 26 of the reference; component base
$x_{27}$ | [p.u.]   | Power transducer state                           | State 27 of the reference; component base
$x_{28}$ | [p.u./s] | First high-band notch internal state             | State 28 of the reference
$x_{29}$ | [p.u.]   | First high-band notch component                  | State 29 of the reference
$x_{30}$ | [p.u./s] | Second high-band notch internal state            | State 30 of the reference
$x_{31}$ | [p.u.]   | Second high-band notch component                 | State 31 of the reference
$x_{32}$ | [p.u.]   | Power transducer lag state                       | State 32 of the reference; component base
$x_{33}$ | [p.u.]   | Very low band first branch lead-lag state 1      | State 33 in Fig. 1
$x_{34}$ | [p.u.]   | Very low band first branch lead-lag state 2      | State 34 in Fig. 1
$x_{35}$ | [p.u.]   | Very low band first branch lead-lag state 3      | State 35 in Fig. 1
$x_{36}$ | [p.u.]   | Very low band second branch lead-lag state 1     | State 36 in Fig. 1
$x_{37}$ | [p.u.]   | Very low band second branch lead-lag state 2     | State 37 in Fig. 1
$x_{38}$ | [p.u.]   | Very low band second branch lead-lag state 3     | State 38 in Fig. 1

#### Algebraic

Symbol                     | Units  | Description                     | Note
---------------------------|--------|---------------------------------|---------------------------
$\Delta\omega_\mathrm{LI}$ | [p.u.] | Low and intermediate band input |
$\Delta\omega_\mathrm{H}$  | [p.u.] | High band input                 |
$V_\mathrm{ss}$            | [p.u.] | Limited stabilizer signal       | Published through `output`

### External Variables

#### Differential

None.

#### Algebraic

Symbol         | Units  | Description              | Note
---------------|--------|--------------------------|---------------------------------
$\omega$       | [p.u.] | Machine speed deviation  | Signal port `speed`
$P_\mathrm{e}$ | [p.u.] | Machine electrical power | Signal port `pelec`; system base

## Model Equations

Functions: [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  \delta_{20} &= \dfrac{1}{A_\mathrm{LI}}(\omega - x_{21} - B_\mathrm{LI} x_{20}) \\
  n_1 &= x_{21} + D_\mathrm{LI} x_{20} + C_\mathrm{LI} \delta_{20} - s_\mathrm{LI1} x_{23} \\
  \delta_{26} &= \dfrac{1}{A_H}\left[G_H(x_{32} - x_{27}) - B_H x_{26}\right] \\
  n_3 &= x_1 - s_\mathrm{H1} x_{29} \\
  v_2 &= K_{L11} x_2 + \dfrac{T_{L1}}{T_{L2}}(K_{L1} \Delta\omega_\mathrm{LI} - x_2) \\
  v_3 &= \text{leadlag}(v_2, x_3; T_{L3}, T_{L4}) \\
  v_4 &= \text{leadlag}(v_3, x_4; T_{L5}, T_{L6}) \\
  v_5 &= K_{L17} x_5 + \dfrac{T_{L7}}{T_{L8}}(K_{L2} \Delta\omega_\mathrm{LI} - x_5) \\
  v_6 &= \text{leadlag}(v_5, x_6; T_{L9}, T_{L10}) \\
  v_7 &= \text{leadlag}(v_6, x_7; T_{L11}, T_{L12}) \\
  v_8 &= K_{I11} x_8 + \dfrac{T_{I1}}{T_{I2}}(K_{I1} \Delta\omega_\mathrm{LI} - x_8) \\
  v_9 &= \text{leadlag}(v_8, x_9; T_{I3}, T_{I4}) \\
  v_{10} &= \text{leadlag}(v_9, x_{10}; T_{I5}, T_{I6}) \\
  v_{11} &= K_{I17} x_{11} + \dfrac{T_{I7}}{T_{I8}}(K_{I2} \Delta\omega_\mathrm{LI} - x_{11}) \\
  v_{12} &= \text{leadlag}(v_{11}, x_{12}; T_{I9}, T_{I10}) \\
  v_{13} &= \text{leadlag}(v_{12}, x_{13}; T_{I11}, T_{I12}) \\
  v_{14} &= K_{H11} x_{14} + \dfrac{T_{H1}}{T_{H2}}(K_{H1} \Delta\omega_\mathrm{H} - x_{14}) \\
  v_{15} &= \text{leadlag}(v_{14}, x_{15}; T_{H3}, T_{H4}) \\
  v_{16} &= \text{leadlag}(v_{15}, x_{16}; T_{H5}, T_{H6}) \\
  v_{17} &= K_{H17} x_{17} + \dfrac{T_{H7}}{T_{H8}}(K_{H2} \Delta\omega_\mathrm{H} - x_{17}) \\
  v_{18} &= \text{leadlag}(v_{17}, x_{18}; T_{H9}, T_{H10}) \\
  v_{19} &= \text{leadlag}(v_{18}, x_{19}; T_{H11}, T_{H12}) \\
  V_L &= \text{clamp}(K_L(v_4 - v_7);\, V_L^{\min}, V_L^{\max}) \\
  V_I &= \text{clamp}(K_I(v_{10} - v_{13});\, V_I^{\min}, V_I^{\max}) \\
  V_H &= \text{clamp}(K_H(v_{16} - v_{19});\, V_H^{\min}, V_H^{\max}) \\
  v_{33} &= K_{\mathrm{VL},11} x_{33} + \dfrac{T_{\mathrm{VL},1}}{T_{\mathrm{VL},2}}(K_{\mathrm{VL},1} \Delta\omega_\mathrm{LI} - x_{33}) \\
  v_{34} &= \text{leadlag}(v_{33}, x_{34}; T_{\mathrm{VL},3}, T_{\mathrm{VL},4}) \\
  v_{35} &= \text{leadlag}(v_{34}, x_{35}; T_{\mathrm{VL},5}, T_{\mathrm{VL},6}) \\
  v_{36} &= K_{\mathrm{VL},17} x_{36} + \dfrac{T_{\mathrm{VL},7}}{T_{\mathrm{VL},8}}(K_{\mathrm{VL},2} \Delta\omega_\mathrm{LI} - x_{36}) \\
  v_{37} &= \text{leadlag}(v_{36}, x_{37}; T_{\mathrm{VL},9}, T_{\mathrm{VL},10}) \\
  v_{38} &= \text{leadlag}(v_{37}, x_{38}; T_{\mathrm{VL},11}, T_{\mathrm{VL},12}) \\
  V_\mathrm{VL} &= \text{clamp}(K_\mathrm{VL}(v_{35} - v_{38});\, V_\mathrm{VL}^{\min}, V_\mathrm{VL}^{\max})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_1 + \dfrac{1}{2 H}(\delta_{26} - x_1) \\
  0 &= -\dot{x}_2 + \dfrac{1}{T_{L2}}(K_{L1} \Delta\omega_\mathrm{LI} - x_2) \\
  0 &= -\dot{x}_3 + \dfrac{1}{T_{L4}}(v_2 - x_3) \\
  0 &= -\dot{x}_4 + \dfrac{1}{T_{L6}}(v_3 - x_4) \\
  0 &= -\dot{x}_5 + \dfrac{1}{T_{L8}}(K_{L2} \Delta\omega_\mathrm{LI} - x_5) \\
  0 &= -\dot{x}_6 + \dfrac{1}{T_{L10}}(v_5 - x_6) \\
  0 &= -\dot{x}_7 + \dfrac{1}{T_{L12}}(v_6 - x_7) \\
  0 &= -\dot{x}_8 + \dfrac{1}{T_{I2}}(K_{I1} \Delta\omega_\mathrm{LI} - x_8) \\
  0 &= -\dot{x}_9 + \dfrac{1}{T_{I4}}(v_8 - x_9) \\
  0 &= -\dot{x}_{10} + \dfrac{1}{T_{I6}}(v_9 - x_{10}) \\
  0 &= -\dot{x}_{11} + \dfrac{1}{T_{I8}}(K_{I2} \Delta\omega_\mathrm{LI} - x_{11}) \\
  0 &= -\dot{x}_{12} + \dfrac{1}{T_{I10}}(v_{11} - x_{12}) \\
  0 &= -\dot{x}_{13} + \dfrac{1}{T_{I12}}(v_{12} - x_{13}) \\
  0 &= -\dot{x}_{14} + \dfrac{1}{T_{H2}}(K_{H1} \Delta\omega_\mathrm{H} - x_{14}) \\
  0 &= -\dot{x}_{15} + \dfrac{1}{T_{H4}}(v_{14} - x_{15}) \\
  0 &= -\dot{x}_{16} + \dfrac{1}{T_{H6}}(v_{15} - x_{16}) \\
  0 &= -\dot{x}_{17} + \dfrac{1}{T_{H8}}(K_{H2} \Delta\omega_\mathrm{H} - x_{17}) \\
  0 &= -\dot{x}_{18} + \dfrac{1}{T_{H10}}(v_{17} - x_{18}) \\
  0 &= -\dot{x}_{19} + \dfrac{1}{T_{H12}}(v_{18} - x_{19}) \\
  0 &= -\dot{x}_{20} + \delta_{20} \\
  0 &= -\dot{x}_{21} + x_{20} \\
  0 &= -\dot{x}_{22} + \omega_\mathrm{LI1}^2 x_{23} \\
  0 &= -\dot{x}_{23} + B_\mathrm{LI1} n_1 - x_{22} \\
  0 &= -\dot{x}_{24} + \omega_\mathrm{LI2}^2 x_{25} \\
  0 &= -\dot{x}_{25} + B_\mathrm{LI2} \Delta\omega_\mathrm{LI} - x_{24} \\
  0 &= -\dot{x}_{26} + \delta_{26} \\
  0 &= -\dot{x}_{27} + x_{26} \\
  0 &= -\dot{x}_{28} + \omega_\mathrm{H1}^2 x_{29} \\
  0 &= -\dot{x}_{29} + B_\mathrm{H1} n_3 - x_{28} \\
  0 &= -\dot{x}_{30} + \omega_\mathrm{H2}^2 x_{31} \\
  0 &= -\dot{x}_{31} + B_\mathrm{H2} \Delta\omega_\mathrm{H} - x_{30} \\
  0 &= -\dot{x}_{32} + \dfrac{1}{T_H}(-k_\mathrm{base} P_\mathrm{e} - x_{32}) \\
  0 &= -\dot{x}_{33} + \dfrac{1}{T_{\mathrm{VL},2}}(K_{\mathrm{VL},1} \Delta\omega_\mathrm{LI} - x_{33}) \\
  0 &= -\dot{x}_{34} + \dfrac{1}{T_{\mathrm{VL},4}}(v_{33} - x_{34}) \\
  0 &= -\dot{x}_{35} + \dfrac{1}{T_{\mathrm{VL},6}}(v_{34} - x_{35}) \\
  0 &= -\dot{x}_{36} + \dfrac{1}{T_{\mathrm{VL},8}}(K_{\mathrm{VL},2} \Delta\omega_\mathrm{LI} - x_{36}) \\
  0 &= -\dot{x}_{37} + \dfrac{1}{T_{\mathrm{VL},10}}(v_{36} - x_{37}) \\
  0 &= -\dot{x}_{38} + \dfrac{1}{T_{\mathrm{VL},12}}(v_{37} - x_{38})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -\Delta\omega_\mathrm{LI} + n_1 - s_\mathrm{LI2} x_{25} \\
  0 &= -\Delta\omega_\mathrm{H} + n_3 - s_\mathrm{H2} x_{31} \\
  0 &= -V_\mathrm{ss} + \text{clamp}(V_\mathrm{VL} + V_L + V_I + V_H;\, V_\mathrm{ST}^{\min}, V_\mathrm{ST}^{\max})
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol          | Units  | JSON     | Description               | Default
----------------|--------|----------|---------------------------|--------
$V_\mathrm{ss}$ | [p.u.] | `output` | Limited stabilizer signal |
$\omega$        | [p.u.] | `speed`  | Machine speed deviation   | 0.0
$P_\mathrm{e}$  | [p.u.] | `pelec`  | Machine electrical power  | 0.0

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  x_{32} &\leftarrow -k_\mathrm{base} P_\mathrm{e} \\
  x_{21} &\leftarrow \omega \\
  x_{20} &\leftarrow 0 \\
  x_{23} &\leftarrow 0 \\
  x_{25} &\leftarrow 0 \\
  \delta_{20} &\leftarrow 0 \\
  n_1 &\leftarrow x_{21} + D_\mathrm{LI} x_{20} + C_\mathrm{LI} \delta_{20} - s_\mathrm{LI1} x_{23} \\
  \Delta\omega_\mathrm{LI} &\leftarrow n_1 - s_\mathrm{LI2} x_{25} \\
  x_2 &\leftarrow K_{L1} \Delta\omega_\mathrm{LI} \\
  v_2 &\leftarrow K_{L11} x_2 + \dfrac{T_{L1}}{T_{L2}}(K_{L1} \Delta\omega_\mathrm{LI} - x_2) \\
  x_3 &\leftarrow v_2 \\
  v_3 &\leftarrow x_3 \\
  x_4 &\leftarrow v_3 \\
  x_5 &\leftarrow K_{L2} \Delta\omega_\mathrm{LI} \\
  v_5 &\leftarrow K_{L17} x_5 + \dfrac{T_{L7}}{T_{L8}}(K_{L2} \Delta\omega_\mathrm{LI} - x_5) \\
  x_6 &\leftarrow v_5 \\
  v_6 &\leftarrow x_6 \\
  x_7 &\leftarrow v_6 \\
  x_8 &\leftarrow K_{I1} \Delta\omega_\mathrm{LI} \\
  v_8 &\leftarrow K_{I11} x_8 + \dfrac{T_{I1}}{T_{I2}}(K_{I1} \Delta\omega_\mathrm{LI} - x_8) \\
  x_9 &\leftarrow v_8 \\
  v_9 &\leftarrow x_9 \\
  x_{10} &\leftarrow v_9 \\
  x_{11} &\leftarrow K_{I2} \Delta\omega_\mathrm{LI} \\
  v_{11} &\leftarrow K_{I17} x_{11} + \dfrac{T_{I7}}{T_{I8}}(K_{I2} \Delta\omega_\mathrm{LI} - x_{11}) \\
  x_{12} &\leftarrow v_{11} \\
  v_{12} &\leftarrow x_{12} \\
  x_{13} &\leftarrow v_{12} \\
  x_{33} &\leftarrow K_{\mathrm{VL},1} \Delta\omega_\mathrm{LI} \\
  v_{33} &\leftarrow K_{\mathrm{VL},11} x_{33} + \dfrac{T_{\mathrm{VL},1}}{T_{\mathrm{VL},2}}(K_{\mathrm{VL},1} \Delta\omega_\mathrm{LI} - x_{33}) \\
  x_{34} &\leftarrow v_{33} \\
  v_{34} &\leftarrow x_{34} \\
  x_{35} &\leftarrow v_{34} \\
  x_{36} &\leftarrow K_{\mathrm{VL},2} \Delta\omega_\mathrm{LI} \\
  v_{36} &\leftarrow K_{\mathrm{VL},17} x_{36} + \dfrac{T_{\mathrm{VL},7}}{T_{\mathrm{VL},8}}(K_{\mathrm{VL},2} \Delta\omega_\mathrm{LI} - x_{36}) \\
  x_{37} &\leftarrow v_{36} \\
  v_{37} &\leftarrow x_{37} \\
  x_{38} &\leftarrow v_{37} \\
  x_{22} &\leftarrow B_\mathrm{LI1} \omega \\
  x_{24} &\leftarrow B_\mathrm{LI2} \omega \\
  x_{27} &\leftarrow x_{32} \\
  x_{26} &\leftarrow 0 \\
  x_1 &\leftarrow 0 \\
  x_{28} &\leftarrow 0 \\
  x_{29} &\leftarrow 0 \\
  x_{30} &\leftarrow 0 \\
  x_{31} &\leftarrow 0 \\
  n_3 &\leftarrow 0 \\
  \Delta\omega_\mathrm{H} &\leftarrow 0 \\
  x_{14} &\leftarrow 0 \\
  v_{14} &\leftarrow 0 \\
  x_{15} &\leftarrow 0 \\
  v_{15} &\leftarrow 0 \\
  x_{16} &\leftarrow 0 \\
  x_{17} &\leftarrow 0 \\
  v_{17} &\leftarrow 0 \\
  x_{18} &\leftarrow 0 \\
  v_{18} &\leftarrow 0 \\
  x_{19} &\leftarrow 0
\end{aligned}
```

## Monitors

Monitor | Units  | Description                                | Note
--------|--------|--------------------------------------------|---------------------------
`vss`   | [p.u.] | Limited stabilizer signal                  | $V_\mathrm{ss}$
`wli`   | [p.u.] | Very low, low, and intermediate band input | $\Delta\omega_\mathrm{LI}$
`wh`    | [p.u.] | High band input                            | $\Delta\omega_\mathrm{H}$
