# PSS5C

PSS5C is the IEEE multi-band stabilizer with speed as its only input. Four
bands, each a pair of differential filters around a central frequency, add to
the output.

## Notes

- The transducer coefficients and the band input gain are fixed by the model.
  They are listed with the derived parameters.
- The high band reads the speed deviation through a filter that rejects slow
  changes. The other three bands share a fast transducer.
- The gains $k_1$, $k_2$, and $k_3$ of the standard are $2\pi/\sqrt{R}$,
  $2\pi\sqrt{R}$, and $2\pi R\sqrt{R}$ with $R = 1.2$.

## Block Diagram

![PSS5C stabilizer block diagram](../../../../../docs/Figures/PhasorDynamics/PSS5C/diagram.png)

Figure 1: PSS5C stabilizer model. Figure courtesy of the
[PowerWorld PSS5C model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Stabilizer%20PSS5C.htm).

## Model Parameters

Symbol                 | Units  | JSON      | Description                         | Typical Value | Note
-----------------------|--------|-----------|-------------------------------------|---------------|-----
$K_\mathrm{VL}$        | [p.u.] | `KVL`     | Very low band gain                  | 0.5           |
$F_\mathrm{VL}$        | [Hz]   | `FVL`     | Very low band central frequency     | 0.01          |
$V_\mathrm{VL}^{\max}$ | [p.u.] | `VVVLmax` | Very low band upper limit           | 0.05          |
$V_\mathrm{VL}^{\min}$ | [p.u.] | `VVVLmin` | Very low band lower limit           | -0.05         |
$K_\mathrm{L}$         | [p.u.] | `KL`      | Low band gain                       | 3.0           |
$F_\mathrm{L}$         | [Hz]   | `FL`      | Low band central frequency          | 0.07          |
$V_\mathrm{L}^{\max}$  | [p.u.] | `VLmax`   | Low band upper limit                | 0.075         |
$V_\mathrm{L}^{\min}$  | [p.u.] | `VLmin`   | Low band lower limit                | -0.075        |
$K_\mathrm{I}$         | [p.u.] | `KI`      | Intermediate band gain              | 20.0          |
$F_\mathrm{I}$         | [Hz]   | `FI`      | Intermediate band central frequency | 0.7           |
$V_\mathrm{I}^{\max}$  | [p.u.] | `VImax`   | Intermediate band upper limit       | 0.6           |
$V_\mathrm{I}^{\min}$  | [p.u.] | `VImin`   | Intermediate band lower limit       | -0.6          |
$K_\mathrm{H}$         | [p.u.] | `KH`      | High band gain                      | 80.0          |
$F_\mathrm{H}$         | [Hz]   | `FH`      | High band central frequency         | 8.0           |
$V_\mathrm{H}^{\max}$  | [p.u.] | `VHmax`   | High band upper limit               | 0.6           |
$V_\mathrm{H}^{\min}$  | [p.u.] | `VHmin`   | High band lower limit               | -0.6          |
$k_1$                  | [rad]  | `k1`      | First frequency coefficient         | 5.736         |
$k_2$                  | [rad]  | `k2`      | Second frequency coefficient        | 6.883         |
$k_3$                  | [rad]  | `k3`      | Third frequency coefficient         | 8.26          |
$V_\mathrm{ST}^{\max}$ | [p.u.] | `Vstmax`  | Maximum stabilizer output           | 0.15          |
$V_\mathrm{ST}^{\min}$ | [p.u.] | `Vstmin`  | Minimum stabilizer output           | -0.15         |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  F_\mathrm{VL}, F_\mathrm{L}, F_\mathrm{I}, F_\mathrm{H} &> 0 \\
  k_1, k_2, k_3 &> 0 \\
  V_\mathrm{VL}^{\min} &\le 0 \le V_\mathrm{VL}^{\max} \\
  V_\mathrm{L}^{\min} &\le 0 \le V_\mathrm{L}^{\max} \\
  V_\mathrm{I}^{\min} &\le 0 \le V_\mathrm{I}^{\max} \\
  V_\mathrm{H}^{\min} &\le 0 \le V_\mathrm{H}^{\max} \\
  V_\mathrm{ST}^{\min} &\le 0 \le V_\mathrm{ST}^{\max}
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
  A_\mathrm{LI} &= 1.2739 \times 10^{-4} \\
  B_\mathrm{LI} &= 1.7823 \times 10^{-2} \\
  D_\mathrm{LI} &= 1.759 \times 10^{-3} \\
  T_H &= 1 \\
  B_H &= 81 \\
  G_H &= 80 \\
  K_F &= 66 \\
  T_{b,n} &= \dfrac{1}{k_n F_b} \quad b \in \{\mathrm{VL}, \mathrm{L}, \mathrm{I}, \mathrm{H}\}, \; n = 1, 2, 3
\end{aligned}
```

## Model Ports

Name     | Port   | Init  | Description
---------|--------|-------|----------------------------------
`speed`  | Input  | Known | Machine speed deviation; required
`output` | Output | Known | Limited stabilizer signal

## Model Variables

### Internal Variables

#### Differential

Symbol   | Units    | Description                             | Note
---------|----------|-----------------------------------------|---------------------------------------
$x_1$    | [p.u.]   | High-band transducer lag state          | State 1 in Fig. 1
$x_2$    | [p.u./s] | High-band transducer internal state     | State 2 in Fig. 1; rate of $x_3$
$x_3$    | [p.u.]   | High-band transducer output state       | State 3 in Fig. 1 before the numerator
$x_4$    | [p.u./s] | Speed transducer internal state         | State 4 in Fig. 1; rate of $x_5$
$x_5$    | [p.u.]   | Speed transducer output state           | State 5 in Fig. 1 before the numerator
$x_6$    | [p.u.]   | Very low band first lead-lag state      | State 6 in Fig. 1
$x_7$    | [p.u.]   | Very low band second lead-lag state     | State 7 in Fig. 1
$x_8$    | [p.u.]   | Low band first lead-lag state           | State 8 in Fig. 1
$x_9$    | [p.u.]   | Low band second lead-lag state          | State 9 in Fig. 1
$x_{10}$ | [p.u.]   | Intermediate band first lead-lag state  | State 10 in Fig. 1
$x_{11}$ | [p.u.]   | Intermediate band second lead-lag state | State 11 in Fig. 1
$x_{12}$ | [p.u.]   | High band first lead-lag state          | State 12 in Fig. 1
$x_{13}$ | [p.u.]   | High band second lead-lag state         | State 13 in Fig. 1

#### Algebraic

Symbol                     | Units  | Description                                | Note
---------------------------|--------|--------------------------------------------|---------------------------
$\Delta\omega_\mathrm{LI}$ | [p.u.] | Very low, low, and intermediate band input |
$\Delta\omega_\mathrm{H}$  | [p.u.] | High band input                            |
$V_\mathrm{ss}$            | [p.u.] | Limited stabilizer signal                  | Published through `output`

### External Variables

#### Differential

None.

#### Algebraic

Symbol   | Units  | Description             | Note
---------|--------|-------------------------|--------------------
$\omega$ | [p.u.] | Machine speed deviation | Signal port `speed`

## Model Equations

Functions: [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  \delta_2 &= G_H(x_1 - x_3) - B_H x_2 \\
  v_6 &= \text{leadlag}(K_F \Delta\omega_\mathrm{LI}, x_6; T_{\mathrm{VL},3}, T_{\mathrm{VL},2}) \\
  v_7 &= \text{leadlag}(K_F \Delta\omega_\mathrm{LI}, x_7; T_{\mathrm{VL},2}, T_{\mathrm{VL},1}) \\
  v_8 &= \text{leadlag}(K_F \Delta\omega_\mathrm{LI}, x_8; T_{\mathrm{L},3}, T_{\mathrm{L},2}) \\
  v_9 &= \text{leadlag}(K_F \Delta\omega_\mathrm{LI}, x_9; T_{\mathrm{L},2}, T_{\mathrm{L},1}) \\
  v_{10} &= \text{leadlag}(K_F \Delta\omega_\mathrm{LI}, x_{10}; T_{\mathrm{I},3}, T_{\mathrm{I},2}) \\
  v_{11} &= \text{leadlag}(K_F \Delta\omega_\mathrm{LI}, x_{11}; T_{\mathrm{I},2}, T_{\mathrm{I},1}) \\
  v_{12} &= \text{leadlag}(K_F \Delta\omega_\mathrm{H}, x_{12}; T_{\mathrm{H},3}, T_{\mathrm{H},2}) \\
  v_{13} &= \text{leadlag}(K_F \Delta\omega_\mathrm{H}, x_{13}; T_{\mathrm{H},2}, T_{\mathrm{H},1}) \\
  V_\mathrm{VL} &= \text{clamp}\left(K_\mathrm{VL}(v_6 - v_7);\, V_\mathrm{VL}^{\min}, V_\mathrm{VL}^{\max}\right) \\
  V_\mathrm{L} &= \text{clamp}\left(K_\mathrm{L}(v_8 - v_9);\, V_\mathrm{L}^{\min}, V_\mathrm{L}^{\max}\right) \\
  V_\mathrm{I} &= \text{clamp}\left(K_\mathrm{I}(v_{10} - v_{11});\, V_\mathrm{I}^{\min}, V_\mathrm{I}^{\max}\right) \\
  V_\mathrm{H} &= \text{clamp}\left(K_\mathrm{H}(v_{12} - v_{13});\, V_\mathrm{H}^{\min}, V_\mathrm{H}^{\max}\right)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_1 + \dfrac{1}{T_H}(\omega - x_1) \\
  0 &= -\dot{x}_2 + \delta_2 \\
  0 &= -\dot{x}_3 + x_2 \\
  0 &= -\dot{x}_4 + \dfrac{1}{A_\mathrm{LI}}(\omega - x_5 - B_\mathrm{LI} x_4) \\
  0 &= -\dot{x}_5 + x_4 \\
  0 &= -\dot{x}_6 + \dfrac{1}{T_{\mathrm{VL},2}}(K_F \Delta\omega_\mathrm{LI} - x_6) \\
  0 &= -\dot{x}_7 + \dfrac{1}{T_{\mathrm{VL},1}}(K_F \Delta\omega_\mathrm{LI} - x_7) \\
  0 &= -\dot{x}_8 + \dfrac{1}{T_{\mathrm{L},2}}(K_F \Delta\omega_\mathrm{LI} - x_8) \\
  0 &= -\dot{x}_9 + \dfrac{1}{T_{\mathrm{L},1}}(K_F \Delta\omega_\mathrm{LI} - x_9) \\
  0 &= -\dot{x}_{10} + \dfrac{1}{T_{\mathrm{I},2}}(K_F \Delta\omega_\mathrm{LI} - x_{10}) \\
  0 &= -\dot{x}_{11} + \dfrac{1}{T_{\mathrm{I},1}}(K_F \Delta\omega_\mathrm{LI} - x_{11}) \\
  0 &= -\dot{x}_{12} + \dfrac{1}{T_{\mathrm{H},2}}(K_F \Delta\omega_\mathrm{H} - x_{12}) \\
  0 &= -\dot{x}_{13} + \dfrac{1}{T_{\mathrm{H},1}}(K_F \Delta\omega_\mathrm{H} - x_{13})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -\Delta\omega_\mathrm{LI} + x_5 + D_\mathrm{LI} x_4 \\
  0 &= -\Delta\omega_\mathrm{H} + \delta_2 \\
  0 &= -V_\mathrm{ss} + \text{clamp}(V_\mathrm{VL} + V_\mathrm{L} + V_\mathrm{I} + V_\mathrm{H};\, V_\mathrm{ST}^{\min}, V_\mathrm{ST}^{\max})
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

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  x_1 &\leftarrow \omega \\
  x_3 &\leftarrow \omega \\
  x_5 &\leftarrow \omega \\
  x_4 &\leftarrow 0 \\
  \Delta\omega_\mathrm{LI} &\leftarrow x_5 + D_\mathrm{LI} x_4 \\
  x_6 &\leftarrow K_F \Delta\omega_\mathrm{LI} \\
  x_7 &\leftarrow K_F \Delta\omega_\mathrm{LI} \\
  x_8 &\leftarrow K_F \Delta\omega_\mathrm{LI} \\
  x_9 &\leftarrow K_F \Delta\omega_\mathrm{LI} \\
  x_{10} &\leftarrow K_F \Delta\omega_\mathrm{LI} \\
  x_{11} &\leftarrow K_F \Delta\omega_\mathrm{LI} \\
  x_2 &\leftarrow 0 \\
  \delta_2 &\leftarrow 0 \\
  \Delta\omega_\mathrm{H} &\leftarrow 0 \\
  x_{12} &\leftarrow 0 \\
  x_{13} &\leftarrow 0
\end{aligned}
```

## Monitors

Monitor | Units  | Description                                | Note
--------|--------|--------------------------------------------|---------------------------
`vss`   | [p.u.] | Limited stabilizer signal                  | $V_\mathrm{ss}$
`wli`   | [p.u.] | Very low, low, and intermediate band input | $\Delta\omega_\mathrm{LI}$
`wh`    | [p.u.] | High band input                            | $\Delta\omega_\mathrm{H}$
