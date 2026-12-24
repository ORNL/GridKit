# REPCB

REPCB is the WECC renewable energy plant-control model REPC_B. It extends
[REPCA](../REPCA/README.md) with a power-factor control, auxiliary inputs, and
separate commands for up to ten devices.

## Notes

- The model drives 10 devices of the 50 of REPC_B and the 100 of REPC_B100.
- `bus` is the regulated bus, and `ir`, `ii`, `p` and `q` are measured on the
  monitored branch, positive toward the grid.
- `wo1` and `po1` connect to `qext` and `pref` of the electrical control of the
  first device. An unused device has zero weights and unassigned outputs.
- All signals are on system base, so a weight is the share of a device in the
  plant command.
- An electrical control that takes a voltage reference needs `MVABase` equal to
  the system base.
- With `Freqflag` = 0 every $P_{\mathrm{o},k}$ keeps its initial value.
- With `freq` unattached the frequency stays at 1.0 p.u. `freq` and `freqref`
  are absolute per unit, and the frequency deadband and droop are evaluated in
  rad/s.
- The droop response [`droop`](../REPCA/README.md#appendix-a-droop) is defined
  in the REPCA README.

## Block Diagram

![REPCB plant control block diagram](../../../../../docs/Figures/PhasorDynamics/REPCB/diagram.png)

Figure 1: REPCB plant control model. Figure courtesy of the
[PowerWorld REPCB model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Plant%20Controller%20REPC_B.htm).

## Model Parameters

Symbol              | Units     | JSON        | Description                                                | Typical Value | Note
--------------------|-----------|-------------|------------------------------------------------------------|---------------|--------------------------------------------
$S^\mathrm{base}$   | [MVA]     | `MVABase`   | Component power base                                       | 100.0         |
$M_\mathrm{ref}$    | [integer] | `RefFlag`   | Reactive-loop reference selector                           | 1             | 0 reactive power; 1 voltage; 2 power factor
$s_\mathrm{comp}$   | [boolean] | `VcompFlag` | Voltage compensation selector                              | `true`        | 0 reactive droop; 1 line-drop compensation
$s_\mathrm{freq}$   | [boolean] | `Freqflag`  | Active-power loop flag                                     | `false`       | 0 off; 1 on
$T_\mathrm{fltr}$   | [s]       | `Tfltr`     | Voltage and reactive-power filter time constant            | 0.05          |
$K_\mathrm{p}$      | [p.u.]    | `Kp`        | Reactive-loop proportional gain                            | 1.0           |
$K_\mathrm{i}$      | [p.u./s]  | `Ki`        | Reactive-loop integral gain                                | 0.5           |
$T_\mathrm{ft}$     | [s]       | `Tft`       | Reactive-command lead time constant                        | 0.0           |
$T_\mathrm{fv}$     | [s]       | `Tfv`       | Reactive-command lag time constant                         | 0.1           |
$V^\mathrm{frz}$    | [p.u.]    | `Vfrz`      | Voltage below which the reactive-loop integrator is frozen | 0.7           |
$R_c$               | [p.u.]    | `Rc`        | Line-drop compensation resistance                          | 0.0           |
$X_c$               | [p.u.]    | `Xc`        | Line-drop compensation reactance                           | 0.0           |
$K_c$               | [p.u.]    | `Kc`        | Reactive droop gain                                        | 0.02          |
$e^{\max}$          | [p.u.]    | `emax`      | Maximum reactive-loop error                                | 0.1           |
$e^{\min}$          | [p.u.]    | `emin`      | Minimum reactive-loop error                                | -0.1          |
$D_\mathrm{bd}$     | [p.u.]    | `dbd`       | Reactive-loop deadband                                     | 0.0           |
$Q^{\max}$          | [p.u.]    | `Qmax`      | Maximum reactive-loop output                               | 0.436         | Component base
$Q^{\min}$          | [p.u.]    | `Qmin`      | Minimum reactive-loop output                               | -0.436        | Component base
$K_\mathrm{pg}$     | [p.u.]    | `Kpg`       | Active-loop proportional gain                              | 0.1           |
$K_\mathrm{ig}$     | [p.u./s]  | `Kig`       | Active-loop integral gain                                  | 0.05          |
$T_\mathrm{p}$      | [s]       | `Tp`        | Active-power filter time constant                          | 0.25          |
$D_\mathrm{bd1}^f$  | [p.u.]    | `fdbd1`     | Lower frequency deadband threshold                         | -0.0006       | Not positive
$D_\mathrm{bd2}^f$  | [p.u.]    | `fdbd2`     | Upper frequency deadband threshold                         | 0.0006        |
$e_P^{\max}$        | [p.u.]    | `femax`     | Maximum active-loop error                                  | 99.0          |
$e_P^{\min}$        | [p.u.]    | `femin`     | Minimum active-loop error                                  | -99.0         |
$P^{\max}$          | [p.u.]    | `Pmax`      | Maximum active-power command                               | 1.0           | Component base
$P^{\min}$          | [p.u.]    | `Pmin`      | Minimum active-power command                               | 0.0           | Component base
$T_\mathrm{lag}$    | [s]       | `Tlag`      | Active-power command lag time constant                     | 0.1           |
$D_\mathrm{dn}$     | [p.u.]    | `Ddn`       | Droop gain above the reference frequency                   | 20.0          |
$D_\mathrm{up}$     | [p.u.]    | `Dup`       | Droop gain below the reference frequency                   | 0.0           |
$K_{\mathrm{w},1}$  | [p.u.]    | `Kw1`       | Reactive-command weight of device 1                        | 1.0           |
$K_{\mathrm{z},1}$  | [p.u.]    | `Kz1`       | Active-command weight of device 1                          | 1.0           |
$T_{\mathrm{w},1}$  | [s]       | `Tw1`       | Command lag time constant of device 1                      | 0.05          |
$K_{\mathrm{w},2}$  | [p.u.]    | `Kw2`       | Reactive-command weight of device 2                        | 0.0           |
$K_{\mathrm{z},2}$  | [p.u.]    | `Kz2`       | Active-command weight of device 2                          | 0.0           |
$T_{\mathrm{w},2}$  | [s]       | `Tw2`       | Command lag time constant of device 2                      | 0.05          |
$K_{\mathrm{w},3}$  | [p.u.]    | `Kw3`       | Reactive-command weight of device 3                        | 0.0           |
$K_{\mathrm{z},3}$  | [p.u.]    | `Kz3`       | Active-command weight of device 3                          | 0.0           |
$T_{\mathrm{w},3}$  | [s]       | `Tw3`       | Command lag time constant of device 3                      | 0.05          |
$K_{\mathrm{w},4}$  | [p.u.]    | `Kw4`       | Reactive-command weight of device 4                        | 0.0           |
$K_{\mathrm{z},4}$  | [p.u.]    | `Kz4`       | Active-command weight of device 4                          | 0.0           |
$T_{\mathrm{w},4}$  | [s]       | `Tw4`       | Command lag time constant of device 4                      | 0.05          |
$K_{\mathrm{w},5}$  | [p.u.]    | `Kw5`       | Reactive-command weight of device 5                        | 0.0           |
$K_{\mathrm{z},5}$  | [p.u.]    | `Kz5`       | Active-command weight of device 5                          | 0.0           |
$T_{\mathrm{w},5}$  | [s]       | `Tw5`       | Command lag time constant of device 5                      | 0.05          |
$K_{\mathrm{w},6}$  | [p.u.]    | `Kw6`       | Reactive-command weight of device 6                        | 0.0           |
$K_{\mathrm{z},6}$  | [p.u.]    | `Kz6`       | Active-command weight of device 6                          | 0.0           |
$T_{\mathrm{w},6}$  | [s]       | `Tw6`       | Command lag time constant of device 6                      | 0.05          |
$K_{\mathrm{w},7}$  | [p.u.]    | `Kw7`       | Reactive-command weight of device 7                        | 0.0           |
$K_{\mathrm{z},7}$  | [p.u.]    | `Kz7`       | Active-command weight of device 7                          | 0.0           |
$T_{\mathrm{w},7}$  | [s]       | `Tw7`       | Command lag time constant of device 7                      | 0.05          |
$K_{\mathrm{w},8}$  | [p.u.]    | `Kw8`       | Reactive-command weight of device 8                        | 0.0           |
$K_{\mathrm{z},8}$  | [p.u.]    | `Kz8`       | Active-command weight of device 8                          | 0.0           |
$T_{\mathrm{w},8}$  | [s]       | `Tw8`       | Command lag time constant of device 8                      | 0.05          |
$K_{\mathrm{w},9}$  | [p.u.]    | `Kw9`       | Reactive-command weight of device 9                        | 0.0           |
$K_{\mathrm{z},9}$  | [p.u.]    | `Kz9`       | Active-command weight of device 9                          | 0.0           |
$T_{\mathrm{w},9}$  | [s]       | `Tw9`       | Command lag time constant of device 9                      | 0.05          |
$K_{\mathrm{w},10}$ | [p.u.]    | `Kw10`      | Reactive-command weight of device 10                       | 0.0           |
$K_{\mathrm{z},10}$ | [p.u.]    | `Kz10`      | Active-command weight of device 10                         | 0.0           |
$T_{\mathrm{w},10}$ | [s]       | `Tw10`      | Command lag time constant of device 10                     | 0.05          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{fltr}, T_\mathrm{fv}, T_\mathrm{p}, T_\mathrm{lag}, T_{\mathrm{w},1}, T_{\mathrm{w},2}, T_{\mathrm{w},3}, T_{\mathrm{w},4}, T_{\mathrm{w},5}, T_{\mathrm{w},6}, T_{\mathrm{w},7}, T_{\mathrm{w},8}, T_{\mathrm{w},9}, T_{\mathrm{w},10}\} \\
  S^\mathrm{base} &> 0 \\
  K_\mathrm{p}, K_\mathrm{i}, T_\mathrm{ft}, V^\mathrm{frz}, D_\mathrm{bd}, K_\mathrm{pg}, K_\mathrm{ig}, D_\mathrm{bd2}^f, D_\mathrm{dn}, D_\mathrm{up}, K_{\mathrm{w},1}, K_{\mathrm{z},1}, K_{\mathrm{w},2}, K_{\mathrm{z},2}, K_{\mathrm{w},3}, K_{\mathrm{z},3}, K_{\mathrm{w},4}, K_{\mathrm{z},4}, K_{\mathrm{w},5}, K_{\mathrm{z},5}, K_{\mathrm{w},6}, K_{\mathrm{z},6}, K_{\mathrm{w},7}, K_{\mathrm{z},7}, K_{\mathrm{w},8}, K_{\mathrm{z},8}, K_{\mathrm{w},9}, K_{\mathrm{z},9}, K_{\mathrm{w},10}, K_{\mathrm{z},10} &\ge 0 \\
  s_\mathrm{comp}, s_\mathrm{freq} &\in \{0, 1\} \\
  M_\mathrm{ref} &\in \{0, 1, 2\} \\
  e^{\min} &< 0 < e^{\max} \\
  Q^{\min} &< Q^{\max} \\
  D_\mathrm{bd1}^f &\le 0 \\
  e_P^{\min} &< 0 < e_P^{\max} \\
  P^{\min} &< P^{\max} \\
  \sum_k K_{\mathrm{w},k} &> 0 \\
  s_\mathrm{freq} = 1 &\Rightarrow \sum_k K_{\mathrm{z},k} > 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  s_\mathrm{V} &= \begin{cases} 1 & M_\mathrm{ref} = 1 \\
  0 & \text{otherwise} \end{cases} \\
  s_\mathrm{Q} &= \begin{cases} 1 & M_\mathrm{ref} = 0 \\
  0 & \text{otherwise} \end{cases} \\
  s_\mathrm{PF} &= \begin{cases} 1 & M_\mathrm{ref} = 2 \\
  0 & \text{otherwise} \end{cases} \\
  \omega_0 &= 2\pi f^\mathrm{base} \\
  (r_Q, k_Q) &= \begin{cases} \left(\dfrac{K_\mathrm{i}}{K_\mathrm{p}}, 0\right) & K_\mathrm{p} > 0 \\
  (0, K_\mathrm{i}) & K_\mathrm{p} = 0 \end{cases} \\
  (r_P, k_P) &= \begin{cases} \left(\dfrac{K_\mathrm{ig}}{K_\mathrm{pg}}, 0\right) & K_\mathrm{pg} > 0 \\
  (0, K_\mathrm{ig}) & K_\mathrm{pg} = 0 \end{cases}
\end{aligned}
```

## Model Ports

Name      | Port   | Init  | Description
----------|--------|-------|----------------------------------------------
`bus`     | Bus    | Known | Terminal bus voltage
`ir`      | Input  | Known | Branch current, real component; required
`ii`      | Input  | Known | Branch current, imaginary component; required
`p`       | Input  | Known | Branch active power; required
`q`       | Input  | Known | Branch reactive power; required
`freq`    | Input  | Known | Bus frequency
`vaux`    | Input  | Known | Auxiliary voltage signal
`qaux`    | Input  | Known | Auxiliary reactive-power signal
`paux`    | Input  | Known | Auxiliary active-power signal
`vref`    | Input  | Known | Voltage reference
`qref`    | Input  | Known | Reactive-power reference
`pfaref`  | Input  | Known | Power-factor angle reference
`pref`    | Input  | Known | Plant active-power reference
`freqref` | Input  | Known | Frequency reference
`wref1`   | Input  | Known | Reactive-command offset of device 1
`wref2`   | Input  | Known | Reactive-command offset of device 2
`wref3`   | Input  | Known | Reactive-command offset of device 3
`wref4`   | Input  | Known | Reactive-command offset of device 4
`wref5`   | Input  | Known | Reactive-command offset of device 5
`wref6`   | Input  | Known | Reactive-command offset of device 6
`wref7`   | Input  | Known | Reactive-command offset of device 7
`wref8`   | Input  | Known | Reactive-command offset of device 8
`wref9`   | Input  | Known | Reactive-command offset of device 9
`wref10`  | Input  | Known | Reactive-command offset of device 10
`pref1`   | Input  | Known | Active-command offset of device 1
`pref2`   | Input  | Known | Active-command offset of device 2
`pref3`   | Input  | Known | Active-command offset of device 3
`pref4`   | Input  | Known | Active-command offset of device 4
`pref5`   | Input  | Known | Active-command offset of device 5
`pref6`   | Input  | Known | Active-command offset of device 6
`pref7`   | Input  | Known | Active-command offset of device 7
`pref8`   | Input  | Known | Active-command offset of device 8
`pref9`   | Input  | Known | Active-command offset of device 9
`pref10`  | Input  | Known | Active-command offset of device 10
`wo1`     | Output | Known | Reactive-power command of device 1
`wo2`     | Output | Known | Reactive-power command of device 2
`wo3`     | Output | Known | Reactive-power command of device 3
`wo4`     | Output | Known | Reactive-power command of device 4
`wo5`     | Output | Known | Reactive-power command of device 5
`wo6`     | Output | Known | Reactive-power command of device 6
`wo7`     | Output | Known | Reactive-power command of device 7
`wo8`     | Output | Known | Reactive-power command of device 8
`wo9`     | Output | Known | Reactive-power command of device 9
`wo10`    | Output | Known | Reactive-power command of device 10
`po1`     | Output | Known | Active-power command of device 1
`po2`     | Output | Known | Active-power command of device 2
`po3`     | Output | Known | Active-power command of device 3
`po4`     | Output | Known | Active-power command of device 4
`po5`     | Output | Known | Active-power command of device 5
`po6`     | Output | Known | Active-power command of device 6
`po7`     | Output | Known | Active-power command of device 7
`po8`     | Output | Known | Active-power command of device 8
`po9`     | Output | Known | Active-power command of device 9
`po10`    | Output | Known | Active-power command of device 10

## Model Variables

### Internal Variables

#### Differential

Symbol              | Units  | Description                         | Note
--------------------|--------|-------------------------------------|--------------------------------------
$V^\mathrm{meas}$   | [p.u.] | Filtered control voltage            | State 1 in Fig. 1
$Q^\mathrm{meas}$   | [p.u.] | Filtered reactive power             | State 2 in Fig. 1; component base
$x_Q^\mathrm{PI}$   | [p.u.] | Reactive-loop integrator            | State 3 in Fig. 1; component base
$x_Q^\mathrm{lag}$  | [p.u.] | Reactive-command lead-lag state     | State 4 in Fig. 1; component base
$P^\mathrm{meas}$   | [p.u.] | Filtered active power               | State 5 in Fig. 1; component base
$x_P^\mathrm{PI}$   | [p.u.] | Active-loop integrator              | State 6 in Fig. 1; component base
$P^\mathrm{lag}$    | [p.u.] | Active-power command                | State 7 in Fig. 1; component base
$Q_{\mathrm{o},1}$  | [p.u.] | Reactive-power command of device 1  | System base; published through `wo1`
$Q_{\mathrm{o},2}$  | [p.u.] | Reactive-power command of device 2  | System base; published through `wo2`
$Q_{\mathrm{o},3}$  | [p.u.] | Reactive-power command of device 3  | System base; published through `wo3`
$Q_{\mathrm{o},4}$  | [p.u.] | Reactive-power command of device 4  | System base; published through `wo4`
$Q_{\mathrm{o},5}$  | [p.u.] | Reactive-power command of device 5  | System base; published through `wo5`
$Q_{\mathrm{o},6}$  | [p.u.] | Reactive-power command of device 6  | System base; published through `wo6`
$Q_{\mathrm{o},7}$  | [p.u.] | Reactive-power command of device 7  | System base; published through `wo7`
$Q_{\mathrm{o},8}$  | [p.u.] | Reactive-power command of device 8  | System base; published through `wo8`
$Q_{\mathrm{o},9}$  | [p.u.] | Reactive-power command of device 9  | System base; published through `wo9`
$Q_{\mathrm{o},10}$ | [p.u.] | Reactive-power command of device 10 | System base; published through `wo10`
$P_{\mathrm{o},1}$  | [p.u.] | Active-power command of device 1    | System base; published through `po1`
$P_{\mathrm{o},2}$  | [p.u.] | Active-power command of device 2    | System base; published through `po2`
$P_{\mathrm{o},3}$  | [p.u.] | Active-power command of device 3    | System base; published through `po3`
$P_{\mathrm{o},4}$  | [p.u.] | Active-power command of device 4    | System base; published through `po4`
$P_{\mathrm{o},5}$  | [p.u.] | Active-power command of device 5    | System base; published through `po5`
$P_{\mathrm{o},6}$  | [p.u.] | Active-power command of device 6    | System base; published through `po6`
$P_{\mathrm{o},7}$  | [p.u.] | Active-power command of device 7    | System base; published through `po7`
$P_{\mathrm{o},8}$  | [p.u.] | Active-power command of device 8    | System base; published through `po8`
$P_{\mathrm{o},9}$  | [p.u.] | Active-power command of device 9    | System base; published through `po9`
$P_{\mathrm{o},10}$ | [p.u.] | Active-power command of device 10   | System base; published through `po10`

#### Algebraic

Symbol           | Units  | Description                  | Note
-----------------|--------|------------------------------|----------------------------------------
$Q^\mathrm{PI}$  | [p.u.] | Reactive-loop control output | Component base
$P^\mathrm{PI}$  | [p.u.] | Active-loop control output   | Component base
$Q^\mathrm{ext}$ | [p.u.] | Plant reactive-power command | $W_\mathrm{ext}$ in Fig. 1; system base
$P^\mathrm{ext}$ | [p.u.] | Plant active-power command   | System base

### External Variables

#### Differential

None.

#### Algebraic

Symbol                          | Units  | Description                           | Note
--------------------------------|--------|---------------------------------------|----------------------------------
$V_r$                           | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$                           | [p.u.] | Terminal voltage, imaginary component | Bus input
$I_r$                           | [p.u.] | Branch current, real component        | Signal port `ir`; system base
$I_i$                           | [p.u.] | Branch current, imaginary component   | Signal port `ii`; system base
$P$                             | [p.u.] | Branch active power                   | Signal port `p`; system base
$Q$                             | [p.u.] | Branch reactive power                 | Signal port `q`; system base
$f$                             | [p.u.] | Bus frequency                         | Signal port `freq`
$V^\mathrm{aux}$                | [p.u.] | Auxiliary voltage signal              | Signal port `vaux`
$Q^\mathrm{aux}$                | [p.u.] | Auxiliary reactive-power signal       | Signal port `qaux`; system base
$P^\mathrm{aux}$                | [p.u.] | Auxiliary active-power signal         | Signal port `paux`; system base
$V^\mathrm{ref}$                | [p.u.] | Voltage reference                     | Signal port `vref`
$Q^\mathrm{ref}$                | [p.u.] | Reactive-power reference              | Signal port `qref`; system base
$\phi^\mathrm{ref}$             | [rad]  | Power-factor angle reference          | Signal port `pfaref`
$P_\mathrm{plant}^\mathrm{ref}$ | [p.u.] | Plant active-power reference          | Signal port `pref`; system base
$f^\mathrm{ref}$                | [p.u.] | Frequency reference                   | Signal port `freqref`
$Q_{1}^\mathrm{ref}$            | [p.u.] | Reactive-command offset of device 1   | Signal port `wref1`; System base
$Q_{2}^\mathrm{ref}$            | [p.u.] | Reactive-command offset of device 2   | Signal port `wref2`; System base
$Q_{3}^\mathrm{ref}$            | [p.u.] | Reactive-command offset of device 3   | Signal port `wref3`; System base
$Q_{4}^\mathrm{ref}$            | [p.u.] | Reactive-command offset of device 4   | Signal port `wref4`; System base
$Q_{5}^\mathrm{ref}$            | [p.u.] | Reactive-command offset of device 5   | Signal port `wref5`; System base
$Q_{6}^\mathrm{ref}$            | [p.u.] | Reactive-command offset of device 6   | Signal port `wref6`; System base
$Q_{7}^\mathrm{ref}$            | [p.u.] | Reactive-command offset of device 7   | Signal port `wref7`; System base
$Q_{8}^\mathrm{ref}$            | [p.u.] | Reactive-command offset of device 8   | Signal port `wref8`; System base
$Q_{9}^\mathrm{ref}$            | [p.u.] | Reactive-command offset of device 9   | Signal port `wref9`; System base
$Q_{10}^\mathrm{ref}$           | [p.u.] | Reactive-command offset of device 10  | Signal port `wref10`; System base
$P_{1}^\mathrm{ref}$            | [p.u.] | Active-command offset of device 1     | Signal port `pref1`; System base
$P_{2}^\mathrm{ref}$            | [p.u.] | Active-command offset of device 2     | Signal port `pref2`; System base
$P_{3}^\mathrm{ref}$            | [p.u.] | Active-command offset of device 3     | Signal port `pref3`; System base
$P_{4}^\mathrm{ref}$            | [p.u.] | Active-command offset of device 4     | Signal port `pref4`; System base
$P_{5}^\mathrm{ref}$            | [p.u.] | Active-command offset of device 5     | Signal port `pref5`; System base
$P_{6}^\mathrm{ref}$            | [p.u.] | Active-command offset of device 6     | Signal port `pref6`; System base
$P_{7}^\mathrm{ref}$            | [p.u.] | Active-command offset of device 7     | Signal port `pref7`; System base
$P_{8}^\mathrm{ref}$            | [p.u.] | Active-command offset of device 8     | Signal port `pref8`; System base
$P_{9}^\mathrm{ref}$            | [p.u.] | Active-command offset of device 9     | Signal port `pref9`; System base
$P_{10}^\mathrm{ref}$           | [p.u.] | Active-command offset of device 10    | Signal port `pref10`; System base

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  V^\mathrm{ldc} &= \sqrt{(V_r - R_c k_\mathrm{base}I_r + X_c k_\mathrm{base}I_i)^2 + (V_i - R_c k_\mathrm{base}I_i - X_c k_\mathrm{base}I_r)^2} \\
  s_\mathrm{frz} &= \text{above}(E_C;\, V^\mathrm{frz}) \\
  e_Q &= s_\mathrm{V}(V^\mathrm{ref} + V^\mathrm{aux} - V^\mathrm{meas}) + s_\mathrm{Q}(k_\mathrm{base}Q^\mathrm{ref} + k_\mathrm{base}Q^\mathrm{aux} - Q^\mathrm{meas}) + s_\mathrm{PF}(P^\mathrm{meas}\tan\phi^\mathrm{ref} - Q^\mathrm{meas}) \\
  e_Q^\mathrm{lim} &= \text{clamp}\left(\text{deadband2}(e_Q;\, -D_\mathrm{bd}, D_\mathrm{bd});\, e^{\min}, e^{\max}\right) \\
  e_f &= \text{deadband2}\left(\omega_0(f^\mathrm{ref} - f);\, \omega_0 D_\mathrm{bd1}^f, \omega_0 D_\mathrm{bd2}^f\right) \\
  e_P^\mathrm{lim} &= s_\mathrm{freq}\,\text{clamp}\left(k_\mathrm{base}P_\mathrm{plant}^\mathrm{ref} + k_\mathrm{base}P^\mathrm{aux} - P^\mathrm{meas} + \dfrac{1}{\omega_0}\text{droop}(e_f; D_\mathrm{dn}, D_\mathrm{up});\, e_P^{\min}, e_P^{\max}\right)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{V}^\mathrm{meas} + \dfrac{1}{T_\mathrm{fltr}}\left[s_\mathrm{comp}V^\mathrm{ldc} + (1 - s_\mathrm{comp})(E_C + K_c k_\mathrm{base}Q) - V^\mathrm{meas}\right] \\
  0 &= -\dot{Q}^\mathrm{meas} + \dfrac{1}{T_\mathrm{fltr}}(k_\mathrm{base}Q - Q^\mathrm{meas}) \\
  0 &= -\dot{x}_Q^\mathrm{PI} + s_\mathrm{frz}\left(r_Q\left[Q^\mathrm{PI} - \text{clamp}(x_Q^\mathrm{PI};\, Q^{\min}, Q^{\max})\right] + k_Q\,\text{antiwindup}(x_Q^\mathrm{PI}, e_Q^\mathrm{lim};\, Q^{\min}, Q^{\max})\right) \\
  0 &= -\dot{x}_Q^\mathrm{lag} + \dfrac{1}{T_\mathrm{fv}}(Q^\mathrm{PI} - x_Q^\mathrm{lag}) \\
  0 &= -\dot{P}^\mathrm{meas} + \dfrac{1}{T_\mathrm{p}}(k_\mathrm{base}P - P^\mathrm{meas}) \\
  0 &= -\dot{x}_P^\mathrm{PI} + r_P\left[P^\mathrm{PI} - \text{clamp}(x_P^\mathrm{PI};\, P^{\min}, P^{\max})\right] + k_P\,\text{antiwindup}(x_P^\mathrm{PI}, e_P^\mathrm{lim};\, P^{\min}, P^{\max}) \\
  0 &= -\dot{P}^\mathrm{lag} + \dfrac{1}{T_\mathrm{lag}}(P^\mathrm{PI} - P^\mathrm{lag}) \\
  0 &= -\dot{Q}_{\mathrm{o},1} + \dfrac{1}{T_{\mathrm{w},1}}\left[K_{\mathrm{w},1}(Q_{1}^\mathrm{ref} + Q^\mathrm{ext}) - Q_{\mathrm{o},1}\right] \\
  0 &= -\dot{Q}_{\mathrm{o},2} + \dfrac{1}{T_{\mathrm{w},2}}\left[K_{\mathrm{w},2}(Q_{2}^\mathrm{ref} + Q^\mathrm{ext}) - Q_{\mathrm{o},2}\right] \\
  0 &= -\dot{Q}_{\mathrm{o},3} + \dfrac{1}{T_{\mathrm{w},3}}\left[K_{\mathrm{w},3}(Q_{3}^\mathrm{ref} + Q^\mathrm{ext}) - Q_{\mathrm{o},3}\right] \\
  0 &= -\dot{Q}_{\mathrm{o},4} + \dfrac{1}{T_{\mathrm{w},4}}\left[K_{\mathrm{w},4}(Q_{4}^\mathrm{ref} + Q^\mathrm{ext}) - Q_{\mathrm{o},4}\right] \\
  0 &= -\dot{Q}_{\mathrm{o},5} + \dfrac{1}{T_{\mathrm{w},5}}\left[K_{\mathrm{w},5}(Q_{5}^\mathrm{ref} + Q^\mathrm{ext}) - Q_{\mathrm{o},5}\right] \\
  0 &= -\dot{Q}_{\mathrm{o},6} + \dfrac{1}{T_{\mathrm{w},6}}\left[K_{\mathrm{w},6}(Q_{6}^\mathrm{ref} + Q^\mathrm{ext}) - Q_{\mathrm{o},6}\right] \\
  0 &= -\dot{Q}_{\mathrm{o},7} + \dfrac{1}{T_{\mathrm{w},7}}\left[K_{\mathrm{w},7}(Q_{7}^\mathrm{ref} + Q^\mathrm{ext}) - Q_{\mathrm{o},7}\right] \\
  0 &= -\dot{Q}_{\mathrm{o},8} + \dfrac{1}{T_{\mathrm{w},8}}\left[K_{\mathrm{w},8}(Q_{8}^\mathrm{ref} + Q^\mathrm{ext}) - Q_{\mathrm{o},8}\right] \\
  0 &= -\dot{Q}_{\mathrm{o},9} + \dfrac{1}{T_{\mathrm{w},9}}\left[K_{\mathrm{w},9}(Q_{9}^\mathrm{ref} + Q^\mathrm{ext}) - Q_{\mathrm{o},9}\right] \\
  0 &= -\dot{Q}_{\mathrm{o},10} + \dfrac{1}{T_{\mathrm{w},10}}\left[K_{\mathrm{w},10}(Q_{10}^\mathrm{ref} + Q^\mathrm{ext}) - Q_{\mathrm{o},10}\right] \\
  0 &= -\dot{P}_{\mathrm{o},1} + \dfrac{1}{T_{\mathrm{w},1}}\left[K_{\mathrm{z},1}(P_{1}^\mathrm{ref} + P^\mathrm{ext}) - P_{\mathrm{o},1}\right] \\
  0 &= -\dot{P}_{\mathrm{o},2} + \dfrac{1}{T_{\mathrm{w},2}}\left[K_{\mathrm{z},2}(P_{2}^\mathrm{ref} + P^\mathrm{ext}) - P_{\mathrm{o},2}\right] \\
  0 &= -\dot{P}_{\mathrm{o},3} + \dfrac{1}{T_{\mathrm{w},3}}\left[K_{\mathrm{z},3}(P_{3}^\mathrm{ref} + P^\mathrm{ext}) - P_{\mathrm{o},3}\right] \\
  0 &= -\dot{P}_{\mathrm{o},4} + \dfrac{1}{T_{\mathrm{w},4}}\left[K_{\mathrm{z},4}(P_{4}^\mathrm{ref} + P^\mathrm{ext}) - P_{\mathrm{o},4}\right] \\
  0 &= -\dot{P}_{\mathrm{o},5} + \dfrac{1}{T_{\mathrm{w},5}}\left[K_{\mathrm{z},5}(P_{5}^\mathrm{ref} + P^\mathrm{ext}) - P_{\mathrm{o},5}\right] \\
  0 &= -\dot{P}_{\mathrm{o},6} + \dfrac{1}{T_{\mathrm{w},6}}\left[K_{\mathrm{z},6}(P_{6}^\mathrm{ref} + P^\mathrm{ext}) - P_{\mathrm{o},6}\right] \\
  0 &= -\dot{P}_{\mathrm{o},7} + \dfrac{1}{T_{\mathrm{w},7}}\left[K_{\mathrm{z},7}(P_{7}^\mathrm{ref} + P^\mathrm{ext}) - P_{\mathrm{o},7}\right] \\
  0 &= -\dot{P}_{\mathrm{o},8} + \dfrac{1}{T_{\mathrm{w},8}}\left[K_{\mathrm{z},8}(P_{8}^\mathrm{ref} + P^\mathrm{ext}) - P_{\mathrm{o},8}\right] \\
  0 &= -\dot{P}_{\mathrm{o},9} + \dfrac{1}{T_{\mathrm{w},9}}\left[K_{\mathrm{z},9}(P_{9}^\mathrm{ref} + P^\mathrm{ext}) - P_{\mathrm{o},9}\right] \\
  0 &= -\dot{P}_{\mathrm{o},10} + \dfrac{1}{T_{\mathrm{w},10}}\left[K_{\mathrm{z},10}(P_{10}^\mathrm{ref} + P^\mathrm{ext}) - P_{\mathrm{o},10}\right]
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -Q^\mathrm{PI} + \text{clamp}(K_\mathrm{p}e_Q^\mathrm{lim} + x_Q^\mathrm{PI};\, Q^{\min}, Q^{\max}) \\
  0 &= -P^\mathrm{PI} + \text{clamp}(K_\mathrm{pg}e_P^\mathrm{lim} + x_P^\mathrm{PI};\, P^{\min}, P^{\max}) \\
  0 &= -k_\mathrm{base} Q^\mathrm{ext} + \text{leadlag}(Q^\mathrm{PI}, x_Q^\mathrm{lag};\, T_\mathrm{ft}, T_\mathrm{fv}) \\
  0 &= -k_\mathrm{base} P^\mathrm{ext} + s_\mathrm{freq}P^\mathrm{lag}
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol                          | Units  | JSON      | Description                          | Default
--------------------------------|--------|-----------|--------------------------------------|--------
$Q_{\mathrm{o},1}$              | [p.u.] | `wo1`     | Reactive-power command of device 1   |
$Q_{\mathrm{o},2}$              | [p.u.] | `wo2`     | Reactive-power command of device 2   |
$Q_{\mathrm{o},3}$              | [p.u.] | `wo3`     | Reactive-power command of device 3   |
$Q_{\mathrm{o},4}$              | [p.u.] | `wo4`     | Reactive-power command of device 4   |
$Q_{\mathrm{o},5}$              | [p.u.] | `wo5`     | Reactive-power command of device 5   |
$Q_{\mathrm{o},6}$              | [p.u.] | `wo6`     | Reactive-power command of device 6   |
$Q_{\mathrm{o},7}$              | [p.u.] | `wo7`     | Reactive-power command of device 7   |
$Q_{\mathrm{o},8}$              | [p.u.] | `wo8`     | Reactive-power command of device 8   |
$Q_{\mathrm{o},9}$              | [p.u.] | `wo9`     | Reactive-power command of device 9   |
$Q_{\mathrm{o},10}$             | [p.u.] | `wo10`    | Reactive-power command of device 10  |
$P_{\mathrm{o},1}$              | [p.u.] | `po1`     | Active-power command of device 1     |
$P_{\mathrm{o},2}$              | [p.u.] | `po2`     | Active-power command of device 2     |
$P_{\mathrm{o},3}$              | [p.u.] | `po3`     | Active-power command of device 3     |
$P_{\mathrm{o},4}$              | [p.u.] | `po4`     | Active-power command of device 4     |
$P_{\mathrm{o},5}$              | [p.u.] | `po5`     | Active-power command of device 5     |
$P_{\mathrm{o},6}$              | [p.u.] | `po6`     | Active-power command of device 6     |
$P_{\mathrm{o},7}$              | [p.u.] | `po7`     | Active-power command of device 7     |
$P_{\mathrm{o},8}$              | [p.u.] | `po8`     | Active-power command of device 8     |
$P_{\mathrm{o},9}$              | [p.u.] | `po9`     | Active-power command of device 9     |
$P_{\mathrm{o},10}$             | [p.u.] | `po10`    | Active-power command of device 10    |
$I_r$                           | [p.u.] | `ir`      | Branch current, real component       | 0.0
$I_i$                           | [p.u.] | `ii`      | Branch current, imaginary component  | 0.0
$P$                             | [p.u.] | `p`       | Branch active power                  | 0.0
$Q$                             | [p.u.] | `q`       | Branch reactive power                | 0.0
$f$                             | [p.u.] | `freq`    | Bus frequency                        | 1.0
$V^\mathrm{aux}$                | [p.u.] | `vaux`    | Auxiliary voltage signal             | 0.0
$Q^\mathrm{aux}$                | [p.u.] | `qaux`    | Auxiliary reactive-power signal      | 0.0
$P^\mathrm{aux}$                | [p.u.] | `paux`    | Auxiliary active-power signal        | 0.0
$V^\mathrm{ref}$                | [p.u.] | `vref`    | Voltage reference                    | 0.0
$Q^\mathrm{ref}$                | [p.u.] | `qref`    | Reactive-power reference             | 0.0
$\phi^\mathrm{ref}$             | [rad]  | `pfaref`  | Power-factor angle reference         | 0.0
$P_\mathrm{plant}^\mathrm{ref}$ | [p.u.] | `pref`    | Plant active-power reference         | 0.0
$f^\mathrm{ref}$                | [p.u.] | `freqref` | Frequency reference                  | 0.0
$Q_{1}^\mathrm{ref}$            | [p.u.] | `wref1`   | Reactive-command offset of device 1  | 0.0
$Q_{2}^\mathrm{ref}$            | [p.u.] | `wref2`   | Reactive-command offset of device 2  | 0.0
$Q_{3}^\mathrm{ref}$            | [p.u.] | `wref3`   | Reactive-command offset of device 3  | 0.0
$Q_{4}^\mathrm{ref}$            | [p.u.] | `wref4`   | Reactive-command offset of device 4  | 0.0
$Q_{5}^\mathrm{ref}$            | [p.u.] | `wref5`   | Reactive-command offset of device 5  | 0.0
$Q_{6}^\mathrm{ref}$            | [p.u.] | `wref6`   | Reactive-command offset of device 6  | 0.0
$Q_{7}^\mathrm{ref}$            | [p.u.] | `wref7`   | Reactive-command offset of device 7  | 0.0
$Q_{8}^\mathrm{ref}$            | [p.u.] | `wref8`   | Reactive-command offset of device 8  | 0.0
$Q_{9}^\mathrm{ref}$            | [p.u.] | `wref9`   | Reactive-command offset of device 9  | 0.0
$Q_{10}^\mathrm{ref}$           | [p.u.] | `wref10`  | Reactive-command offset of device 10 | 0.0
$P_{1}^\mathrm{ref}$            | [p.u.] | `pref1`   | Active-command offset of device 1    | 0.0
$P_{2}^\mathrm{ref}$            | [p.u.] | `pref2`   | Active-command offset of device 2    | 0.0
$P_{3}^\mathrm{ref}$            | [p.u.] | `pref3`   | Active-command offset of device 3    | 0.0
$P_{4}^\mathrm{ref}$            | [p.u.] | `pref4`   | Active-command offset of device 4    | 0.0
$P_{5}^\mathrm{ref}$            | [p.u.] | `pref5`   | Active-command offset of device 5    | 0.0
$P_{6}^\mathrm{ref}$            | [p.u.] | `pref6`   | Active-command offset of device 6    | 0.0
$P_{7}^\mathrm{ref}$            | [p.u.] | `pref7`   | Active-command offset of device 7    | 0.0
$P_{8}^\mathrm{ref}$            | [p.u.] | `pref8`   | Active-command offset of device 8    | 0.0
$P_{9}^\mathrm{ref}$            | [p.u.] | `pref9`   | Active-command offset of device 9    | 0.0
$P_{10}^\mathrm{ref}$           | [p.u.] | `pref10`  | Active-command offset of device 10   | 0.0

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
  V^\mathrm{ldc} &\leftarrow \sqrt{(V_r - R_c k_\mathrm{base}I_r + X_c k_\mathrm{base}I_i)^2 + (V_i - R_c k_\mathrm{base}I_i - X_c k_\mathrm{base}I_r)^2} \\
  V^\mathrm{meas} &\leftarrow s_\mathrm{comp}V^\mathrm{ldc} + (1 - s_\mathrm{comp})(E_C + K_c k_\mathrm{base}Q) \\
  Q^\mathrm{meas} &\leftarrow k_\mathrm{base}Q \\
  P^\mathrm{meas} &\leftarrow k_\mathrm{base}P \\
  Q^\mathrm{ext} &\leftarrow \dfrac{\sum_k Q_{\mathrm{o},k}}{\sum_k K_{\mathrm{w},k}} \\
  P^\mathrm{ext} &\leftarrow \begin{cases} \dfrac{\sum_k P_{\mathrm{o},k}}{\sum_k K_{\mathrm{z},k}} & s_\mathrm{freq} = 1 \\ 0 & s_\mathrm{freq} = 0 \end{cases} \\
  Q^\mathrm{PI} &\leftarrow k_\mathrm{base}Q^\mathrm{ext} \\
  x_Q^\mathrm{lag} &\leftarrow Q^\mathrm{PI} \\
  x_Q^\mathrm{PI} &\leftarrow Q^\mathrm{PI} \\
  x_P^\mathrm{PI} &\leftarrow \begin{cases} k_\mathrm{base}P^\mathrm{ext} & s_\mathrm{freq} = 1 \\ \text{clamp}(P^\mathrm{meas};\, P^{\min}, P^{\max}) & s_\mathrm{freq} = 0 \end{cases} \\
  e_f &\leftarrow \text{deadband2}\left(\omega_0(f^\mathrm{ref} - f);\, \omega_0 D_\mathrm{bd1}^f, \omega_0 D_\mathrm{bd2}^f\right) \\
  e_P^\mathrm{lim} &\leftarrow s_\mathrm{freq}\,\text{clamp}\left(k_\mathrm{base}P_\mathrm{plant}^\mathrm{ref} + k_\mathrm{base}P^\mathrm{aux} - P^\mathrm{meas} + \dfrac{1}{\omega_0}\text{droop}(e_f; D_\mathrm{dn}, D_\mathrm{up});\, e_P^{\min}, e_P^{\max}\right) \\
  P^\mathrm{PI} &\leftarrow \text{clamp}(K_\mathrm{pg}e_P^\mathrm{lim} + x_P^\mathrm{PI};\, P^{\min}, P^{\max}) \\
  P^\mathrm{lag} &\leftarrow P^\mathrm{PI}
\end{aligned}
```

## Monitors

Monitor | Units  | Description                         | Note
--------|--------|-------------------------------------|-----------------------------------
`wext`  | [p.u.] | Plant reactive-power command        | $Q^\mathrm{ext}$ (system base)
`pext`  | [p.u.] | Plant active-power command          | $P^\mathrm{ext}$ (system base)
`vmeas` | [p.u.] | Filtered control voltage            | $V^\mathrm{meas}$
`qmeas` | [p.u.] | Filtered reactive power             | $Q^\mathrm{meas}$ (component base)
`pmeas` | [p.u.] | Filtered active power               | $P^\mathrm{meas}$ (component base)
`wo1`   | [p.u.] | Reactive-power command of device 1  | $Q_{\mathrm{o},1}$ (system base)
`wo2`   | [p.u.] | Reactive-power command of device 2  | $Q_{\mathrm{o},2}$ (system base)
`wo3`   | [p.u.] | Reactive-power command of device 3  | $Q_{\mathrm{o},3}$ (system base)
`wo4`   | [p.u.] | Reactive-power command of device 4  | $Q_{\mathrm{o},4}$ (system base)
`wo5`   | [p.u.] | Reactive-power command of device 5  | $Q_{\mathrm{o},5}$ (system base)
`wo6`   | [p.u.] | Reactive-power command of device 6  | $Q_{\mathrm{o},6}$ (system base)
`wo7`   | [p.u.] | Reactive-power command of device 7  | $Q_{\mathrm{o},7}$ (system base)
`wo8`   | [p.u.] | Reactive-power command of device 8  | $Q_{\mathrm{o},8}$ (system base)
`wo9`   | [p.u.] | Reactive-power command of device 9  | $Q_{\mathrm{o},9}$ (system base)
`wo10`  | [p.u.] | Reactive-power command of device 10 | $Q_{\mathrm{o},10}$ (system base)
`po1`   | [p.u.] | Active-power command of device 1    | $P_{\mathrm{o},1}$ (system base)
`po2`   | [p.u.] | Active-power command of device 2    | $P_{\mathrm{o},2}$ (system base)
`po3`   | [p.u.] | Active-power command of device 3    | $P_{\mathrm{o},3}$ (system base)
`po4`   | [p.u.] | Active-power command of device 4    | $P_{\mathrm{o},4}$ (system base)
`po5`   | [p.u.] | Active-power command of device 5    | $P_{\mathrm{o},5}$ (system base)
`po6`   | [p.u.] | Active-power command of device 6    | $P_{\mathrm{o},6}$ (system base)
`po7`   | [p.u.] | Active-power command of device 7    | $P_{\mathrm{o},7}$ (system base)
`po8`   | [p.u.] | Active-power command of device 8    | $P_{\mathrm{o},8}$ (system base)
`po9`   | [p.u.] | Active-power command of device 9    | $P_{\mathrm{o},9}$ (system base)
`po10`  | [p.u.] | Active-power command of device 10   | $P_{\mathrm{o},10}$ (system base)
