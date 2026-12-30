# CHVDC2

CHVDC2 is a generic model of a DC line between two line-commutated converters.
The rectifier controls the DC current and the inverter operates at its maximum
firing angle, both inside voltage-dependent current limits.

## Notes

- Bus 1 is the rectifier end and bus 2 the inverter end. The DC current does
  not reverse.
- DC voltages are in per unit of `Vrate` and DC currents in per unit of
  `Irate`. The monitors give kV and kA.
- The parameters `Nrect` to `Rdc` come from the power flow. The transformer
  taps are constant.
- The state file must obey the bridge equations: the terminal currents follow
  from `udc` and `idc`, and `cosref` gives the initial firing angle of the
  inverter.
- A commutation failure shorts the inverter: its DC voltage and its AC current
  are zero. The next one requires that the extinction angle first exceeds
  `gamma_cf` again.
- PowerWorld ignores the capacitance if the DC circuit is too fast for its time
  step. Here `C` = 0 does this.

## Block Diagram

![CHVDC2 LCC DC line block diagram](../../../../../docs/Figures/PhasorDynamics/CHVDC2/diagram.png)

Figure 1: CHVDC2 LCC DC line model. Figure courtesy of the
[PowerWorld CHVDC2 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/DC%20Line%20CHVDC2.htm).

## Model Parameters

Symbol                       | Units          | JSON            | Description                                               | Typical Value | Note
-----------------------------|----------------|-----------------|-----------------------------------------------------------|---------------|------------------------------------------
$V^\mathrm{rate}$            | [kV]           | `Vrate`         | DC voltage rating                                         | 500.0         | Base of the DC voltages
$I^\mathrm{rate}$            | [A]            | `Irate`         | DC current rating                                         | 2000.0        | Base of the DC currents
$N_R$                        | [integer]      | `Nrect`         | Number of bridges in series, rectifier                    | 2             |
$N_I$                        | [integer]      | `Ninv`          | Number of bridges in series, inverter                     | 2             |
$X_{cR}$                     | [Ohm]          | `Xcr`           | Commutating reactance per bridge, rectifier               | 13.0          |
$X_{cI}$                     | [Ohm]          | `Xci`           | Commutating reactance per bridge, inverter                | 13.0          |
$R_{cR}$                     | [Ohm]          | `Rcr`           | Commutating resistance per bridge, rectifier              | 0.0           |
$R_{cI}$                     | [Ohm]          | `Rci`           | Commutating resistance per bridge, inverter               | 0.0           |
$D_R$                        | [kV]           | `Dbaser`        | Nominal valve-side voltage, rectifier                     | 213.0         |
$D_I$                        | [kV]           | `Dbasei`        | Nominal valve-side voltage, inverter                      | 209.0         |
$\tau_R$                     | [p.u.]         | `Tapr`          | Total tap ratio of the rectifier transformer              | 1.0           |
$\tau_I$                     | [p.u.]         | `Tapi`          | Total tap ratio of the inverter transformer               | 1.0           |
$U_{dR}$                     | [kV]           | `Vdioder`       | Diode voltage drop per bridge, rectifier                  | 0.0           |
$U_{dI}$                     | [kV]           | `Vdiodei`       | Diode voltage drop per bridge, inverter                   | 0.0           |
$R_\mathrm{dc}$              | [Ohm]          | `Rdc`           | Resistance of the DC line                                 | 5.0           |
$s_\mathrm{AC}$              | [boolean]      | `Flag`          | AC voltage-dependent current limits in service            | `true`        |
$T_{\alpha R}$               | [s]            | `Talpr`         | Firing angle lag of the rectifier                         | 0.01          |
$K_{iR}$                     | [deg/(p.u. s)] | `Kir`           | Current control integral gain, rectifier                  | 2000.0        |
$K_{pR}$                     | [deg/p.u.]     | `Kpr`           | Current control proportional gain, rectifier              | 60.0          |
$\alpha_R^{\max}$            | [deg]          | `Alpha_max_r`   | Maximum firing angle of the rectifier                     | 150.0         |
$\alpha_R^{\min}$            | [deg]          | `Alpha_min_r`   | Minimum firing angle of the rectifier                     | 5.0           |
$\delta_R$                   | [p.u.]         | `Idc_margin_r`  | Current margin of the rectifier                           | 0.0           |
$x_E^{\max}$                 | [-]            | `maxc`          | Maximum current error signal of the maximum angle         | 0.02          |
$x_E^{\min}$                 | [-]            | `minc`          | Minimum current error signal of the maximum angle         | -0.05         |
$r^{\max}$                   | [deg/s]        | `rmax`          | Maximum rate of the firing angles                         | 5000.0        |
$r^{\min}$                   | [deg/s]        | `rmin`          | Minimum rate of the firing angles                         | -1000.0       |
$T_M$                        | [s]            | `Tr`            | Measurement lag of DC currents and AC voltages            | 0.005         |
$T_{\alpha I}$               | [s]            | `Talpi`         | Firing angle lag of the inverter                          | 0.01          |
$K_{iI}$                     | [deg/(p.u. s)] | `Kii`           | Current control integral gain, inverter                   | 1000.0        |
$K_{pI}$                     | [deg/p.u.]     | `Kpi`           | Current control proportional gain, inverter               | 30.0          |
$K_\mathrm{cos}$             | [p.u.]         | `Kcos`          | Gain of the maximum angle on the current order            | 0.2           |
$K_F$                        | [p.u.]         | `Kref`          | Current order gain of the maximum angle                   | 1.0           |
$T_F$                        | [s]            | `Tref`          | Current order lag of the maximum angle                    | 0.02          |
$K_E$                        | [p.u.]         | `Kmax`          | Current error gain of the maximum angle                   | 0.1           |
$T_E$                        | [s]            | `Tmax`          | Current error lag of the maximum angle                    | 0.02          |
$c_\beta^{\max}$             | [-]            | `cosmin_i`      | Maximum cosine of the advance angle                       | 0.95          |
$\alpha_I^{\min}$            | [deg]          | `Alpha_min_i`   | Minimum firing angle of the inverter                      | 100.0         |
$\delta_I$                   | [p.u.]         | `Idc_margin_i`  | Current margin of the inverter                            | 0.1           | Above $\delta_R$
$I_1$                        | [p.u.]         | `Imax1`         | Current 1 of the DC voltage-dependent limit               | 0.3           |
$I_2$                        | [p.u.]         | `Imax2`         | Current 2 of the DC voltage-dependent limit               | 1.1           |
$U_1$                        | [p.u.]         | `V1`            | Voltage 1 of the DC voltage-dependent limit               | 0.2           |
$U_2$                        | [p.u.]         | `V2`            | Voltage 2 of the DC voltage-dependent limit               | 0.7           |
$T_{uR}$                     | [s]            | `Tur`           | Lag of the rising DC voltage, rectifier                   | 0.1           |
$T_{dR}$                     | [s]            | `Tdr`           | Lag of the falling DC voltage, rectifier                  | 0.02          |
$T_{uI}$                     | [s]            | `Tui`           | Lag of the rising DC voltage, inverter                    | 0.1           |
$T_{dI}$                     | [s]            | `Tdi`           | Lag of the falling DC voltage, inverter                   | 0.02          |
$I^{\max}$                   | [p.u.]         | `Imax_lim`      | Maximum AC voltage-dependent limit                        | 1.2           |
$I^{\min}$                   | [p.u.]         | `Imin_lim`      | Minimum AC voltage-dependent limit                        | 0.4           |
$e_V^{\max}$                 | [p.u.]         | `max_err`       | Maximum AC voltage error                                  | 0.1           |
$e_V^{\min}$                 | [p.u.]         | `min_err`       | Minimum AC voltage error                                  | -0.5          |
$T_\mathrm{vd}$              | [s]            | `Tvd`           | Integral time constant of the AC voltage-dependent limits | 0.1           |
$V_\mathrm{ac}^\mathrm{ref}$ | [p.u.]         | `Vac_ref`       | Voltage reference of the AC voltage-dependent limits      | 0.85          | Lowered to the smaller initial AC voltage
$\alpha_\mathrm{ram}$        | [deg]          | `alpha_max_ram` | Maximum angle of the minimum angle limiter                | 60.0          |
$T_W$                        | [s]            | `Tram`          | Washout time constant of the minimum angle limiter        | 0.2           |
$V_A$                        | [p.u.]         | `Vram`          | Voltage that starts the minimum angle limiter             | 0.7           |
$T_A$                        | [s]            | `Ttram`         | Minimum duration of the minimum angle limiter             | 0.1           |
$L$                          | [mH]           | `Lline`         | Inductance of the DC line                                 | 1200.0        |
$L_{sR}$                     | [mH]           | `Lsmr_rec`      | Inductance of the smoothing reactor, rectifier            | 300.0         |
$L_{sI}$                     | [mH]           | `Lsmr_inv`      | Inductance of the smoothing reactor, inverter             | 300.0         |
$C$                          | [uF]           | `C`             | Capacitance of the DC line                                | 26.0          | 0 disables
$\gamma_B$                   | [deg]          | `gamma_cf`      | Extinction angle that causes a commutation failure        | 10.0          | 0 disables
$T_B$                        | [s]            | `Tcf`           | Minimum duration of a commutation failure                 | 0.034         |
$V_B$                        | [p.u.]         | `Vac_ucf`       | Voltage above which the inverter recovers                 | 0.9           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_{\alpha R}, T_M, T_{\alpha I}, T_F, T_E, T_{uR}, T_{dR}, T_{uI}, T_{dI}, T_\mathrm{vd}, T_W, T_A, T_B\} \\
  V^\mathrm{rate}, I^\mathrm{rate}, N_R, N_I, D_R, D_I, \tau_R, \tau_I &> 0 \\
  X_{cR}, X_{cI}, R_{cR}, R_{cI}, U_{dR}, U_{dI}, R_\mathrm{dc}, L, L_{sR}, L_{sI}, C &\ge 0 \\
  L_R, L_I &> 0 \\
  K_{iR}, K_{pR}, K_{iI}, K_{pI}, K_\mathrm{cos}, K_F, K_E, \gamma_B &\ge 0 \\
  s_\mathrm{AC} &\in \{0, 1\} \\
  0 &\le \alpha_R^{\min} < \alpha_\mathrm{ram} \le \alpha_R^{\max} \le 180 \\
  0 &\le \alpha_I^{\min} < 180 \\
  0 &\le \delta_R < \delta_I \\
  x_E^{\min} &< 0 < x_E^{\max} \\
  r^{\min} &< 0 < r^{\max} \\
  0 &< c_\beta^{\max} < 1 \\
  0 &\le I_1 \le I_2 \\
  0 &\le U_1 < U_2 \\
  0 &\le I^{\min} < I^{\max} \\
  e_V^{\min} &< 0 < e_V^{\max} \\
  0 &\le V_A, V_B < 1
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  I_\mathrm{base}^\mathrm{dc} &= 10^{-3}I^\mathrm{rate} \\
  S^\mathrm{base} &= V^\mathrm{rate}I_\mathrm{base}^\mathrm{dc} \\
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  k_R, k_I &= \dfrac{3\sqrt{2}}{\pi V^\mathrm{rate}}\left(\dfrac{N_R D_R}{\tau_R}, \dfrac{N_I D_I}{\tau_I}\right) \\
  X_R, X_I &= \dfrac{3I_\mathrm{base}^\mathrm{dc}}{\pi V^\mathrm{rate}}(N_R X_{cR}, N_I X_{cI}) \\
  R_R, R_I &= (X_R, X_I) + \dfrac{2I_\mathrm{base}^\mathrm{dc}}{V^\mathrm{rate}}(N_R R_{cR}, N_I R_{cI}) \\
  u_{dR}, u_{dI} &= \dfrac{1}{V^\mathrm{rate}}(N_R U_{dR}, N_I U_{dI}) \\
  R &= \dfrac{I_\mathrm{base}^\mathrm{dc}}{V^\mathrm{rate}}R_\mathrm{dc} \\
  L_R, L_I &= \dfrac{1}{2}L + (L_{sR}, L_{sI}) + \dfrac{1750}{2\pi f_\mathrm{base}}(N_R X_{cR}, N_I X_{cI}) \\
  \omega_R, \omega_I &= \dfrac{10^3 V^\mathrm{rate}}{I_\mathrm{base}^\mathrm{dc}}\left(\dfrac{1}{L_R}, \dfrac{1}{L_I}\right) \\
  s_C, \omega_C &= \begin{cases} 1, \dfrac{10^6 I_\mathrm{base}^\mathrm{dc}}{C V^\mathrm{rate}} & C > 0 \\
  0, 0 & \text{otherwise} \end{cases} \\
  m_B &= \begin{cases} 1 & \gamma_B > 0 \\
  0 & \text{otherwise} \end{cases} \\
  h_B &= \max\left(1 - \cos\dfrac{\pi\gamma_B}{180}, 10^{-3}\right) \\
  V^\mathrm{ref} &= \min(V_\mathrm{ac}^\mathrm{ref}, E_{C1}, E_{C2}) \quad \text{initially} \\
  i^{\max} &= 10 \\
  c^{\max} &= 0.999 \\
  T_r &= 5 \times 10^{-3} \\
  T_s &= 5 \times 10^{-3}
\end{aligned}
```

## Model Ports

Name     | Port  | Init  | Description
---------|-------|-------|-----------------------------------------------
`bus1`   | Bus   | Known | Bus-1 terminal voltage; required
`bus2`   | Bus   | Known | Bus-2 terminal voltage; required
`idcref` | Input | Known | DC current reference
`iaux`   | Input | Known | Auxiliary current signal
`cosref` | Input | Known | Reference of the maximum angle of the inverter

## Model Variables

### Internal Variables

#### Differential

Symbol     | Units  | Description                                   | Note
-----------|--------|-----------------------------------------------|-----------------------------------------
$i_{MR}$   | [p.u.] | Measured current, rectifier                   | State 1 in Fig. 1
$u_{MR}$   | [p.u.] | Measured DC voltage, rectifier                | State 2 in Fig. 1
$V_{M1}$   | [p.u.] | Filtered voltage of bus 1                     | State 3 in Fig. 1
$i_{MI}$   | [p.u.] | Measured current, inverter                    | State 4 in Fig. 1
$u_{MI}$   | [p.u.] | Measured DC voltage, inverter                 | State 5 in Fig. 1
$V_{M2}$   | [p.u.] | Filtered voltage of bus 2                     | State 6 in Fig. 1
$x_R$      | [deg]  | Current control integrator, rectifier         | State 7 in Fig. 1
$\alpha_R$ | [deg]  | Firing angle of the rectifier                 | State 8 in Fig. 1
$x_W$      | [deg]  | Washout state of the minimum angle limiter    | State 9 in Fig. 1
$i_{AR}$   | [p.u.] | AC voltage-dependent limit, rectifier         | State 10 in Fig. 1
$x_I$      | [deg]  | Current control integrator, inverter          | State 11 in Fig. 1
$\alpha_I$ | [deg]  | Firing angle of the inverter                  | State 12 in Fig. 1
$x_F$      | [p.u.] | Current order signal of the maximum angle     | State 13 in Fig. 1
$x_E$      | [p.u.] | Current error signal of the maximum angle     | State 14 in Fig. 1
$i_{AI}$   | [p.u.] | AC voltage-dependent limit, inverter          | State 15 in Fig. 1
$i_R$      | [p.u.] | DC current of the rectifier                   | $I_{rect}$ in Fig. 1
$i_I$      | [p.u.] | DC current of the inverter                    | $-I_{inv}$ in Fig. 1
$u_C$      | [p.u.] | Voltage of the DC capacitance                 | $V_c$ in Fig. 1; constant with $s_C = 0$
$x_A$      | [-]    | Normalized timer of the minimum angle limiter |
$s_A$      | [-]    | Minimum angle limiter active                  | $Swtch$ in Fig. 1
$x_B$      | [-]    | Normalized timer of the commutation failure   |
$s_B$      | [-]    | Commutation failure active                    |
$s_F$      | [-]    | Extinction angle not yet recovered            |

#### Algebraic

Symbol              | Units  | Description                          | Note
--------------------|--------|--------------------------------------|---------------------------------
$u_R$               | [p.u.] | DC voltage of the rectifier          | $V_{rect}$ in Fig. 1
$u_I$               | [p.u.] | DC voltage of the inverter           | $V_{inv}$ in Fig. 1
$i_{\mathrm{ord}R}$ | [p.u.] | Current order of the rectifier       | $id\_ordr$ with $Iaux$ in Fig. 1
$i_{\mathrm{ord}I}$ | [p.u.] | Current order of the inverter        | $id\_ordi$ with $Iaux$ in Fig. 1
$\alpha_I^{\max}$   | [deg]  | Maximum firing angle of the inverter | Limit (*) in Fig. 1
$I_{r1}$            | [p.u.] | Real current into bus 1              | System base
$I_{i1}$            | [p.u.] | Imaginary current into bus 1         | System base
$I_{r2}$            | [p.u.] | Real current into bus 2              | System base
$I_{i2}$            | [p.u.] | Imaginary current into bus 2         | System base

### External Variables

#### Differential

None.

#### Algebraic

Symbol                       | Units  | Description                                    | Note
-----------------------------|--------|------------------------------------------------|-------------------------------------------
$V_{r1}$                     | [p.u.] | Voltage of bus 1, real component               | Bus input `bus1`
$V_{i1}$                     | [p.u.] | Voltage of bus 1, imaginary component          | Bus input `bus1`
$V_{r2}$                     | [p.u.] | Voltage of bus 2, real component               | Bus input `bus2`
$V_{i2}$                     | [p.u.] | Voltage of bus 2, imaginary component          | Bus input `bus2`
$I_\mathrm{dc}^\mathrm{ref}$ | [kA]   | DC current reference                           | Signal port `idcref`; $Idc\_ref$ in Fig. 1
$I_\mathrm{dc}^\mathrm{aux}$ | [kA]   | Auxiliary current signal                       | Signal port `iaux`; $Iaux$ in Fig. 1
$c^\mathrm{ref}$             | [-]    | Reference of the maximum angle of the inverter | Signal port `cosref`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`latch`](../../../../CommonMath.md#latch), [`linseg`](../../../../CommonMath.md#linear-segment), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum), [`sigmoid`](../../../../CommonMath.md#logistic-function).

```math
\begin{aligned}
  E_{C1} &= \sqrt{V_{r1}^2 + V_{i1}^2 + 10^{-12}} \\
  E_{C2} &= \sqrt{V_{r2}^2 + V_{i2}^2 + 10^{-12}} \\
  c_1 &= \text{clamp}\left(\cos\dfrac{\pi\alpha_R}{180} - \dfrac{X_R i_R}{k_R E_{C1}};\, -c^{\max}, c^{\max}\right) \\
  c_2 &= \text{clamp}\left(-\cos\dfrac{\pi\alpha_I}{180} + \dfrac{X_I i_I}{k_I E_{C2}};\, -c^{\max}, c^{\max}\right) \\
  c_\gamma &= -\cos\dfrac{\pi\alpha_I}{180} + \dfrac{2X_I i_I}{k_I E_{C2}} \\
  u_m &= s_C u_C + (1 - s_C)\dfrac{1}{L_R + L_I}\left[L_I\left(u_R - \dfrac{1}{2}R i_R\right) + L_R\left(u_I + \dfrac{1}{2}R i_I\right)\right] \\
  i_\mathrm{ref}, i_\mathrm{aux} &= \dfrac{1}{I_\mathrm{base}^\mathrm{dc}}(I_\mathrm{dc}^\mathrm{ref}, I_\mathrm{dc}^\mathrm{aux}) \\
  i_{VR} &= \text{min}\left(I_1 + \text{linseg}(u_{MR};\, U_1, U_2, I_2 - I_1), i_\mathrm{ref}\right) \\
  i_{VI} &= \text{min}\left(I_1 + \text{linseg}(u_{MI};\, U_1, U_2, I_2 - I_1), i_\mathrm{ref}\right) \\
  e_R &= i_{MR} + \delta_R - i_{\mathrm{ord}R} \\
  e_I &= i_{MI} + \delta_I - i_{\mathrm{ord}I} \\
  \alpha_R^\mathrm{lo} &= \alpha_R^{\min} + s_A\left[\text{clamp}(s_A\alpha_\mathrm{ram} - x_W;\, \alpha_R^{\min}, \alpha_\mathrm{ram}) - \alpha_R^{\min}\right] \\
  p_A &= \sigma\left(\dfrac{1}{1 - V_A^2}(V_A^2 - V_{M1}^2)\right) \\
  p_V &= \sigma\left(\dfrac{1}{1 - V_B^2}(V_B^2 - E_{C2}^2)\right) \\
  p_\gamma &= m_B\,\sigma\left(\dfrac{1}{h_B}\left(c_\gamma - \cos\dfrac{\pi\gamma_B}{180}\right)\right) \\
  q_k &= \sigma\left(s_k - \tfrac{1}{4}\right) \quad k \in \{A, B\} \\
  f_k &= \dfrac{q_k}{T_k} - \dfrac{1}{T_r}(1 - q_k)x_k \quad k \in \{A, B\}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{i}_{MR} + \dfrac{1}{T_M}(i_R - i_{MR}) \\
  0 &= -\dot{u}_{MR} + \left[\dfrac{1}{T_{dR}} + \left(\dfrac{1}{T_{uR}} - \dfrac{1}{T_{dR}}\right)\sigma(u_R - u_{MR})\right](u_R - u_{MR}) \\
  0 &= -\dot{V}_{M1} + \dfrac{1}{T_M}(E_{C1} - V_{M1}) \\
  0 &= -\dot{i}_{MI} + \dfrac{1}{T_M}(i_I - i_{MI}) \\
  0 &= -\dot{u}_{MI} + \left[\dfrac{1}{T_{dI}} + \left(\dfrac{1}{T_{uI}} - \dfrac{1}{T_{dI}}\right)\sigma(u_I - u_{MI})\right](u_I - u_{MI}) \\
  0 &= -\dot{V}_{M2} + \dfrac{1}{T_M}(E_{C2} - V_{M2}) \\
  0 &= -\dot{x}_R + \text{antiwindup}(x_R, K_{iR}e_R;\, \alpha_R^{\min}, \alpha_R^{\max}) \\
  0 &= -\dot{\alpha}_R + \text{antiwindup}\left(\alpha_R, \text{clamp}\left(\dfrac{1}{T_{\alpha R}}\left[\text{clamp}(x_R + K_{pR}e_R;\, \alpha_R^\mathrm{lo}, \alpha_R^{\max}) - \alpha_R\right];\, r^{\min}, r^{\max}\right);\, \alpha_R^\mathrm{lo}, \alpha_R^{\max}\right) \\
  0 &= -\dot{x}_W + \dfrac{1}{T_W}(s_A\alpha_\mathrm{ram} - x_W) \\
  0 &= -\dot{i}_{AR} + \text{min}\left(\text{max}\left(\dfrac{1}{T_\mathrm{vd}}\text{clamp}(V_{M1} - V^\mathrm{ref};\, e_V^{\min}, e_V^{\max}), \dfrac{1}{\epsilon_T}(I^{\min} - i_{AR})\right), \dfrac{1}{\epsilon_T}(I^{\max} - i_{AR})\right) \\
  0 &= -\dot{x}_I + \text{min}\left(\text{max}\left(K_{iI}e_I, \dfrac{1}{\epsilon_T}(\alpha_I^{\min} - x_I)\right), \dfrac{1}{\epsilon_T}(\alpha_I^{\max} - x_I)\right) \\
  0 &= -\dot{\alpha}_I + \text{antiwindup}\left(\alpha_I, \text{clamp}\left(\dfrac{1}{T_{\alpha I}}\left[\text{clamp}(x_I + K_{pI}e_I;\, \alpha_I^{\min}, \alpha_I^{\max}) - \alpha_I\right];\, r^{\min}, r^{\max}\right);\, \alpha_I^{\min}, \alpha_I^{\max}\right) \\
  0 &= -\dot{x}_F + \dfrac{1}{T_F}(K_F i_{\mathrm{ord}I} - x_F) \\
  0 &= -\dot{x}_E + \text{antiwindup}\left(x_E, \dfrac{1}{T_E}\left[K_E(i_{MI} - i_{\mathrm{ord}I}) - x_E\right];\, x_E^{\min}, x_E^{\max}\right) \\
  0 &= -\dot{i}_{AI} + \text{min}\left(\text{max}\left(\dfrac{1}{T_\mathrm{vd}}\text{clamp}(V_{M2} - V^\mathrm{ref};\, e_V^{\min}, e_V^{\max}), \dfrac{1}{\epsilon_T}(I^{\min} - i_{AI})\right), \dfrac{1}{\epsilon_T}(I^{\max} - i_{AI})\right) \\
  0 &= -\dot{i}_R + \text{antiwindup}\left(i_R, \omega_R\left(u_R - \dfrac{1}{2}R i_R - u_m\right);\, 0, i^{\max}\right) \\
  0 &= -\dot{i}_I + \text{antiwindup}\left(i_I, \omega_I\left(u_m - \dfrac{1}{2}R i_I - u_I\right);\, 0, i^{\max}\right) \\
  0 &= -\dot{u}_C + \omega_C(i_R - i_I) \\
  0 &= -\dot{x}_A + \text{antiwindup}(x_A, f_A;\, 0, 1) \\
  0 &= -\dot{s}_A + \dfrac{1}{T_s}\text{latch}\left(s_A, p_A, (1 - p_A)\,\sigma(x_A - 1)\right) \\
  0 &= -\dot{x}_B + \text{antiwindup}(x_B, f_B;\, 0, 1) \\
  0 &= -\dot{s}_B + \dfrac{1}{T_s}\text{latch}\left(s_B, p_\gamma(1 - s_F), (1 - p_V)\,\sigma(x_B - 1)\right) \\
  0 &= -\dot{s}_F + \dfrac{1}{T_s}\text{latch}\left(s_F, \sigma\left(s_B - \tfrac{9}{10}\right), (1 - q_B)(1 - p_\gamma)\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -u_R + k_R E_{C1}\cos\dfrac{\pi\alpha_R}{180} - u_{dR} - R_R i_R \\
  0 &= -u_I + (1 - s_B)\left(-k_I E_{C2}\cos\dfrac{\pi\alpha_I}{180} + u_{dI} + R_I i_I\right) \\
  0 &= -i_{\mathrm{ord}R} + (1 - s_\mathrm{AC})i_{VR} + s_\mathrm{AC}\,\text{min}(i_{VR}, i_{AR}) + i_\mathrm{aux} \\
  0 &= -i_{\mathrm{ord}I} + (1 - s_\mathrm{AC})i_{VI} + s_\mathrm{AC}\,\text{min}(i_{VI}, i_{AI}) + i_\mathrm{aux} \\
  0 &= -\alpha_I^{\max} + \text{max}\left(\alpha_I^{\min}, \dfrac{180}{\pi}\arccos\left[-\text{clamp}\left(c^\mathrm{ref} - \dfrac{K_\mathrm{cos}x_F}{\text{max}\left(V_{M2}/\tau_I, 0.05\right)} - x_E;\, 0, c_\beta^{\max}\right)\right]\right) \\
  0 &= -k_\mathrm{base}I_{r1} - \dfrac{k_R i_R}{E_{C1}}\left(c_1 V_{r1} + \sqrt{1 - c_1^2}\,V_{i1}\right) \\
  0 &= -k_\mathrm{base}I_{i1} - \dfrac{k_R i_R}{E_{C1}}\left(c_1 V_{i1} - \sqrt{1 - c_1^2}\,V_{r1}\right) \\
  0 &= -k_\mathrm{base}I_{r2} + (1 - s_B)\dfrac{k_I i_I}{E_{C2}}\left(c_2 V_{r2} - \sqrt{1 - c_2^2}\,V_{i2}\right) \\
  0 &= -k_\mathrm{base}I_{i2} + (1 - s_B)\dfrac{k_I i_I}{E_{C2}}\left(c_2 V_{i2} + \sqrt{1 - c_2^2}\,V_{r2}\right)
\end{aligned}
```

### External Equations

```math
\begin{aligned}
  \Delta I_{r1}^\mathrm{bus} &+= I_{r1} \\
  \Delta I_{i1}^\mathrm{bus} &+= I_{i1} \\
  \Delta I_{r2}^\mathrm{bus} &+= I_{r2} \\
  \Delta I_{i2}^\mathrm{bus} &+= I_{i2}
\end{aligned}
```

## Initialization

### Initial Values

Symbol                       | Units  | JSON         | Description                                         | Default
-----------------------------|--------|--------------|-----------------------------------------------------|--------
$I_{r1}$                     | [p.u.] | `ir1`        | Initial real current into bus 1 on system base      |
$I_{i1}$                     | [p.u.] | `ii1`        | Initial imaginary current into bus 1 on system base |
$I_{r2}$                     | [p.u.] | `ir2`        | Initial real current into bus 2 on system base      |
$I_{i2}$                     | [p.u.] | `ii2`        | Initial imaginary current into bus 2 on system base |
                             | -      | `in_service` | Initial service status                              | `true`
$U_\mathrm{dc}$              | [kV]   | `udc`        | Initial DC voltage of the rectifier                 |
$I_\mathrm{dc}$              | [kA]   | `idc`        | Initial current of the DC line                      |
$I_\mathrm{dc}^\mathrm{ref}$ | [kA]   | `idcref`     | DC current reference                                | 0.0
$I_\mathrm{dc}^\mathrm{aux}$ | [kA]   | `iaux`       | Auxiliary current signal                            | 0.0
$c^\mathrm{ref}$             | [-]    | `cosref`     | Reference of the maximum angle of the inverter      | 1.0

### Input Initialization

```math
\begin{aligned}
  V_{r1}, V_{i1} &\leftarrow \text{voltage of bus 1} \\
  V_{r2}, V_{i2} &\leftarrow \text{voltage of bus 2}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  u_R &\leftarrow \dfrac{U_\mathrm{dc}}{V^\mathrm{rate}} \\
  i_R &\leftarrow \dfrac{I_\mathrm{dc}}{I_\mathrm{base}^\mathrm{dc}} \\
  i_I &\leftarrow i_R \\
  u_C &\leftarrow u_R - \dfrac{1}{2}R i_R \\
  u_I &\leftarrow u_R - R i_R \\
  \alpha_R &\leftarrow \dfrac{180}{\pi}\arccos\left[\dfrac{1}{k_R E_{C1}}(u_R + u_{dR} + R_R i_R)\right] \\
  \alpha_I &\leftarrow \dfrac{180}{\pi}\arccos\left[-\dfrac{1}{k_I E_{C2}}(u_I - u_{dI} - R_I i_I)\right] \\
  i_{MR} &\leftarrow i_R \\
  u_{MR} &\leftarrow u_R \\
  V_{M1} &\leftarrow E_{C1} \\
  i_{MI} &\leftarrow i_I \\
  u_{MI} &\leftarrow u_I \\
  V_{M2} &\leftarrow E_{C2} \\
  i_{AR} &\leftarrow I^{\max} \\
  i_{AI} &\leftarrow I^{\max} \\
  i_{\mathrm{ord}R} &\leftarrow (1 - s_\mathrm{AC})i_{VR} + s_\mathrm{AC}\,\text{min}(i_{VR}, i_{AR}) + i_\mathrm{aux} \\
  i_{\mathrm{ord}I} &\leftarrow (1 - s_\mathrm{AC})i_{VI} + s_\mathrm{AC}\,\text{min}(i_{VI}, i_{AI}) + i_\mathrm{aux} \\
  x_R &\leftarrow \alpha_R - K_{pR}e_R \\
  x_F &\leftarrow K_F i_{\mathrm{ord}I} \\
  x_E &\leftarrow K_E(i_{MI} - i_{\mathrm{ord}I}) \\
  \alpha_I^{\max} &\leftarrow \alpha_I \\
  x_I &\leftarrow \alpha_I^{\max} \\
  x_W &\leftarrow 0 \\
  x_A &\leftarrow 0 \\
  s_A &\leftarrow 0 \\
  x_B &\leftarrow 0 \\
  s_B &\leftarrow 0 \\
  s_F &\leftarrow 0
\end{aligned}
```

## Monitors

Monitor   | Units  | Description                      | Note
----------|--------|----------------------------------|------------------------
`p1`      | [p.u.] | Active power into bus 1          | System base
`q1`      | [p.u.] | Reactive power into bus 1        | System base
`p2`      | [p.u.] | Active power into bus 2          | System base
`q2`      | [p.u.] | Reactive power into bus 2        | System base
`udcrect` | [kV]   | DC voltage of the rectifier      |
`udcinv`  | [kV]   | DC voltage of the inverter       |
`idcrect` | [kA]   | DC current of the rectifier      |
`idcinv`  | [kA]   | DC current of the inverter       |
`alpha`   | [deg]  | Firing angle of the rectifier    |
`gamma`   | [deg]  | Extinction angle of the inverter | 0 with $c_\gamma \ge 1$
`bypass`  | [-]    | Commutation failure active       |
