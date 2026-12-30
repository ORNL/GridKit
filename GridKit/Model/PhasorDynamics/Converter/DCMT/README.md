# DCMT

DCMT is one pole of the Intermountain Power Project DC line between the
line-commutated converters at Intermountain and Adelanto. The power schedule
follows the generation at Intermountain and gives the current order of both
converters.

## Notes

- PowerWorld splits the pole into three models: MTDC_IPP for the power and
  current schedule, and CONV_IntMtnPP and CONV_Adelanto for the converters.
- Bus 1 is the Intermountain end and bus 2 the Adelanto end. The DC current
  does not reverse.
- The schedule covers both poles. `udcother` reads `udcpole` of the other pole.
- `tripg1` and `tripg2` are 1 after a change of the generator status. `tripm1`
  and `tripm2` are 1 while the line to MONA is open.
- The state file must obey the bridge equations: the terminal currents follow
  from `udc` and `idc`.
- Lags and rate limits replace the periodic samples and the minimum over one
  cycle of PowerWorld.
- The current schedule falls by at most 48 A in 0.03 s. PowerWorld repeats the
  earlier schedule after a larger decrease and does not release it.
- The DC voltage input of the schedule is constant from a voltage below 375 kV
  until one above 425 kV. PowerWorld exchanges the two values.
- The frequency integrator acts at every current. PowerWorld limits it to the
  maximum current.
- Wind step 1 acts only if the initial wind power is at least 40 MW. PowerWorld
  has no such condition.

## Block Diagram

![DCMT LCC DC line block diagram](../../../../../docs/Figures/PhasorDynamics/DCMT/diagram.png)

Figure 1: DCMT LCC DC line model. Figure courtesy of the
[PowerWorld MTDC_IPP model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/HVDC%20MTDC_IPP.htm)
and the
[PowerWorld CONV_IntMtnPP and CONV_Adelanto model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/HVDC%20CONV_IntMtnPP%20and%20Conv_Adelanto.htm).

## Model Parameters

Symbol            | Units          | JSON             | Description                                            | Typical Value | Note
------------------|----------------|------------------|--------------------------------------------------------|---------------|----------------------------------------------------------
$I^\mathrm{rate}$ | [A]            | `Irate`          | DC current rating                                      | 1600.0        | Base of the DC currents
$N_R$             | [integer]      | `Nrect`          | Number of bridges in series, rectifier                 | 2             |
$N_I$             | [integer]      | `Ninv`           | Number of bridges in series, inverter                  | 2             |
$X_{cR}$          | [Ohm]          | `Xcr`            | Commutating reactance per bridge, rectifier            | 12.0          |
$X_{cI}$          | [Ohm]          | `Xci`            | Commutating reactance per bridge, inverter             | 12.0          |
$R_{cR}$          | [Ohm]          | `Rcr`            | Commutating resistance per bridge, rectifier           | 0.0           |
$R_{cI}$          | [Ohm]          | `Rci`            | Commutating resistance per bridge, inverter            | 0.0           |
$\tau_R$          | [p.u.]         | `Tapr`           | Total tap ratio of the rectifier transformer           | 0.97          |
$\tau_I$          | [p.u.]         | `Tapi`           | Total tap ratio of the inverter transformer            | 0.97          |
$U_{dR}$          | [kV]           | `Vdioder`        | Diode voltage drop per bridge, rectifier               | 0.0           |
$U_{dI}$          | [kV]           | `Vdiodei`        | Diode voltage drop per bridge, inverter                | 0.0           |
$R_\mathrm{dc}$   | [Ohm]          | `Rdc`            | Resistance of the DC line                              | 6.0           |
$L$               | [mH]           | `Ldc`            | Inductance of the DC line                              | 1000.0        |
$P_\mathrm{AC}$   | [MW]           | `MWOtherACinit`  | Initial flow to MONA and to the 230 kV bus             | 600.0         |
$V_{NR}$          | [kV]           | `VacNrect`       | Nominal valve-side voltage, rectifier                  | 206.28        |
$V_{NI}$          | [kV]           | `VacNinv`        | Nominal valve-side voltage, inverter                   | 202.43        |
$U_{NR}$          | [kV]           | `UdioNrect`      | Nominal ideal no-load DC voltage per bridge, rectifier | 278.58        |
$U_{NI}$          | [kV]           | `UdioNinv`       | Nominal ideal no-load DC voltage per bridge, inverter  | 273.38        |
$T_S$             | [s]            | `TIdref`         | Current order lag of the maximum angle                 | 0.01          |
$I_A^{\max}$      | [p.u.]         | `MaxIdcPU`       | Maximum current of the voltage-dependent limit         | 10.0          |
$I_A^{\min}$      | [p.u.]         | `MinForMaxIdcPU` | Minimum current of the voltage-dependent limit         | 1.2           |
$k_A$             | [-]            | `MaxIdcRatio`    | DC voltage per current of the voltage-dependent limit  | 0.6           |
$k_B$             | [-]            | `MinIdcRatio`    | Ratio of the lower bound to the current schedule       | 0.3           |
$I^{\max}$        | [p.u.]         | `IO_ABS_MAX`     | Maximum current order                                  | 2.4           |
$I_B^{\max}$      | [p.u.]         | `tempI3Max`      | Maximum lower bound of the current limit               | 0.5           |
$I_B^{\min}$      | [p.u.]         | `tempI3Min`      | Minimum lower bound of the current limit               | 0.3           |
$I^{\min}$        | [p.u.]         | `MinForIdcPU`    | Minimum current order                                  | 0.1           |
$\alpha_R^{\min}$ | [deg]          | `MinAnglerect`   | Minimum firing angle of the rectifier                  | 5.0           |
$\alpha_I^{\min}$ | [deg]          | `MinAngleinv`    | Minimum firing angle of the inverter                   | 101.0         |
$\delta_I$        | [p.u.]         | `id_margin`      | Current margin of the inverter                         | 0.1           | 0 at the rectifier
$T_{MI}$          | [s]            | `Tf_IDC`         | Measurement lag of the DC current                      | 0.001         |
$T_{MV}$          | [s]            | `Tf_VDC`         | Measurement lag of the DC voltage                      | 0.003         |
$T_M$             | [s]            | `Tf_VAC`         | Measurement lag of the AC voltage                      | 0.0           |
$K_i$             | [deg/(p.u. s)] | `Ki`             | Current control integral gain                          | -3567.31      |
$K_p$             | [deg/p.u.]     | `Kp`             | Current control proportional gain                      | -0.084709277  | Times the lookup of [Appendix A](#appendix-a-gain-lookup)
$T_\alpha$        | [s]            | `Tcalphas`       | Firing angle lag of the gain lookup                    | 0.003         |
$c_\gamma^{\max}$ | [-]            | `CosMinAngle`    | Cosine of the minimum extinction angle                 | 0.956         |
$r^{\max}$        | [deg]          | `UpRate`         | Maximum firing angle error                             | 6.0           |
$r^{\min}$        | [deg]          | `DownRate`       | Minimum firing angle error                             | -3.0          |
$K_\alpha$        | [1/s]          | `Tcf`            | Firing angle control gain                              | 1000.0        |
$K_\mathrm{cos}$  | [p.u.]         | `Kcosshift`      | Gain of the maximum angle on the current order         | 0.063         |
$K_E$             | [p.u.]         | `AmaxRGn`        | Current error gain of the maximum angle                | 0.15          |
$T_E$             | [s]            | `TAmaxRTC`       | Current error lag of the maximum angle                 | 0.012         |
$E^{\max}$        | [-]            | `AmaxRMax`       | Maximum current error signal of the maximum angle      | 0.015         |
$E^{\min}$        | [-]            | `AmaxRMin`       | Minimum current error signal of the maximum angle      | -0.05         |
$U^{\max}$        | [kV]           | `MaxVdc`         | Maximum measured DC voltage                            | 750.0         |
$U^{\min}$        | [kV]           | `MinVdc`         | Minimum measured DC voltage                            | -200.0        |
$T_d$             | [s]            | `TVDC_KVXdown`   | Current limit lag of the falling DC voltage            | 0.01          |
$T_{uR}$          | [s]            | `TVDC_KVXrect`   | Current limit lag of the rising DC voltage, rectifier  | 0.03          |
$T_{uI}$          | [s]            | `TVDC_KVXinv`    | Current limit lag of the rising DC voltage, inverter   | 0.04          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_S, T_{MI}, T_{MV}, T_M, T_\alpha, T_E, T_d, T_{uR}, T_{uI}\} \\
  I^\mathrm{rate}, N_R, N_I, \tau_R, \tau_I, L, V_{NR}, V_{NI}, U_{NR}, U_{NI}, k_A, K_\alpha &> 0 \\
  X_{cR}, X_{cI}, R_{cR}, R_{cI}, U_{dR}, U_{dI}, R_\mathrm{dc}, P_\mathrm{AC}, k_B, \delta_I, K_\mathrm{cos}, K_E &\ge 0 \\
  K_i, K_p &\le 0 \\
  0 &\le I_A^{\min} < I_A^{\max} \\
  0 &\le I_B^{\min} < I_B^{\max} \\
  0 &\le I^{\min} < I^{\max} \\
  0 &\le \alpha_R^{\min} < 59.827 \\
  0 &\le \alpha_I^{\min} < 180 \\
  0 &< c_\gamma^{\max} < 1 \\
  r^{\min} &< 0 < r^{\max} \\
  E^{\min} &< 0 < E^{\max} \\
  U^{\min} &< 0 < U^{\max} \\
  P_{\mathrm{gen}1} + P_{\mathrm{gen}2} &> 0 \quad \text{initially} \\
  c_0 &< c_\gamma^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  U_\mathrm{base}^\mathrm{dc} &= 500 \\
  I_\mathrm{base}^\mathrm{dc} &= 10^{-3}I^\mathrm{rate} \\
  S^\mathrm{base} &= U_\mathrm{base}^\mathrm{dc}I_\mathrm{base}^\mathrm{dc} \\
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  k_R, k_I &= \dfrac{3\sqrt{2}}{\pi U_\mathrm{base}^\mathrm{dc}}\left(\dfrac{N_R V_{NR}}{\tau_R}, \dfrac{N_I V_{NI}}{\tau_I}\right) \\
  \kappa_R, \kappa_I &= \dfrac{3\sqrt{2}}{\pi}\left(\dfrac{V_{NR}}{U_{NR}\tau_R}, \dfrac{V_{NI}}{U_{NI}\tau_I}\right) \\
  X_R, X_I &= \dfrac{3I_\mathrm{base}^\mathrm{dc}}{\pi U_\mathrm{base}^\mathrm{dc}}(N_R X_{cR}, N_I X_{cI}) \\
  R_R, R_I &= (X_R, X_I) + \dfrac{2I_\mathrm{base}^\mathrm{dc}}{U_\mathrm{base}^\mathrm{dc}}(N_R R_{cR}, N_I R_{cI}) \\
  u_{dR}, u_{dI} &= \dfrac{1}{U_\mathrm{base}^\mathrm{dc}}(N_R U_{dR}, N_I U_{dI}) \\
  R &= \dfrac{I_\mathrm{base}^\mathrm{dc}}{U_\mathrm{base}^\mathrm{dc}}R_\mathrm{dc} \\
  \omega_L &= \dfrac{10^3 U_\mathrm{base}^\mathrm{dc}}{L I_\mathrm{base}^\mathrm{dc}} \\
  u^{\min}, u^{\max} &= \dfrac{1}{U_\mathrm{base}^\mathrm{dc}}(U^{\min}, U^{\max}) \\
  b_0, b_1, b_2 &= \dfrac{0.75}{S^\mathrm{base}},\ 0.9999,\ 10^{-6}S^\mathrm{base} \\
  P_N, P^{\max}, P_M &= \dfrac{1}{S^\mathrm{base}}(200, 3200, 300) \\
  r_D, r_L &= \dfrac{1}{S^\mathrm{base}}\left(\dfrac{50}{0.035}, \dfrac{1}{0.104}\right) \\
  i_S^{\max}, i_W, r_N &= \dfrac{1}{I^\mathrm{rate}}\left(3680, 3720, \dfrac{48}{0.03}\right) \\
  g_1, g_2, g_3, g_4 &= 1,\ 0.75,\ 0.5,\ 0.25 \\
  T_1, T_2, T_3, T_4 &= 0.5,\ 0.4,\ 0.3,\ 0.2 \\
  K_G &= \dfrac{1}{k_\mathrm{base}(P_{\mathrm{gen}1} + P_{\mathrm{gen}2})}\left[\dfrac{1}{2b_2}\left(b_1 - \sqrt{b_1^2 - 4b_2(b_0 + i_\mathrm{dc}u_S - P_{FW})}\right) + \dfrac{P_\mathrm{AC}}{S^\mathrm{base}}\right] \quad \text{initially} \\
  m_1 &= \begin{cases} 1 & P_{FW} \ge 0.2P_N \text{ initially} \\
  0 & \text{otherwise} \end{cases} \\
  \Delta P &= i_\mathrm{dc}u_S - \text{min}\left(\text{max}(P_U, P_L), P^{\max}\right) \quad \text{initially} \\
  c_0 &= -\cos\dfrac{\pi\alpha_I^{\max}}{180} + \dfrac{K_\mathrm{cos}x_S}{\text{max}(\kappa_I V_{M2}, 0.05)} \quad \text{initially} \\
  x_E^{\max} &= \min(E^{\max}, c_\gamma^{\max} - c_0) \\
  i^{\max} &= 10 \\
  c^{\max} &= 0.999 \\
  T_R &= 0.01 \\
  T_r &= 5 \times 10^{-3} \\
  T_s &= 5 \times 10^{-3}
\end{aligned}
```

## Model Ports

Name       | Port   | Init  | Description
-----------|--------|-------|----------------------------------------
`bus1`     | Bus    | Known | Bus-1 terminal voltage; required
`bus2`     | Bus    | Known | Bus-2 terminal voltage; required
`pgen1`    | Input  | Known | Active power of generator INTERM1G
`pgen2`    | Input  | Known | Active power of generator INTERM2G
`pwind`    | Input  | Known | Active power of the wind plant
`freq`     | Input  | Known | Frequency of the Intermountain bus
`udcother` | Input  | Known | Measured DC voltage of the other pole
`tripg1`   | Input  | Known | Status change of generator INTERM1G
`tripg2`   | Input  | Known | Status change of generator INTERM2G
`tripm1`   | Input  | Known | Trip command of the first line to MONA
`tripm2`   | Input  | Known | Trip command of the second line to MONA
`udcpole`  | Output | Known | Measured DC voltage of this pole

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description                                           | Note
----------------|--------|-------------------------------------------------------|---------------------------------------------------------
$P_W$           | [p.u.] | Filtered wind power                                   | State 1 of MTDC_IPP; component base
$P_{Wk}$        | [p.u.] | Filtered wind power of step k                         | k = 1, ..., 4; states 2 to 5 of MTDC_IPP; component base
$x_k$           | [-]    | Normalized pickup timer of wind step k                | k = 1, ..., 4
$s_k$           | [-]    | Wind step k active                                    | k = 1, ..., 4
$y_k$           | [-]    | Normalized 40 s timer of wind step k                  | k = 1, ..., 4
$x_V$           | [-]    | Normalized timer of the low AC voltage                |
$s_O$           | [-]    | Wind current above its limit                          |
$x_O$           | [-]    | Normalized release timer of the wind current          |
$s_{Gj}$        | [-]    | Status of generator j changed                         | j = 1, 2
$t_{Gj}$        | [s]    | Time since the change of generator j                  | j = 1, 2
$P_{Gj}$        | [p.u.] | Filtered power of generator j                         | j = 1, 2; states 6 and 7 of MTDC_IPP; component base
$P_{Dj}$        | [p.u.] | Rate-limited power of generator j                     | j = 1, 2; component base
$P_A$           | [p.u.] | Filtered generation of the accumulated schedule       | State 8 of MTDC_IPP; component base
$P_B$           | [p.u.] | Filtered generation of the direct schedule            | State 9 of MTDC_IPP; component base
$n_D$           | [-]    | Delayed status of the lines to MONA                   |
$P_L$           | [p.u.] | Rate-limited minimum power                            | Component base
$s_V$           | [-]    | DC voltage input locked                               |
$u_U$           | [p.u.] | DC voltage input of both poles                        |
$s_J$           | [-]    | Fast filter of the DC voltage active                  |
$x_J$           | [-]    | Normalized timer of the fast filter                   |
$u_S$           | [p.u.] | Filtered DC voltage of both poles                     | State 10 of MTDC_IPP
$s_M$           | [-]    | Both lines to MONA open                               |
$x_M$           | [-]    | Normalized release timer of the open lines            |
$i_F$           | [p.u.] | Frequency integrator                                  |
$i_C$           | [p.u.] | Rate-limited frequency integrator                     |
$i_{N1}$        | [p.u.] | Current schedule at Intermountain                     |
$i_{N2}$        | [p.u.] | Current schedule at Adelanto                          | Communication delay of 0.02 s
$i_{MR}$        | [p.u.] | Measured current, rectifier                           | State 1 of CONV_IntMtnPP
$u_{MR}$        | [p.u.] | Measured DC voltage, rectifier                        | State 2 of CONV_IntMtnPP
$V_{M1}$        | [p.u.] | Filtered voltage of bus 1                             | State 3 of CONV_IntMtnPP
$\alpha_{MR}$   | [deg]  | Filtered firing angle, rectifier                      | State 4 of CONV_IntMtnPP
$x_R$           | [deg]  | Current control integrator, rectifier                 | State 6 of CONV_IntMtnPP
$\alpha_R$      | [deg]  | Firing angle of the rectifier                         | State 5 of CONV_IntMtnPP
$u_{VR}$        | [p.u.] | DC voltage of the current limit, rectifier            | State 9 of CONV_IntMtnPP
$w$             | [p.u.] | No-load voltage of the minimum angle                  | $Input/1000$ in Fig. 1
$v$             | [p.u.] | Rate-limited no-load voltage                          |
$q$             | [p.u.] | Rate-limited voltage change                           |
$s_D$           | [-]    | Special minimum angle active                          |
$x_D$           | [-]    | Normalized release timer of the special minimum angle |
$i_{MI}$        | [p.u.] | Measured current, inverter                            | State 1 of CONV_Adelanto
$u_{MI}$        | [p.u.] | Measured DC voltage, inverter                         | State 2 of CONV_Adelanto
$V_{M2}$        | [p.u.] | Filtered voltage of bus 2                             | State 3 of CONV_Adelanto
$\alpha_{MI}$   | [deg]  | Filtered firing angle, inverter                       | State 4 of CONV_Adelanto
$x_I$           | [deg]  | Current control integrator, inverter                  | State 6 of CONV_Adelanto
$\alpha_I$      | [deg]  | Firing angle of the inverter                          | State 5 of CONV_Adelanto
$x_S$           | [p.u.] | Current order signal of the maximum angle             | State 7 of CONV_Adelanto
$x_E$           | [p.u.] | Current error signal of the maximum angle             | State 8 of CONV_Adelanto
$u_{VI}$        | [p.u.] | DC voltage of the current limit, inverter             | State 9 of CONV_Adelanto
$i_\mathrm{dc}$ | [p.u.] | DC current                                            |

#### Algebraic

Symbol            | Units  | Description                          | Note
------------------|--------|--------------------------------------|---------------------
$P_S$             | [p.u.] | Power schedule of both poles         | Component base
$i_{OR}$          | [p.u.] | Current order of the rectifier       |
$i_{OI}$          | [p.u.] | Current order of the inverter        |
$u_R$             | [p.u.] | DC voltage of the rectifier          |
$u_I$             | [p.u.] | DC voltage of the inverter           |
$\alpha_I^{\max}$ | [deg]  | Maximum firing angle of the inverter | $maxangle$ in Fig. 1
$I_{r1}$          | [p.u.] | Real current into bus 1              | System base
$I_{i1}$          | [p.u.] | Imaginary current into bus 1         | System base
$I_{r2}$          | [p.u.] | Real current into bus 2              | System base
$I_{i2}$          | [p.u.] | Imaginary current into bus 2         | System base

### External Variables

#### Differential

None.

#### Algebraic

Symbol              | Units  | Description                             | Note
--------------------|--------|-----------------------------------------|---------------------------------
$V_{r1}$            | [p.u.] | Voltage of bus 1, real component        | Bus input `bus1`
$V_{i1}$            | [p.u.] | Voltage of bus 1, imaginary component   | Bus input `bus1`
$V_{r2}$            | [p.u.] | Voltage of bus 2, real component        | Bus input `bus2`
$V_{i2}$            | [p.u.] | Voltage of bus 2, imaginary component   | Bus input `bus2`
$P_{\mathrm{gen}1}$ | [p.u.] | Active power of generator INTERM1G      | Signal port `pgen1`; system base
$P_{\mathrm{gen}2}$ | [p.u.] | Active power of generator INTERM2G      | Signal port `pgen2`; system base
$P_\mathrm{wind}$   | [p.u.] | Active power of the wind plant          | Signal port `pwind`; system base
$f$                 | [p.u.] | Frequency of the Intermountain bus      | Signal port `freq`
$U_\mathrm{oth}$    | [kV]   | Measured DC voltage of the other pole   | Signal port `udcother`
$c_{G1}$            | [-]    | Status change of generator INTERM1G     | Signal port `tripg1`
$c_{G2}$            | [-]    | Status change of generator INTERM2G     | Signal port `tripg2`
$c_{M1}$            | [-]    | Trip command of the first line to MONA  | Signal port `tripm1`
$c_{M2}$            | [-]    | Trip command of the second line to MONA | Signal port `tripm2`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`latch`](../../../../CommonMath.md#latch), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum), [`sigmoid`](../../../../CommonMath.md#logistic-function).

Voltages, wind plant and generators:

```math
\begin{aligned}
  E_{C1} &= \sqrt{V_{r1}^2 + V_{i1}^2 + 10^{-12}} \\
  E_{C2} &= \sqrt{V_{r2}^2 + V_{i2}^2 + 10^{-12}} \\
  F(x) &= -b_2 x^2 + b_1 x - b_0 \\
  P_{FG} &= F\left(K_G k_\mathrm{base}(P_{\mathrm{gen}1} + P_{\mathrm{gen}2}) - \dfrac{P_\mathrm{AC}}{S^\mathrm{base}}\right) \\
  P_{FW} &= F(k_\mathrm{base}P_\mathrm{wind}) \\
  i_V &= \dfrac{k_\mathrm{base}P_\mathrm{wind}}{P_N E_{C1}} \\
  p_V &= \sigma\left(\dfrac{1}{1 - 0.9^2}(0.9^2 - E_{C1}^2)\right) \\
  p_O &= \sigma\left(\dfrac{1}{2}i_V - 1\right) \\
  q_O &= (1 - p_O)\,\sigma\left(s_O - \tfrac{1}{4}\right) \\
  h_1 &= \sigma\left(\dfrac{P_W}{P_N} - \dfrac{1}{4}\right)\left[1 - \sigma(x_V - 1)\right](1 - s_O) \\
  h_2 &= h_1\,\sigma\left(\dfrac{P_W}{P_N} - \dfrac{1}{2}\right) \\
  p_1 &= m_1\,\sigma\left(0.1 - \dfrac{P_W}{P_N}\right)\sigma(0.2 - i_V) \\
  p_2 &= h_2\,\sigma\left(\dfrac{1}{P_N}(0.25P_W - P_{FW})\right) \\
  p_3 &= h_1\,\sigma\left(\dfrac{1}{P_N}(0.5P_W - P_{FW})\right) \\
  p_4 &= h_2\,\sigma\left(\dfrac{1}{P_N}(0.75P_W - P_{FW})\right) \\
  a_k &= \sigma(x_k - 1) \quad k = 1, \dots, 4 \\
  q_k &= 1 - (1 - a_k)\left[1 - \sigma\left(s_k - \tfrac{1}{4}\right)\right] \quad k = 1, \dots, 4 \\
  P_X &= \text{max}\left(\text{max}(s_1 P_{W1}, s_2 P_{W2}), \text{max}(s_3 P_{W3}, s_4 P_{W4})\right) \\
  z_j &= \sigma\left(c_{Gj} - \tfrac{1}{2}\right) \quad j = 1, 2 \\
  A_j &= s_{Gj}\,\sigma(40 - t_{Gj}) \quad j = 1, 2 \\
  B_j &= s_{Gj}\,\sigma(2.5 - t_{Gj})\left[1 - z_j\left(1 - \sigma(1 - t_{Gj})\right)\right] \quad j = 1, 2 \\
  C_1 &= s_{G2}\,\sigma(3 - t_{G2})(1 - A_1)(1 - z_1) \\
  C_2 &= s_{G1}\,\sigma(3 - t_{G1})(1 - A_2)(1 - z_2) \\
  P_{Yj} &= C_j(P_{Gj} - P_{Dj}) + (1 - C_j)A_j P_{Gj} \quad j = 1, 2
\end{aligned}
```

Power and current schedule:

```math
\begin{aligned}
  o_1, o_2 &= \sigma\left(c_{M1} - \tfrac{1}{2}\right),\ \sigma\left(c_{M2} - \tfrac{1}{2}\right) \\
  n_2 &= (1 - o_1)(1 - o_2) \\
  P_U &= \text{min}(P_B + P_W, P_A + P_W - P_{Y1} - P_{Y2} - P_X) \\
  P^{\min} &= (1 + n_2)P_M + P_W - P_X \\
  r_P &= r_L + 10^3(n_2 - n_D)^2 \\
  p_L &= \sigma\left(\dfrac{375}{U_\mathrm{base}^\mathrm{dc}} - u_{MR}\right) \\
  p_J &= \sigma\left(\left(\dfrac{U_\mathrm{base}^\mathrm{dc}}{100}\right)^2(u_U - u_S)^2 - 1\right) \\
  q_J &= \sigma\left(s_J - \tfrac{1}{4}\right) \\
  \Delta f &= f_\mathrm{base}(f - 1) \\
  i_N &= \dfrac{P_S}{u_S} + n_2\left[i_C + \dfrac{170}{I^\mathrm{rate}}\,\text{clamp}(\Delta f;\, -0.03, 0.03)\right] + \dfrac{500}{I^\mathrm{rate}}\,\text{deadband2}(\Delta f;\, -0.03, 0.03) \\
  p_W &= \sigma(i_N - i_W) \\
  q_M &= (1 - o_1 o_2)\,\sigma\left(s_M - \tfrac{1}{4}\right) \\
  f_F &= \dfrac{170}{I^\mathrm{rate}}\left[(1 - p_W)o_1 o_2\Delta f - 0.008p_W\right]
\end{aligned}
```

Converters, with the gain lookup $N(\alpha)$ of
[Appendix A](#appendix-a-gain-lookup):

```math
\begin{aligned}
  J(i, u) &= \text{clamp}\left(i;\, I^{\min}, \text{min}\left(\text{max}\left(\dfrac{u}{k_A}\,\text{clamp}(i;\, I_A^{\min}, I_A^{\max}), \text{clamp}(k_B i;\, I_B^{\min}, I_B^{\max})\right), I^{\max}\right)\right) \\
  e_R &= \text{clamp}(i_{OR} - i_{MR};\, -1, 1) \\
  e_I &= \text{clamp}(i_{OI} - i_{MI};\, -1, 1) \\
  p_D &= \sigma\left(\dfrac{1}{1 - 0.1}(0.1 - w)\right) \\
  q_D &= (1 - p_D)\,\sigma\left(s_D - \tfrac{1}{4}\right) \\
  \alpha_R^\mathrm{lo} &= \alpha_R^{\min} + s_D\left[\text{clamp}\left(\dfrac{100}{4630}\left(5000q + \dfrac{1250}{9}\right);\, \alpha_R^{\min}, 59.827\right) - \alpha_R^{\min}\right] \\
  c_1 &= \text{clamp}\left(\cos\dfrac{\pi\alpha_R}{180} - \dfrac{X_R i_\mathrm{dc}}{k_R E_{C1}};\, -c^{\max}, c^{\max}\right) \\
  c_2 &= \text{clamp}\left(-\cos\dfrac{\pi\alpha_I}{180} + \dfrac{X_I i_\mathrm{dc}}{k_I E_{C2}};\, -c^{\max}, c^{\max}\right)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{P}_W + \dfrac{1}{10}(P_{FW} - P_W) \\
  0 &= -\dot{P}_{Wk} + \dfrac{1}{10}\left[(1 - s_k)g_k P_{FW} - P_{Wk}\right] \quad k = 1, \dots, 4 \\
  0 &= -\dot{x}_k + \text{antiwindup}\left(x_k, \dfrac{p_k}{T_k} - \dfrac{1}{T_r}(1 - p_k)x_k;\, 0, 1\right) \quad k = 1, \dots, 4 \\
  0 &= -\dot{s}_k + \dfrac{1}{T_s}\text{latch}\left(s_k, a_k, \sigma(y_k - 1)\right) \quad k = 1, \dots, 4 \\
  0 &= -\dot{y}_k + \text{antiwindup}\left(y_k, \dfrac{q_k}{40} - \dfrac{1}{T_r}(1 - q_k)y_k;\, 0, 1\right) \quad k = 1, \dots, 4 \\
  0 &= -\dot{x}_V + \text{antiwindup}\left(x_V, \dfrac{p_V}{0.02} - \dfrac{1}{T_r}(1 - p_V)x_V;\, 0, 1\right) \\
  0 &= -\dot{s}_O + \dfrac{1}{T_s}\text{latch}\left(s_O, p_O, (1 - p_O)\,\sigma(x_O - 1)\right) \\
  0 &= -\dot{x}_O + \text{antiwindup}\left(x_O, \dfrac{q_O}{0.1} - \dfrac{1}{T_r}(1 - q_O)x_O;\, 0, 1\right) \\
  0 &= -\dot{s}_{Gj} + \dfrac{1}{T_s}\text{latch}(s_{Gj}, z_j, 0) \quad j = 1, 2 \\
  0 &= -\dot{t}_{Gj} + \text{antiwindup}(t_{Gj}, s_{Gj};\, 0, 41) \quad j = 1, 2 \\
  0 &= -\dot{P}_{Gj} + \dfrac{1}{10}\left[(1 - A_j)k_\mathrm{base}P_{\mathrm{gen}j} - P_{Gj}\right] \quad j = 1, 2 \\
  0 &= -\dot{P}_{Dj} + \text{clamp}\left(\dfrac{1}{T_R}(k_\mathrm{base}P_{\mathrm{gen}j} - P_{Dj});\, -r_D, r_D\right) \quad j = 1, 2 \\
  0 &= -\dot{P}_A + \dfrac{1}{10}(P_{FG} - P_A) \\
  0 &= -\dot{P}_B + \left\{\dfrac{1}{10} + \dfrac{1}{T_r}\left[1 - (1 - B_1)(1 - B_2)\right]\right\}(P_{FG} - P_B) \\
  0 &= -\dot{n}_D + \dfrac{1}{0.05}(n_2 - n_D) \\
  0 &= -\dot{P}_L + \text{clamp}\left(\dfrac{1}{T_R}\left[\text{min}(P_U, P^{\min}) - P_L\right];\, -r_P, r_P\right) \\
  0 &= -\dot{s}_V + \dfrac{1}{T_s}\text{latch}\left(s_V, p_L, \sigma\left(u_{MR} - \dfrac{425}{U_\mathrm{base}^\mathrm{dc}}\right)\right) \\
  0 &= -\dot{u}_U + \dfrac{1}{T_r}(1 - s_V)\left[\text{max}\left(u_{MR} + \dfrac{U_\mathrm{oth}}{U_\mathrm{base}^\mathrm{dc}}, \dfrac{150}{U_\mathrm{base}^\mathrm{dc}}\right) - u_U\right] \\
  0 &= -\dot{s}_J + \dfrac{1}{T_s}\text{latch}\left(s_J, p_J, \sigma(x_J - 1)\right) \\
  0 &= -\dot{x}_J + \text{antiwindup}\left(x_J, \dfrac{q_J}{0.2} - \dfrac{1}{T_r}(1 - q_J)x_J;\, 0, 1\right) \\
  0 &= -\dot{u}_S + \left(\dfrac{1}{0.3} + \dfrac{s_J}{\epsilon_T}\right)(u_U - u_S) \\
  0 &= -\dot{s}_M + \dfrac{1}{T_s}\text{latch}\left(s_M, o_1 o_2, (1 - o_1 o_2)\,\sigma(x_M - 1)\right) \\
  0 &= -\dot{x}_M + \text{antiwindup}\left(x_M, q_M - \dfrac{1}{T_r}(1 - q_M)x_M;\, 0, 1\right) \\
  0 &= -\dot{i}_F + s_M\,\text{antiwindup}\left(i_F, f_F;\, -\dfrac{2000}{I^\mathrm{rate}}, \dfrac{2000}{I^\mathrm{rate}}\right) - \dfrac{1}{T_r}(1 - s_M)i_F \\
  0 &= -\dot{i}_C + \text{clamp}\left(\dfrac{1}{T_R}(s_M i_F - i_C);\, -\dfrac{4800}{I^\mathrm{rate}}, \dfrac{4800}{I^\mathrm{rate}}\right) \\
  0 &= -\dot{i}_{N1} + \text{max}\left(\dfrac{1}{T_R}\left[\text{min}(i_N, i_S^{\max}) - i_{N1}\right], -r_N\right) \\
  0 &= -\dot{i}_{N2} + \dfrac{1}{0.02}(i_{N1} - i_{N2}) \\
  0 &= -\dot{i}_{MR} + \dfrac{1}{T_{MI}}(i_\mathrm{dc} - i_{MR}) \\
  0 &= -\dot{u}_{MR} + \dfrac{1}{T_{MV}}\left[\text{clamp}(u_R;\, u^{\min}, u^{\max}) - u_{MR}\right] \\
  0 &= -\dot{V}_{M1} + \dfrac{1}{T_M}(E_{C1} - V_{M1}) \\
  0 &= -\dot{\alpha}_{MR} + \dfrac{1}{T_\alpha}(\alpha_R - \alpha_{MR}) \\
  0 &= -\dot{x}_R + \text{antiwindup}(x_R, K_i e_R;\, \alpha_R^{\min}, 180) \\
  0 &= -\dot{\alpha}_R + \text{antiwindup}\left(\alpha_R, K_\alpha\,\text{clamp}\left(\text{clamp}\left(x_R + K_p N(\alpha_{MR})e_R;\, \alpha_R^\mathrm{lo}, 180\right) - \alpha_R;\, r^{\min}, r^{\max}\right);\, \alpha_R^\mathrm{lo}, 180\right) \\
  0 &= -\dot{u}_{VR} + \left[\dfrac{1}{T_d} + \left(\dfrac{1}{T_{uR}} - \dfrac{1}{T_d}\right)\sigma(u_{MR} - u_{VR})\right](u_{MR} - u_{VR}) \\
  0 &= -\dot{w} + f_\mathrm{base}(\kappa_R V_{M1} - w) \\
  0 &= -\dot{v} + \text{clamp}\left(\dfrac{1}{\epsilon_T}(w - v);\, -16.08, 9.6\left[1 + \sigma\left(\dfrac{250}{U_\mathrm{base}^\mathrm{dc}} - u_{MR}\right)\right]\right) \\
  0 &= -\dot{q} + \text{max}\left(\dfrac{1}{\epsilon_T}(w - v - q), -24\right) \\
  0 &= -\dot{s}_D + \dfrac{1}{T_s}\text{latch}\left(s_D, p_D, (1 - p_D)\,\sigma(x_D - 1)\right) \\
  0 &= -\dot{x}_D + \text{antiwindup}\left(x_D, q_D - \dfrac{1}{T_r}(1 - q_D)x_D;\, 0, 1\right) \\
  0 &= -\dot{i}_{MI} + \dfrac{1}{T_{MI}}(i_\mathrm{dc} - i_{MI}) \\
  0 &= -\dot{u}_{MI} + \dfrac{1}{T_{MV}}\left[\text{clamp}(u_I;\, u^{\min}, u^{\max}) - u_{MI}\right] \\
  0 &= -\dot{V}_{M2} + \dfrac{1}{T_M}(E_{C2} - V_{M2}) \\
  0 &= -\dot{\alpha}_{MI} + \dfrac{1}{T_\alpha}(\alpha_I - \alpha_{MI}) \\
  0 &= -\dot{x}_I + \text{min}\left(\text{max}\left(K_i(e_I - \delta_I), \dfrac{1}{\epsilon_T}(\alpha_I^{\min} - x_I)\right), \dfrac{1}{\epsilon_T}(\alpha_I^{\max} - x_I)\right) \\
  0 &= -\dot{\alpha}_I + \text{antiwindup}\left(\alpha_I, K_\alpha\,\text{clamp}\left(\text{clamp}\left(x_I + K_p N(\alpha_{MI})e_I;\, \alpha_I^{\min}, \alpha_I^{\max}\right) - \alpha_I;\, r^{\min}, r^{\max}\right);\, \alpha_I^{\min}, \alpha_I^{\max}\right) \\
  0 &= -\dot{x}_S + \dfrac{1}{T_S}(2i_{OI} - x_S) \\
  0 &= -\dot{x}_E + \text{antiwindup}\left(x_E, \dfrac{1}{T_E}\left[K_E(i_{OI} - i_{MI}) - x_E\right];\, E^{\min}, x_E^{\max}\right) \\
  0 &= -\dot{u}_{VI} + \left[\dfrac{1}{T_d} + \left(\dfrac{1}{T_{uI}} - \dfrac{1}{T_d}\right)\sigma(u_{MI} - u_{VI})\right](u_{MI} - u_{VI}) \\
  0 &= -\dot{i}_\mathrm{dc} + \text{antiwindup}\left(i_\mathrm{dc}, \omega_L(u_R - R i_\mathrm{dc} - u_I);\, 0, i^{\max}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -P_S + \text{min}\left(\text{max}(P_U, P_L), P^{\max}\right) + \Delta P \\
  0 &= -i_{OR} + J(i_{N1}, u_{VR}) \\
  0 &= -i_{OI} + J(i_{N2}, u_{VI}) \\
  0 &= -u_R + k_R E_{C1}\cos\dfrac{\pi\alpha_R}{180} - u_{dR} - R_R i_\mathrm{dc} \\
  0 &= -u_I - k_I E_{C2}\cos\dfrac{\pi\alpha_I}{180} + u_{dI} + R_I i_\mathrm{dc} \\
  0 &= -\alpha_I^{\max} + \dfrac{180}{\pi}\arccos\left[-\text{max}\left(c_0 + x_E - \dfrac{K_\mathrm{cos}x_S}{\text{max}(\kappa_I V_{M2}, 0.05)}, 0\right)\right] \\
  0 &= -k_\mathrm{base}I_{r1} - \dfrac{k_R i_\mathrm{dc}}{E_{C1}}\left(c_1 V_{r1} + \sqrt{1 - c_1^2}\,V_{i1}\right) \\
  0 &= -k_\mathrm{base}I_{i1} - \dfrac{k_R i_\mathrm{dc}}{E_{C1}}\left(c_1 V_{i1} - \sqrt{1 - c_1^2}\,V_{r1}\right) \\
  0 &= -k_\mathrm{base}I_{r2} + \dfrac{k_I i_\mathrm{dc}}{E_{C2}}\left(c_2 V_{r2} - \sqrt{1 - c_2^2}\,V_{i2}\right) \\
  0 &= -k_\mathrm{base}I_{i2} + \dfrac{k_I i_\mathrm{dc}}{E_{C2}}\left(c_2 V_{i2} + \sqrt{1 - c_2^2}\,V_{r2}\right)
\end{aligned}
```

### External Equations

```math
\begin{aligned}
  U_\mathrm{pole} &= U_\mathrm{base}^\mathrm{dc}u_{MR} \\
  \Delta I_{r1}^\mathrm{bus} &+= I_{r1} \\
  \Delta I_{i1}^\mathrm{bus} &+= I_{i1} \\
  \Delta I_{r2}^\mathrm{bus} &+= I_{r2} \\
  \Delta I_{i2}^\mathrm{bus} &+= I_{i2}
\end{aligned}
```

## Initialization

### Initial Values

Symbol              | Units  | JSON         | Description                                         | Default
--------------------|--------|--------------|-----------------------------------------------------|--------
$I_{r1}$            | [p.u.] | `ir1`        | Initial real current into bus 1 on system base      |
$I_{i1}$            | [p.u.] | `ii1`        | Initial imaginary current into bus 1 on system base |
$I_{r2}$            | [p.u.] | `ir2`        | Initial real current into bus 2 on system base      |
$I_{i2}$            | [p.u.] | `ii2`        | Initial imaginary current into bus 2 on system base |
                    | -      | `in_service` | Initial service status                              | `true`
$U_\mathrm{pole}$   | [kV]   | `udcpole`    | Measured DC voltage of this pole                    |
$U_\mathrm{dc}$     | [kV]   | `udc`        | Initial DC voltage of the rectifier                 |
$I_\mathrm{dc}$     | [kA]   | `idc`        | Initial current of the DC line                      |
$P_{\mathrm{gen}1}$ | [p.u.] | `pgen1`      | Active power of generator INTERM1G                  | 0.0
$P_{\mathrm{gen}2}$ | [p.u.] | `pgen2`      | Active power of generator INTERM2G                  | 0.0
$P_\mathrm{wind}$   | [p.u.] | `pwind`      | Active power of the wind plant                      | 0.0
$f$                 | [p.u.] | `freq`       | Frequency of the Intermountain bus                  | 1.0
$U_\mathrm{oth}$    | [kV]   | `udcother`   | Measured DC voltage of the other pole               | 0.0
$c_{G1}$            | [-]    | `tripg1`     | Status change of generator INTERM1G                 | 0.0
$c_{G2}$            | [-]    | `tripg2`     | Status change of generator INTERM2G                 | 0.0
$c_{M1}$            | [-]    | `tripm1`     | Trip command of the first line to MONA              | 0.0
$c_{M2}$            | [-]    | `tripm2`     | Trip command of the second line to MONA             | 0.0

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
  u_R &\leftarrow \dfrac{U_\mathrm{dc}}{U_\mathrm{base}^\mathrm{dc}} \\
  i_\mathrm{dc} &\leftarrow \dfrac{I_\mathrm{dc}}{I_\mathrm{base}^\mathrm{dc}} \\
  u_I &\leftarrow u_R - R i_\mathrm{dc} \\
  \alpha_R &\leftarrow \dfrac{180}{\pi}\arccos\left[\dfrac{1}{k_R E_{C1}}(u_R + u_{dR} + R_R i_\mathrm{dc})\right] \\
  \alpha_I &\leftarrow \dfrac{180}{\pi}\arccos\left[-\dfrac{1}{k_I E_{C2}}(u_I - u_{dI} - R_I i_\mathrm{dc})\right] \\
  i_{MR} &\leftarrow i_\mathrm{dc} \\
  u_{MR} &\leftarrow u_R \\
  V_{M1} &\leftarrow E_{C1} \\
  \alpha_{MR} &\leftarrow \alpha_R \\
  x_R &\leftarrow \alpha_R \\
  u_{VR} &\leftarrow u_{MR} \\
  w &\leftarrow \kappa_R V_{M1} \\
  v &\leftarrow w \\
  q &\leftarrow 0 \\
  s_D &\leftarrow 0 \\
  x_D &\leftarrow 0 \\
  i_{MI} &\leftarrow i_\mathrm{dc} \\
  u_{MI} &\leftarrow u_I \\
  V_{M2} &\leftarrow E_{C2} \\
  \alpha_{MI} &\leftarrow \alpha_I \\
  \alpha_I^{\max} &\leftarrow \alpha_I + \text{ramp}(0) \\
  x_I &\leftarrow \alpha_I^{\max} \\
  i_{N1} &\leftarrow i_\mathrm{dc} \\
  i_{N2} &\leftarrow i_\mathrm{dc} \\
  i_{OR} &\leftarrow i_\mathrm{dc} \\
  i_{OI} &\leftarrow i_\mathrm{dc} \\
  x_S &\leftarrow 2i_{OI} \\
  x_E &\leftarrow 0 \\
  u_{VI} &\leftarrow u_{MI} \\
  u_U &\leftarrow u_{MR} + \dfrac{U_\mathrm{oth}}{U_\mathrm{base}^\mathrm{dc}} \\
  u_S &\leftarrow u_U \\
  P_W &\leftarrow P_{FW} \\
  P_{Wk} &\leftarrow g_k P_{FW} \quad k = 1, \dots, 4 \\
  x_k &\leftarrow 0 \quad k = 1, \dots, 4 \\
  s_k &\leftarrow 0 \quad k = 1, \dots, 4 \\
  y_k &\leftarrow 0 \quad k = 1, \dots, 4 \\
  x_V &\leftarrow 0 \\
  s_O &\leftarrow 0 \\
  x_O &\leftarrow 0 \\
  s_{Gj} &\leftarrow 0 \quad j = 1, 2 \\
  t_{Gj} &\leftarrow 0 \quad j = 1, 2 \\
  P_{Gj} &\leftarrow k_\mathrm{base}P_{\mathrm{gen}j} \quad j = 1, 2 \\
  P_{Dj} &\leftarrow k_\mathrm{base}P_{\mathrm{gen}j} \quad j = 1, 2 \\
  P_A &\leftarrow P_{FG} \\
  P_B &\leftarrow P_{FG} \\
  n_D &\leftarrow n_2 \\
  P_L &\leftarrow \text{min}(P_U, P^{\min}) \\
  P_S &\leftarrow i_\mathrm{dc}u_S \\
  s_V &\leftarrow 0 \\
  s_J &\leftarrow 0 \\
  x_J &\leftarrow 0 \\
  s_M &\leftarrow 0 \\
  x_M &\leftarrow 0 \\
  i_F &\leftarrow 0 \\
  i_C &\leftarrow 0
\end{aligned}
```

## Monitors

Monitor   | Units  | Description                      | Note
----------|--------|----------------------------------|------------
`p1`      | [p.u.] | Active power into bus 1          | System base
`q1`      | [p.u.] | Reactive power into bus 1        | System base
`p2`      | [p.u.] | Active power into bus 2          | System base
`q2`      | [p.u.] | Reactive power into bus 2        | System base
`udcrect` | [kV]   | DC voltage of the rectifier      |
`udcinv`  | [kV]   | DC voltage of the inverter       |
`idc`     | [kA]   | DC current from bus 1 to bus 2   |
`alpha`   | [deg]  | Firing angle of the rectifier    |
`gamma`   | [deg]  | Extinction angle of the inverter |
`psched`  | [MW]   | Power schedule of both poles     |

## Appendix A: Gain Lookup

The lookup $N(\alpha)$ passes through the points $N_0$ to $N_{16}$ of Fig. 1. It
uses the smooth [`linseg`](../../../../CommonMath.md#linear-segment) and
[`ramp`](../../../../CommonMath.md#ramp).

j | $N_j$ | j  | $N_j$ | j  | $N_j$
--|-------|----|-------|----|------
0 | 1007  | 6  | 600   | 12 | 449
1 | 901   | 7  | 565   | 13 | 434
2 | 815   | 8  | 536   | 14 | 421
3 | 746   | 9  | 510   | 15 | 409
4 | 689   | 10 | 488   | 16 | 398
5 | 641   | 11 | 467   |    |

```math
\begin{aligned}
  \xi(\alpha) &= \dfrac{50}{128}\left[\alpha - 2\,\text{ramp}(\alpha - 90)\right] - 7 \\
  N(\alpha) &= N_0 + \sum_{j=1}^{16} \text{linseg}\left(\xi(\alpha);\, j - 1, j, N_j - N_{j-1}\right)
\end{aligned}
```
