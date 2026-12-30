# EPCDC

EPCDC is a DC line between two line-commutated converters without firing angle
dynamics. The DC current and voltage follow their setpoints inside the bridge
characteristics, with voltage-dependent current limits, blocking and
bypassing.

## Notes

- Bus 1 is the rectifier end and bus 2 the inverter end. The DC current does
  not reverse.
- DC voltages are in per unit of $U_\mathrm{dc0}$ and DC currents in per unit of
  $I_\mathrm{dc0}$. The monitors give kV and kA.
- The parameters `ControlMode` to `Rcomp` come from the power flow. The
  transformer taps are constant.
- The AC currents go to zero with the AC voltage below $V^{\min}$.
- The DC current and voltage lag their setpoints by the minimum time constant,
  so that they do not jump at a fault.
- The state file must obey the bridge equations: `pref` and `udcref` must give
  `idc` and `udc`.
- The current limit of a converter follows the curve through `v3r` and `v4r`, or
  `v3i` and `v4i`, when the voltage rises and the other curve when it falls.
- The instantaneous bypass compares `vbypas` with the inverter voltage that
  would follow without bypass. A bypassed inverter takes no AC current.
- `rcut`, `alphamax`, `gammamax`, `accel` and `tpcmcu` are not used by
  PowerWorld and are not parameters here. The same applies to `tmeasi` and
  state 2 in Fig. 1, which no block reads.

## Block Diagram

![EPCDC LCC DC line block diagram](../../../../../docs/Figures/PhasorDynamics/EPCDC/diagram.png)

Figure 1: EPCDC LCC DC line model. Figure courtesy of the
[PowerWorld EPCDC model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/DC%20Line%20EPCDC.htm).

## Model Parameters

Symbol            | Units     | JSON                        | Description                                                        | Typical Value | Note
------------------|-----------|-----------------------------|--------------------------------------------------------------------|---------------|-------------------------------------------
$n_\mathrm{mode}$ | [integer] | `ControlMode`               | Control mode                                                       | 1             | 1 power; 2 current
$s_P$             | [boolean] | `PowerSpecifiedAtRectifier` | Terminal with the specified power                                  | `true`        | 1 rectifier; 0 inverter
$U_\mathrm{cm}$   | [kV]      | `VCMODE`                    | Inverter voltage below which power control becomes current control | 400.0         | At least 5 % of $U_\mathrm{dc0}$ in effect
$N_R$             | [integer] | `Nrect`                     | Number of bridges in series, rectifier                             | 2             |
$N_I$             | [integer] | `Ninv`                      | Number of bridges in series, inverter                              | 2             |
$X_{cR}$          | [Ohm]     | `Xcr`                       | Commutating reactance per bridge, rectifier                        | 13.0          |
$X_{cI}$          | [Ohm]     | `Xci`                       | Commutating reactance per bridge, inverter                         | 13.0          |
$R_{cR}$          | [Ohm]     | `Rcr`                       | Commutating resistance per bridge, rectifier                       | 0.0           |
$R_{cI}$          | [Ohm]     | `Rci`                       | Commutating resistance per bridge, inverter                        | 0.0           |
$D_R$             | [kV]      | `Dbaser`                    | Nominal valve-side voltage, rectifier                              | 213.0         |
$D_I$             | [kV]      | `Dbasei`                    | Nominal valve-side voltage, inverter                               | 209.0         |
$\tau_R$          | [p.u.]    | `Tapr`                      | Total tap ratio of the rectifier transformer                       | 1.0           |
$\tau_I$          | [p.u.]    | `Tapi`                      | Total tap ratio of the inverter transformer                        | 1.0           |
$U_{dR}$          | [kV]      | `Vdioder`                   | Diode voltage drop per bridge, rectifier                           | 0.0           |
$U_{dI}$          | [kV]      | `Vdiodei`                   | Diode voltage drop per bridge, inverter                            | 0.0           |
$R_\mathrm{dc}$   | [Ohm]     | `Rdc`                       | Resistance of the DC line                                          | 5.0           |
$R_\mathrm{comp}$ | [Ohm]     | `Rcomp`                     | Compounding resistance of the DC voltage reference                 | 0.0           |
$\alpha^{\min}$   | [deg]     | `alphamin`                  | Minimum firing angle of the rectifier                              | 5.0           |
$\gamma^{\min}$   | [deg]     | `gammamin`                  | Minimum extinction angle of the inverter                           | 15.0          |
$T_{MV}$          | [s]       | `tmeasv`                    | Measurement lag of the DC voltage                                  | 0.02          |
$T_{dR}$          | [s]       | `trdown`                    | Current limit lag of the falling DC voltage, rectifier             | 0.02          |
$T_{uR}$          | [s]       | `trup`                      | Current limit lag of the rising DC voltage, rectifier              | 0.2           |
$T_{dI}$          | [s]       | `tidown`                    | Current limit lag of the falling DC voltage, inverter              | 0.02          |
$T_{uI}$          | [s]       | `tiup`                      | Current limit lag of the rising DC voltage, inverter               | 0.2           |
$U_{1R}$          | [kV]      | `v1r`                       | Voltage 1 of the current limit, rectifier                          | 150.0         |
$U_{2R}$          | [kV]      | `v2r`                       | Voltage 2 of the current limit, rectifier                          | 300.0         |
$U_{3R}$          | [kV]      | `v3r`                       | Voltage 3 of the current limit, rectifier                          | 200.0         |
$U_{4R}$          | [kV]      | `v4r`                       | Voltage 4 of the current limit, rectifier                          | 350.0         |
$I_{1R}$          | [p.u.]    | `c1r`                       | Current 1 of the current limit, rectifier                          | 0.3           | On $I_\mathrm{dc0}$
$I_{2R}$          | [p.u.]    | `c2r`                       | Current 2 of the current limit, rectifier                          | 1.2           | On $I_\mathrm{dc0}$
$U_{1I}$          | [kV]      | `v1i`                       | Voltage 1 of the current limit, inverter                           | 150.0         |
$U_{2I}$          | [kV]      | `v2i`                       | Voltage 2 of the current limit, inverter                           | 300.0         |
$U_{3I}$          | [kV]      | `v3i`                       | Voltage 3 of the current limit, inverter                           | 200.0         |
$U_{4I}$          | [kV]      | `v4i`                       | Voltage 4 of the current limit, inverter                           | 350.0         |
$I_{1I}$          | [p.u.]    | `c1i`                       | Current 1 of the current limit, inverter                           | 0.3           | On $I_\mathrm{dc0}$
$I_{2I}$          | [p.u.]    | `c2i`                       | Current 2 of the current limit, inverter                           | 1.2           | On $I_\mathrm{dc0}$
$I^{\min}$        | [A]       | `cmin`                      | Minimum current order                                              | 100.0         |
$I^{\max}$        | [A]       | `cmax`                      | Maximum current order                                              | 2400.0        |
$V_{K1}$          | [p.u.]    | `vblock`                    | AC voltage of the instantaneous block, rectifier                   | 0.5           | 0 disables
$V_{KR}$          | [p.u.]    | `vunbl`                     | AC voltage above which the rectifier unblocks                      | 0.65          |
$T_1$             | [s]       | `tblock`                    | Minimum duration of the instantaneous block                        | 0.1           |
$V_{B1}$          | [p.u.]    | `vbypas`                    | DC voltage of the instantaneous bypass, inverter                   | 0.5           | On $U_\mathrm{dc0}$; 0 disables
$V_{BR}$          | [p.u.]    | `vunby`                     | AC voltage above which the inverter ends its bypass                | 0.65          |
$T_4$             | [s]       | `tbypas`                    | Minimum duration of the instantaneous bypass                       | 0.1           |
$T_7$             | [s]       | `tcmode`                    | Minimum duration of the forced current control                     | 0.1           |
$V_{K2}$          | [p.u.]    | `vdeblk`                    | AC voltage of the delayed block, rectifier                         | 0.6           | 0 disables
$T_2$             | [s]       | `tdeblk`                    | Pickup time of the delayed block                                   | 0.1           |
$T_3$             | [s]       | `treblk`                    | Release time of the delayed block                                  | 0.1           |
$V_{B2}$          | [p.u.]    | `vacbyp`                    | AC voltage of the delayed bypass, inverter                         | 0.6           | 0 disables
$T_5$             | [s]       | `tdebyp`                    | Pickup time of the delayed bypass                                  | 0.1           |
$T_6$             | [s]       | `tinbyp`                    | Release time of the delayed bypass                                 | 0.1           |
$V_{B3}$          | [p.u.]    | `vchange`                   | Sudden AC voltage drop of the instantaneous bypass, inverter       | 0.3           | 0 disables
$T_V$             | [s]       | `tvchange`                  | Time constant of the sudden change detector                        | 0.05          |
$\Delta I$        | [A]       | `imarg`                     | Current margin                                                     | 200.0         |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_{MV}, T_{dR}, T_{uR}, T_{dI}, T_{uI}, T_V, T_1, \dots, T_7\} \\
  n_\mathrm{mode} &\in \{1, 2\} \\
  s_P &\in \{0, 1\} \\
  U_\mathrm{dc0}, I_\mathrm{dc0}, N_R, N_I, X_{cR}, D_R, D_I, \tau_R, \tau_I &> 0 \\
  U_\mathrm{cm}, X_{cI}, R_{cR}, R_{cI}, U_{dR}, U_{dI}, R_\mathrm{dc}, R_\mathrm{comp}, \Delta I, V_{B3} &\ge 0 \\
  U_\mathrm{cm} &< U_\mathrm{dc0} \\
  0 &\le \alpha^{\min}, \gamma^{\min} < 90 \\
  0 &\le U_{1k} < U_{2k}, \quad U_{1k} \le U_{3k} < U_{4k}, \quad U_{2k} \le U_{4k} \quad k \in \{R, I\} \\
  0 &\le I_{1k} \le I_{2k} \quad k \in \{R, I\} \\
  0 &\le I^{\min} < I^{\max} \\
  0 &\le V_{K1}, V_{K2} \le V_{KR} < 1 \\
  0 &\le V_{B2} \le V_{BR} < 1 \\
  0 &\le V_{B1} < 1
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  S^\mathrm{base} &= U_\mathrm{dc0}I_\mathrm{dc0} \\
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  k_R, k_I &= \dfrac{3\sqrt{2}}{\pi U_\mathrm{dc0}}\left(\dfrac{N_R D_R}{\tau_R}, \dfrac{N_I D_I}{\tau_I}\right) \\
  X_R, X_I &= \dfrac{3I_\mathrm{dc0}}{\pi U_\mathrm{dc0}}(N_R X_{cR}, N_I X_{cI}) \\
  R_R, R_I &= (X_R, X_I) + \dfrac{2I_\mathrm{dc0}}{U_\mathrm{dc0}}(N_R R_{cR}, N_I R_{cI}) \\
  u_{dR}, u_{dI} &= \dfrac{1}{U_\mathrm{dc0}}(N_R U_{dR}, N_I U_{dI}) \\
  R, R_c &= \dfrac{I_\mathrm{dc0}}{U_\mathrm{dc0}}(R_\mathrm{dc}, R_\mathrm{comp}) \\
  u^{\min} &= 0.05 \\
  u_\mathrm{cm} &= \max\left(\dfrac{U_\mathrm{cm}}{U_\mathrm{dc0}}, u^{\min}\right) \\
  u_{jR}, u_{jI} &= \dfrac{1}{U_\mathrm{dc0}}(U_{jR}, U_{jI}) \quad j = 1, \dots, 4 \\
  i^{\min}, i^{\max}, \delta &= \dfrac{10^{-3}}{I_\mathrm{dc0}}(I^{\min}, I^{\max}, \Delta I) \\
  s_I &= \begin{cases} 1 & n_\mathrm{mode} = 2 \\
  0 & \text{otherwise} \end{cases} \\
  m_k &= \begin{cases} 1 & V_k > 0 \\
  0 & \text{otherwise} \end{cases} \quad k \in \{K1, K2, KR, B1, B2, B3, BR\} \\
  V^{\min} &= 0.05 \\
  c^{\max} &= 0.999 \\
  T_r &= 5 \times 10^{-3} \\
  T_s &= 5 \times 10^{-3}
\end{aligned}
```

## Model Ports

Name     | Port  | Init  | Description
---------|-------|-------|---------------------------------
`bus1`   | Bus   | Known | Bus-1 terminal voltage; required
`bus2`   | Bus   | Known | Bus-2 terminal voltage; required
`pref`   | Input | Known | Active power reference
`paux`   | Input | Known | Auxiliary power input
`udcref` | Input | Known | DC voltage reference

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description                                | Note
----------------|--------|--------------------------------------------|-----------------------
$u_{MI}$        | [p.u.] | Measured DC voltage, inverter              | State 1 in Fig. 1
$u_{MR}$        | [p.u.] | Measured DC voltage, rectifier             | State 3 in Fig. 1
$u_{LI}$        | [p.u.] | DC voltage of the current limit, inverter  | State 4 in Fig. 1
$u_{LR}$        | [p.u.] | DC voltage of the current limit, rectifier | State 5 in Fig. 1
$V_{M2}$        | [p.u.] | Filtered voltage of bus 2                  | State 6 in Fig. 1
$i_{LI}$        | [p.u.] | Current limit, inverter                    | Between the two curves
$i_{LR}$        | [p.u.] | Current limit, rectifier                   | Between the two curves
$i_\mathrm{dc}$ | [p.u.] | DC current                                 |
$u_L$           | [p.u.] | DC voltage set by the inverter             |
$u_R$           | [p.u.] | DC voltage of the rectifier                |
$s_1$           | [-]    | Instantaneous block                        |
$s_2$           | [-]    | Delayed block                              |
$s_3$           | [-]    | Instantaneous bypass                       |
$s_4$           | [-]    | Delayed bypass                             |
$s_5$           | [-]    | Forced current control                     |
$x_k$           | [-]    | Normalized timer k                         | k = 1, ..., 7

#### Algebraic

Symbol           | Units  | Description         | Note
-----------------|--------|---------------------|------------------------
$i_\mathrm{set}$ | [p.u.] | DC current setpoint | $DynamicIset$ in Fig. 1

### External Variables

#### Differential

None.

#### Algebraic

Symbol                       | Units  | Description                           | Note
-----------------------------|--------|---------------------------------------|-----------------------------------------------------------------------------------------------------
$V_{r1}$                     | [p.u.] | Voltage of bus 1, real component      | Bus input `bus1`
$V_{i1}$                     | [p.u.] | Voltage of bus 1, imaginary component | Bus input `bus1`
$V_{r2}$                     | [p.u.] | Voltage of bus 2, real component      | Bus input `bus2`
$V_{i2}$                     | [p.u.] | Voltage of bus 2, imaginary component | Bus input `bus2`
$P^\mathrm{ref}$             | [p.u.] | Active power reference                | Signal port `pref`; system base; with $s_I = 1$ the current order times $U_\mathrm{dc}^\mathrm{ref}$
$P^\mathrm{aux}$             | [p.u.] | Auxiliary power input                 | Signal port `paux`; system base
$U_\mathrm{dc}^\mathrm{ref}$ | [kV]   | DC voltage reference                  | Signal port `udcref`; $Vsched$ in Fig. 1

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`latch`](../../../../CommonMath.md#latch), [`linseg`](../../../../CommonMath.md#linear-segment), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum), [`ramp`](../../../../CommonMath.md#ramp), [`sigmoid`](../../../../CommonMath.md#logistic-function).

```math
\begin{aligned}
  E_{C1} &= \text{max}\left(\sqrt{V_{r1}^2 + V_{i1}^2}, V^{\min}\right) \\
  E_{C2} &= \text{max}\left(\sqrt{V_{r2}^2 + V_{i2}^2}, V^{\min}\right) \\
  h_k &= \sigma\left(s_k - \tfrac{1}{4}\right) \quad k = 1, \dots, 5 \\
  a_k &= \sigma(x_k - 1) \quad k = 1, \dots, 7 \\
  s_K &= 1 - (1 - s_1)(1 - s_2) \\
  s_B &= 1 - (1 - s_3)(1 - s_4) \\
  u_\mathrm{ref} &= \dfrac{U_\mathrm{dc}^\mathrm{ref}}{U_\mathrm{dc0}} \\
  u_\mathrm{div} &= s_I\,\text{max}(u_\mathrm{ref}, u^{\min}) + (1 - s_I)\left[(1 - s_5)\,\text{max}\left(s_P u_{MR} + (1 - s_P)u_{MI}, u_\mathrm{cm}\right) + s_5 u_\mathrm{cm}\right] \\
  i_\mathrm{ord} &= \text{clamp}\left(\dfrac{k_\mathrm{base}}{u_\mathrm{div}}(P^\mathrm{ref} + P^\mathrm{aux});\, i^{\min}, i^{\max}\right) \\
  i_{LI}^{\min}, i_{LI}^{\max} &= I_{1I} + \text{linseg}(u_{LI};\, u_{3I}, u_{4I}, I_{2I} - I_{1I}),\ I_{1I} + \text{linseg}(u_{LI};\, u_{1I}, u_{2I}, I_{2I} - I_{1I}) \\
  i_{LR}^{\min}, i_{LR}^{\max} &= I_{1R} + \text{linseg}(u_{LR};\, u_{3R}, u_{4R}, I_{2R} - I_{1R}),\ I_{1R} + \text{linseg}(u_{LR};\, u_{1R}, u_{2R}, I_{2R} - I_{1R}) \\
  u_X &= k_I E_{C2}\cos\dfrac{\pi\gamma^{\min}}{180} + u_{dI} + (R_I - 2X_I + R)i_\mathrm{set} \\
  u_S &= u_\mathrm{ref} + (R - R_c)i_\mathrm{set} \\
  u_V &= \text{min}(u_X, u_S) \\
  u_0 &= k_R E_{C1}\cos\dfrac{\pi\alpha^{\min}}{180} - u_{dR} \\
  i_Z &= \dfrac{1}{R_R + R_I + R}(u_0 - u_{dI}) \\
  u_I &= u_R - R i_\mathrm{dc} \\
  u_N &= \text{min}(u_V, u_0 - R_R i_\mathrm{dc}) - R i_\mathrm{dc} \\
  p_k &= m_k\,\sigma\left(\dfrac{1}{1 - V_k^2}(V_k^2 - E_{C1}^2)\right) \quad k \in \{K1, K2, KR\} \\
  p_k &= m_k\,\sigma\left(\dfrac{1}{1 - V_k^2}(V_k^2 - E_{C2}^2)\right) \quad k \in \{B2, BR\} \\
  p_{B1} &= m_{B1}\,\sigma\left(\dfrac{1}{1 - V_{B1}}(V_{B1} - u_N)\right) \\
  p_{B3} &= m_{B3}\,\sigma(V_{M2} - E_{C2} - V_{B3}) \\
  p_C &= (1 - s_I)\,\sigma\left(\dfrac{1}{1 - u_\mathrm{cm}}(u_\mathrm{cm} - u_{MI})\right) \\
  q_1, q_2, q_3 &= h_1,\ p_{K2}(1 - s_1),\ h_2(1 - p_{KR}) \\
  q_4, q_5, q_6 &= h_3,\ p_{B2}(1 - s_K)(1 - s_3),\ h_4(1 - p_{BR}) \\
  q_7 &= h_5 \\
  f_k &= \dfrac{q_k}{T_k} - \dfrac{1}{T_r}(1 - q_k)x_k \quad k = 1, \dots, 7
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{u}_{MI} + \dfrac{1}{T_{MV}}(u_I - u_{MI}) \\
  0 &= -\dot{u}_{MR} + \dfrac{1}{T_{MV}}(u_R - u_{MR}) \\
  0 &= -\dot{u}_{LI} + \left[\dfrac{1}{T_{dI}} + \left(\dfrac{1}{T_{uI}} - \dfrac{1}{T_{dI}}\right)\sigma(u_I - u_{LI})\right](u_I - u_{LI}) \\
  0 &= -\dot{u}_{LR} + \left[\dfrac{1}{T_{dR}} + \left(\dfrac{1}{T_{uR}} - \dfrac{1}{T_{dR}}\right)\sigma(u_R - u_{LR})\right](u_R - u_{LR}) \\
  0 &= -\dot{V}_{M2} + \dfrac{1}{T_V}(E_{C2} - V_{M2}) \\
  0 &= -\dot{i}_{LI} + \dfrac{1}{T_s}\left[\text{ramp}(i_{LI}^{\min} - i_{LI}) - \text{ramp}(i_{LI} - i_{LI}^{\max})\right] \\
  0 &= -\dot{i}_{LR} + \dfrac{1}{T_s}\left[\text{ramp}(i_{LR}^{\min} - i_{LR}) - \text{ramp}(i_{LR} - i_{LR}^{\max})\right] \\
  0 &= -\dot{i}_\mathrm{dc} + \dfrac{1}{\epsilon_T}\left[(1 - s_K)\,\text{max}\left(\text{min}\left(i_\mathrm{set}, \dfrac{1}{R_R}(u_0 - u_L)\right), \text{ramp}\left(\text{min}(i_\mathrm{set} - \delta, i_Z)\right)\right) - i_\mathrm{dc}\right] \\
  0 &= -\dot{u}_L + \dfrac{1}{\epsilon_T}\left[(1 - s_B)u_V + s_B R i_\mathrm{set} - u_L\right] \\
  0 &= -\dot{u}_R + \dfrac{1}{\epsilon_T}\left[(1 - s_K)\,\text{min}(u_L, u_0 - R_R i_\mathrm{dc}) - u_R\right] \\
  0 &= -\dot{s}_1 + \dfrac{1}{T_s}\text{latch}\left(s_1, p_{K1}, (1 - p_{KR})a_1\right) \\
  0 &= -\dot{s}_2 + \dfrac{1}{T_s}\text{latch}(s_2, a_2, a_3) \\
  0 &= -\dot{s}_3 + \dfrac{1}{T_s}\text{latch}\left(s_3, (1 - s_K)\left[1 - (1 - p_{B1})(1 - p_{B3})\right], (1 - p_{BR})a_4\right) \\
  0 &= -\dot{s}_4 + \dfrac{1}{T_s}\text{latch}(s_4, a_5, a_6) \\
  0 &= -\dot{s}_5 + \dfrac{1}{T_s}\text{latch}\left(s_5, p_C, (1 - p_C)a_7\right) \\
  0 &= -\dot{x}_k + \text{antiwindup}(x_k, f_k;\, 0, 1) \quad k = 1, \dots, 7
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -i_\mathrm{set} + \text{min}\left(\text{min}(i_\mathrm{ord}, i_{LR}), i_{LI}\right)
\end{aligned}
```

### External Equations

```math
\begin{aligned}
  c_\alpha &= \dfrac{1}{k_R E_{C1}}(u_R + u_{dR} + R_R i_\mathrm{dc}) \\
  c_\gamma &= \dfrac{1}{k_I E_{C2}}\left[u_I - u_{dI} - (R_I - 2X_I)i_\mathrm{dc}\right] \\
  c_1 &= \dfrac{1}{2}\left[\text{clamp}(c_\alpha;\, -c^{\max}, c^{\max}) + \text{clamp}\left(c_\alpha - \dfrac{2X_R i_\mathrm{dc}}{k_R E_{C1}};\, -c^{\max}, c^{\max}\right)\right] \\
  c_2 &= \dfrac{1}{2}\left[\text{clamp}(c_\gamma;\, -c^{\max}, c^{\max}) + \text{clamp}\left(c_\gamma - \dfrac{2X_I i_\mathrm{dc}}{k_I E_{C2}};\, -c^{\max}, c^{\max}\right)\right] \\
  I_{r1} &= -\dfrac{k_R i_\mathrm{dc}}{k_\mathrm{base}E_{C1}}\left(c_1 V_{r1} + \sqrt{1 - c_1^2}\,V_{i1}\right) \\
  I_{i1} &= -\dfrac{k_R i_\mathrm{dc}}{k_\mathrm{base}E_{C1}}\left(c_1 V_{i1} - \sqrt{1 - c_1^2}\,V_{r1}\right) \\
  I_{r2} &= (1 - s_B)\dfrac{k_I i_\mathrm{dc}}{k_\mathrm{base}E_{C2}}\left(c_2 V_{r2} - \sqrt{1 - c_2^2}\,V_{i2}\right) \\
  I_{i2} &= (1 - s_B)\dfrac{k_I i_\mathrm{dc}}{k_\mathrm{base}E_{C2}}\left(c_2 V_{i2} + \sqrt{1 - c_2^2}\,V_{r2}\right) \\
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
$U_\mathrm{dc0}$             | [kV]   | `udc`        | Initial DC voltage of the rectifier                 |
$I_\mathrm{dc0}$             | [kA]   | `idc`        | Initial current of the DC line                      |
$P^\mathrm{ref}$             | [p.u.] | `pref`       | Active power reference                              | 0.0
$P^\mathrm{aux}$             | [p.u.] | `paux`       | Auxiliary power input                               | 0.0
$U_\mathrm{dc}^\mathrm{ref}$ | [kV]   | `udcref`     | DC voltage reference                                | 0.0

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
  i_\mathrm{dc} &\leftarrow 1 \\
  u_L &\leftarrow 1 \\
  u_R &\leftarrow 1 \\
  u_I &\leftarrow 1 - R \\
  u_{MI} &\leftarrow u_I \\
  u_{MR} &\leftarrow u_R \\
  u_{LI} &\leftarrow u_I \\
  u_{LR} &\leftarrow u_R \\
  V_{M2} &\leftarrow E_{C2} \\
  i_{LI} &\leftarrow \dfrac{1}{2}(i_{LI}^{\min} + i_{LI}^{\max}) \\
  i_{LR} &\leftarrow \dfrac{1}{2}(i_{LR}^{\min} + i_{LR}^{\max}) \\
  s_1 &\leftarrow 0 \\
  s_2 &\leftarrow 0 \\
  s_3 &\leftarrow 0 \\
  s_4 &\leftarrow 0 \\
  s_5 &\leftarrow 0 \\
  x_k &\leftarrow 0 \quad k = 1, \dots, 7 \\
  i_\mathrm{set} &\leftarrow 1
\end{aligned}
```

## Monitors

Monitor   | Units  | Description                    | Note
----------|--------|--------------------------------|------------
`p1`      | [p.u.] | Active power into bus 1        | System base
`q1`      | [p.u.] | Reactive power into bus 1      | System base
`p2`      | [p.u.] | Active power into bus 2        | System base
`q2`      | [p.u.] | Reactive power into bus 2      | System base
`udcrect` | [kV]   | DC voltage of the rectifier    |
`udcinv`  | [kV]   | DC voltage of the inverter     |
`idc`     | [kA]   | DC current from bus 1 to bus 2 |
`block`   | [-]    | Rectifier blocked              | $s_K$
`bypass`  | [-]    | Inverter bypassed              | $s_B$
