# VHVDCA1

VHVDCA1 is the WECC generic model VHVDC_A1 of a DC line between two
voltage-source converters. It connects two AC systems, or an islanded wind plant
at side 1 to an AC system at side 2.

## Notes

- With `OpMode` = 0 side 1 controls the DC voltage and side 2 the active power.
  With `OpMode` = 1 side 1 forms the voltage of the island, side 2 controls the
  DC voltage, and the chopper is active.
- The measurements are those of the terminal buses: `MeasBus1`, `MeasBus2`,
  `MeasBranch1`, `MeasBranch2`, `MeasFlag1` and `MeasFlag2` are not parameters,
  and the ratios $K_\mathrm{xfmr1ratio}$ and $K_\mathrm{xfmr2ratio}$ of Fig. 1
  are 1.
- `vref1` and `vref2` act in every reactive power control mode.
- DC voltages are in per unit of `Vdcrated` and DC currents in per unit of
  $I_\mathrm{base}^\mathrm{dc}$. The monitors give kV and kA.
- PowerWorld ramps with its time step. Here the rate limiters follow their
  inputs with $T_\mathrm{rate}$.
- States that act with one value of `OpMode`, `Qmode1Flag` or `Qmode2Flag` only
  are shared. The DC voltage control is that of side c.
- The freeze logic keeps its integrators from the time the voltage error passes
  its threshold until the error has been below it for the recovery delay.
- The voltages of the tables must increase. A table with fewer points repeats
  its last current.
- When the chopper energy reaches `ECHmax`, the line trips permanently.

## Block Diagram

![VHVDCA1 VSC DC line block diagram](../../../../../docs/Figures/PhasorDynamics/VHVDCA1/diagram.png)

Figure 1: VHVDCA1 VSC DC line model. Figure courtesy of the
[PowerWorld VHVDC_A1 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/VSC%20DC%20Line%20VHVDC_A1.htm).

## Model Parameters

Symbol                 | Units     | JSON              | Description                                                 | Typical Value | Note
-----------------------|-----------|-------------------|-------------------------------------------------------------|---------------|--------------------------------------------
$R_\mathrm{dc}$        | [Ohm]     | `Rdc`             | Resistance of the DC line                                   | 3.0           | Power-flow data
$S_1^\mathrm{base}$    | [MVA]     | `ACMVABase1`      | Component power base of side 1                              | 1000.0        | Power-flow data
$A_1$                  | [kW]      | `Aloss1`          | Constant loss of converter 1                                | 2000.0        | Power-flow data
$B_1$                  | [MW/kA]   | `Bloss1`          | Linear loss coefficient of converter 1                      | 2.0           | Power-flow data
$C_1^{\min}$           | [kW]      | `Pminloss1`       | Minimum loss of converter 1                                 | 0.0           | Power-flow data
$S_2^\mathrm{base}$    | [MVA]     | `ACMVABase2`      | Component power base of side 2                              | 1000.0        | Power-flow data
$A_2$                  | [kW]      | `Aloss2`          | Constant loss of converter 2                                | 2000.0        | Power-flow data
$B_2$                  | [MW/kA]   | `Bloss2`          | Linear loss coefficient of converter 2                      | 2.0           | Power-flow data
$C_2^{\min}$           | [kW]      | `Pminloss2`       | Minimum loss of converter 2                                 | 0.0           | Power-flow data
$s_I$                  | [boolean] | `OpMode`          | Operating mode                                              | `false`       | 0 interconnection; 1 islanded
$M_1$                  | [integer] | `Qmode1Flag`      | Reactive power control mode of side 1                       | 0             | 0 reactive power; 1 voltage; 2 power factor
$M_2$                  | [integer] | `Qmode2Flag`      | Reactive power control mode of side 2                       | 0             | 0 reactive power; 1 voltage; 2 power factor
$T_\mathrm{PLL}$       | [s]       | `TPLLsync`        | PLL time constant                                           | 0.05          |
$R_a$                  | [p.u.]    | `R1a`             | Arm resistance of side 1                                    | 0.1           | Islanded; base of side 1
$X_a$                  | [p.u.]    | `X1a`             | Arm reactance of side 1                                     | 0.1           | Islanded; base of side 1
$U_\mathrm{rated}$     | [kV]      | `Vdcrated`        | Rated DC voltage                                            | 525.0         |
$L_\mathrm{dc}$        | [mH]      | `Ldc`             | Inductance of the DC line                                   | 129.3         |
$C_\mathrm{dc}$        | [uF]      | `Cdc`             | Capacitance of the DC line                                  | 140.5         |
$C_1$                  | [uF]      | `C1`              | Equivalent capacitance of converter 1                       | 221.7         | At least 5
$C_2$                  | [uF]      | `C2`              | Equivalent capacitance of converter 2                       | 221.7         | At least 5
$T_{S1}$               | [s]       | `Tvac1f2`         | Second voltage filter time constant of side 1               | 0.02          |
$T_{F1}$               | [s]       | `TId1f`           | Active current filter time constant of side 1               | 0.02          |
$T_{L1}$               | [s]       | `Tvf1long`        | Slow voltage filter time constant of side 1                 | 60.0          |
$T_{Q1}$               | [s]       | `Tuq1`            | Reactive current integrator time constant of side 1         | 10.0          |
$\Delta I_{q1}^{\max}$ | [p.u.]    | `DIq1ctrlmax`     | Limit of the reactive current integrator of side 1          | 0.3           |
$I_{c1}^{\max}$        | [p.u.]    | `Iq1ctrlmax`      | Limit of the reactive current control of side 1             | 0.35          |
$I_{q1}^{\max}$        | [p.u.]    | `Iq1max`          | Maximum reactive current of side 1                          | 1.1           |
$K_{S1}$               | [p.u.]    | `Kvac1dyn`        | Voltage support gain of side 1                              | 1.0           |
$D_{S1}$               | [p.u.]    | `dbVac1dyn`       | Voltage support deadband of side 1                          | 0.1           |
$\Delta V_{A1}$        | [p.u.]    | `dVac1th1`        | First voltage error threshold of side 1                     | 0.1           |
$T_{A1}$               | [s]       | `Tdrop11`         | First recovery delay of side 1                              | 0.01          |
$D_{U1}$               | [p.u.]    | `dbVdc1`          | DC voltage deadband of side 1                               | 0.01          |
$K_{U1}$               | [p.u.]    | `KVdc1dyn`        | DC voltage gain beyond the deadband of side 1               | 6.0           |
$K_{PU1}$              | [p.u.]    | `KpVdc1`          | DC voltage control proportional gain of side 1              | 4.0           |
$K_{IU1}$              | [p.u./s]  | `KiVdc1`          | DC voltage control integral gain of side 1                  | 0.05          |
$\Delta I_{d1}^{\max}$ | [p.u.]    | `DId1ctrlmax`     | Limit of the active current controls of side 1              | 0.3           |
$R_{I1}^{\max}$        | [p.u./s]  | `Id1refrateup`    | Rate of the active current limit of side 1 away from zero   | 9.0           |
$R_{I1}^{\min}$        | [p.u./s]  | `Id1refratedown`  | Rate of the active current limit of side 1 towards zero     | -9999.0       |
$T_{V1}$               | [s]       | `TVac1`           | Voltage filter time constant of side 1                      | 0.02          |
$T_{P1}$               | [s]       | `TP1`             | Active power filter time constant of side 1                 | 0.5           |
$T_{O1}$               | [s]       | `Tpf1order`       | Power-factor order time constant of side 1                  | 1.0           |
$D_{V1}$               | [p.u.]    | `dbVac1`          | Voltage control deadband of side 1                          | 0.0           |
$\Delta V_1^{\max}$    | [p.u.]    | `DVac1max`        | Maximum voltage error of side 1                             | 0.2           |
$K_{V1}$               | [p.u./s]  | `Kiu1`            | Voltage control integral gain of side 1                     | 20.0          |
$K_{R1}$               | [p.u.]    | `Kdroop1`         | Reactive droop of side 1                                    | 0.1           |
$\Delta V_{B1}$        | [p.u.]    | `dVac1th2`        | Second voltage error threshold of side 1                    | 0.18          |
$T_{B1}$               | [s]       | `Tdrop12`         | Second recovery delay of side 1                             | 0.15          |
$\varphi_1^{\min}$     | [-]       | `pf1min`          | Power factor of the lower ratio limit of side 1             | 0.9           |
$\varphi_1^{\max}$     | [-]       | `pf1max`          | Power factor of the upper ratio limit of side 1             | 1.0           |
$Q_1^{\max}$           | [p.u.]    | `Qac1max`         | Maximum reactive power of side 1                            | 0.33          |
$Q_1^{\min}$           | [p.u.]    | `Qac1min`         | Minimum reactive power of side 1                            | -0.33         |
$R_{Q1}^{\max}$        | [p.u./s]  | `Qac1refrateup`   | Maximum ramp rate of the reactive power reference of side 1 | 9999.0        |
$R_{Q1}^{\min}$        | [p.u./s]  | `Qac1refratedown` | Minimum ramp rate of the reactive power reference of side 1 | -9999.0       |
$I_1^{\max}$           | [p.u.]    | `Ic1max`          | Maximum total current of side 1                             | 1.1           | 0 or less disables
$T_{T1}$               | [s]       | `Tvac1f1`         | First voltage filter time constant of side 1                | 0.04          |
$X_{1,1}$              | [p.u.]    | `Vac1X1`          | Voltage 1 of the current limit table of side 1              | 0.0           |
$Y_{1,1}$              | [p.u.]    | `Id1maxY1AC`      | Current 1 of the current limit table of side 1              | 0.2           |
$X_{1,2}$              | [p.u.]    | `Vac1X2`          | Voltage 2 of the current limit table of side 1              | 0.5           |
$Y_{1,2}$              | [p.u.]    | `Id1maxY2AC`      | Current 2 of the current limit table of side 1              | 0.2           |
$X_{1,3}$              | [p.u.]    | `Vac1X3`          | Voltage 3 of the current limit table of side 1              | 0.85          |
$Y_{1,3}$              | [p.u.]    | `Id1maxY3AC`      | Current 3 of the current limit table of side 1              | 1.1           |
$X_{1,4}$              | [p.u.]    | `Vac1X4`          | Voltage 4 of the current limit table of side 1              | 2.0           |
$Y_{1,4}$              | [p.u.]    | `Id1maxY4AC`      | Current 4 of the current limit table of side 1              | 1.1           |
$X_{1,5}$              | [p.u.]    | `Vac1X5`          | Voltage 5 of the current limit table of side 1              | 2.1           |
$Y_{1,5}$              | [p.u.]    | `Id1maxY5AC`      | Current 5 of the current limit table of side 1              | 1.1           |
$X_{1,6}$              | [p.u.]    | `Vac1X6`          | Voltage 6 of the current limit table of side 1              | 2.2           |
$Y_{1,6}$              | [p.u.]    | `Id1maxY6AC`      | Current 6 of the current limit table of side 1              | 1.1           |
$T_W$                  | [s]       | `TVac1f3`         | Third voltage filter time constant of side 1                | 0.001         |
$K_{PW}$               | [p.u.]    | `KpVac1w`         | Island voltage control proportional gain                    | 4.0           |
$K_{IW}$               | [p.u./s]  | `KiVac1w`         | Island voltage control integral gain                        | 2.0           |
$I_{cW}^{\max}$        | [p.u.]    | `Iq1ctrlmaxw`     | Limit of the island voltage control                         | 0.3           |
$K_W$                  | [p.u.]    | `KVac1fw`         | Island voltage feedforward gain                             | 3.0           |
$I_W^{\max}$           | [p.u.]    | `Iq1maxw`         | Maximum island reactive current reference                   | 1.1           |
$T_X$                  | [s]       | `TIq1fw`          | Island current error filter time constant                   | 0.02          |
$K_{PX}$               | [p.u.]    | `KpIac1w`         | Island current control proportional gain                    | 0.25          |
$K_{IX}$               | [p.u./s]  | `KiIac1w`         | Island current control integral gain                        | 2.0           |
$E_c^{\min}$           | [p.u.]    | `Vc1minw`         | Minimum converter voltage                                   | -0.1          |
$E_c^{\max}$           | [p.u.]    | `Vc1maxw`         | Maximum converter voltage                                   | 1.3           |
$U_\mathrm{on}$        | [p.u.]    | `Vdc2CHon`        | Chopper activation voltage                                  | 1.035         |
$K_\mathrm{CH}$        | [p.u.]    | `KVdc2CH`         | Chopper proportional gain                                   | -20.0         | Not positive
$T_\mathrm{CH}$        | [s]       | `TVdc2CH`         | Chopper integrator time constant                            | 0.025         |
$I_\mathrm{CH}^{\max}$ | [p.u.]    | `Idc2CHmax`       | Maximum chopper current                                     | 1.4           | Per unit of `InomCH`
$K_\mathrm{fb}$        | [p.u.]    | `KIdc2CH`         | Chopper current feedback gain                               | 0.9           | At most 1
$T_\mathrm{fb}$        | [s]       | `TIdc2CH`         | Chopper current feedback time constant                      | 0.15          |
$I_\mathrm{nom}$       | [kA]      | `InomCH`          | Nominal chopper current                                     | 1.8           |
$E_\mathrm{CH}^{\max}$ | [MJ]      | `ECHmax`          | Maximum chopper energy                                      | 2142.2        |
$T_{S2}$               | [s]       | `Tvac2f2`         | Second voltage filter time constant of side 2               | 0.02          |
$T_{F2}$               | [s]       | `TId2f`           | Active current filter time constant of side 2               | 0.02          |
$T_{L2}$               | [s]       | `Tvf2long`        | Slow voltage filter time constant of side 2                 | 60.0          |
$T_{Q2}$               | [s]       | `Tuq2`            | Reactive current integrator time constant of side 2         | 10.0          |
$\Delta I_{q2}^{\max}$ | [p.u.]    | `DIq2ctrlmax`     | Limit of the reactive current integrator of side 2          | 0.3           |
$I_{c2}^{\max}$        | [p.u.]    | `Iq2ctrlmax`      | Limit of the reactive current control of side 2             | 0.35          |
$I_{q2}^{\max}$        | [p.u.]    | `Iq2max`          | Maximum reactive current of side 2                          | 1.1           |
$K_{S2}$               | [p.u.]    | `Kvac2dyn`        | Voltage support gain of side 2                              | 1.0           |
$D_{S2}$               | [p.u.]    | `dbVac2dyn`       | Voltage support deadband of side 2                          | 0.1           |
$\Delta V_{A2}$        | [p.u.]    | `dVac2th1`        | First voltage error threshold of side 2                     | 0.1           |
$T_{A2}$               | [s]       | `Tdrop21`         | First recovery delay of side 2                              | 0.01          |
$D_{U2}$               | [p.u.]    | `dbVdc2`          | DC voltage deadband of side 2                               | 0.01          |
$K_{U2}$               | [p.u.]    | `KVdc2dyn`        | DC voltage gain beyond the deadband of side 2               | 6.0           |
$K_{PU2}$              | [p.u.]    | `KpVdc2`          | DC voltage control proportional gain of side 2              | 4.0           |
$K_{IU2}$              | [p.u./s]  | `KiVdc2`          | DC voltage control integral gain of side 2                  | 0.05          |
$\Delta I_{d2}^{\max}$ | [p.u.]    | `DId2ctrlmax`     | Limit of the active current controls of side 2              | 0.3           |
$R_{I2}^{\max}$        | [p.u./s]  | `Id2refrateup`    | Rate of the active current limit of side 2 away from zero   | 9.0           |
$R_{I2}^{\min}$        | [p.u./s]  | `Id2refratedown`  | Rate of the active current limit of side 2 towards zero     | -9999.0       |
$T_R$                  | [s]       | `Tpac2`           | Active power integrator time constant                       | 20.0          |
$R_P^{\max}$           | [p.u./s]  | `Pac2refrateup`   | Maximum ramp rate of the active power reference             | 9999.0        |
$R_P^{\min}$           | [p.u./s]  | `Pac2refratedown` | Minimum ramp rate of the active power reference             | -9999.0       |
$T_{V2}$               | [s]       | `TVac2`           | Voltage filter time constant of side 2                      | 0.02          |
$T_{P2}$               | [s]       | `TP2`             | Active power filter time constant of side 2                 | 0.5           |
$T_{O2}$               | [s]       | `Tpf2order`       | Power-factor order time constant of side 2                  | 1.0           |
$D_{V2}$               | [p.u.]    | `dbVac2`          | Voltage control deadband of side 2                          | 0.0           |
$\Delta V_2^{\max}$    | [p.u.]    | `DVac2max`        | Maximum voltage error of side 2                             | 0.2           |
$K_{V2}$               | [p.u./s]  | `Kiu2`            | Voltage control integral gain of side 2                     | 20.0          |
$K_{R2}$               | [p.u.]    | `Kdroop2`         | Reactive droop of side 2                                    | 0.1           |
$\Delta V_{B2}$        | [p.u.]    | `dVac2th2`        | Second voltage error threshold of side 2                    | 0.18          |
$T_{B2}$               | [s]       | `Tdrop22`         | Second recovery delay of side 2                             | 0.15          |
$\varphi_2^{\min}$     | [-]       | `pf2min`          | Power factor of the lower ratio limit of side 2             | 0.9           |
$\varphi_2^{\max}$     | [-]       | `pf2max`          | Power factor of the upper ratio limit of side 2             | 1.0           |
$Q_2^{\max}$           | [p.u.]    | `Qac2max`         | Maximum reactive power of side 2                            | 0.33          |
$Q_2^{\min}$           | [p.u.]    | `Qac2min`         | Minimum reactive power of side 2                            | -0.33         |
$R_{Q2}^{\max}$        | [p.u./s]  | `Qac2refrateup`   | Maximum ramp rate of the reactive power reference of side 2 | 9999.0        |
$R_{Q2}^{\min}$        | [p.u./s]  | `Qac2refratedown` | Minimum ramp rate of the reactive power reference of side 2 | -9999.0       |
$I_2^{\max}$           | [p.u.]    | `Ic2max`          | Maximum total current of side 2                             | 1.1           | 0 or less disables
$T_{T2}$               | [s]       | `Tvac2f1`         | First voltage filter time constant of side 2                | 0.04          |
$X_{2,1}$              | [p.u.]    | `Vac2X1`          | Voltage 1 of the current limit table of side 2              | 0.0           |
$Y_{2,1}$              | [p.u.]    | `Id2maxY1AC`      | Current 1 of the current limit table of side 2              | 0.2           |
$X_{2,2}$              | [p.u.]    | `Vac2X2`          | Voltage 2 of the current limit table of side 2              | 0.5           |
$Y_{2,2}$              | [p.u.]    | `Id2maxY2AC`      | Current 2 of the current limit table of side 2              | 0.2           |
$X_{2,3}$              | [p.u.]    | `Vac2X3`          | Voltage 3 of the current limit table of side 2              | 0.85          |
$Y_{2,3}$              | [p.u.]    | `Id2maxY3AC`      | Current 3 of the current limit table of side 2              | 1.05          |
$X_{2,4}$              | [p.u.]    | `Vac2X4`          | Voltage 4 of the current limit table of side 2              | 2.0           |
$Y_{2,4}$              | [p.u.]    | `Id2maxY4AC`      | Current 4 of the current limit table of side 2              | 1.05          |
$X_{2,5}$              | [p.u.]    | `Vac2X5`          | Voltage 5 of the current limit table of side 2              | 2.1           |
$Y_{2,5}$              | [p.u.]    | `Id2maxY5AC`      | Current 5 of the current limit table of side 2              | 1.05          |
$X_{2,6}$              | [p.u.]    | `Vac2X6`          | Voltage 6 of the current limit table of side 2              | 2.2           |
$Y_{2,6}$              | [p.u.]    | `Id2maxY6AC`      | Current 6 of the current limit table of side 2              | 1.05          |
$X_1^{\min}$           | [p.u.]    | `Vdc2X1min`       | DC voltage 1 of the minimum current table                   | 1.05          |
$Y_1^{\min}$           | [p.u.]    | `Id2minY1DC`      | Current 1 of the minimum current table                      | -1.0          |
$X_2^{\min}$           | [p.u.]    | `Vdc2X2min`       | DC voltage 2 of the minimum current table                   | 1.1           |
$Y_2^{\min}$           | [p.u.]    | `Id2minY2DC`      | Current 2 of the minimum current table                      | 0.0           |
$X_1^{\max}$           | [p.u.]    | `Vdc2X1max`       | DC voltage 1 of the maximum current table                   | 0.9           |
$Y_1^{\max}$           | [p.u.]    | `Id2maxY1DC`      | Current 1 of the maximum current table                      | 0.0           |
$X_2^{\max}$           | [p.u.]    | `Vdc2X2max`       | DC voltage 2 of the maximum current table                   | 0.96          |
$Y_2^{\max}$           | [p.u.]    | `Id2maxY2DC`      | Current 2 of the maximum current table                      | 1.1           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{PLL}, T_{Sk}, T_{Fk}, T_{Lk}, T_{Qk}, T_{Ak}, T_{Vk}, T_{Pk}, T_{Ok}, T_{Bk}, T_{Tk}, T_W, T_X, T_\mathrm{CH}, T_\mathrm{fb}, T_R\} \\
  S_k^\mathrm{base}, U_\mathrm{rated}, \Delta I_{qk}^{\max}, I_{ck}^{\max}, I_{qk}^{\max}, \Delta V_{Ak}, \Delta V_{Bk}, \Delta I_{dk}^{\max}, \Delta V_k^{\max}, R_{Ik}^{\max}, R_{Qk}^{\max} &> 0 \quad k = 1, 2 \\
  I_{cW}^{\max}, I_W^{\max}, K_{IX}, I_\mathrm{CH}^{\max}, I_\mathrm{nom}, E_\mathrm{CH}^{\max}, R_P^{\max} &> 0 \\
  R_{Ik}^{\min}, R_{Qk}^{\min}, R_P^{\min} &< 0 \quad k = 1, 2 \\
  A_k, B_k, C_k^{\min}, K_{Sk}, D_{Sk}, D_{Uk}, K_{Uk}, K_{PUk}, K_{IUk}, D_{Vk}, K_{Vk}, K_{Rk} &\ge 0 \quad k = 1, 2 \\
  R_\mathrm{dc}, L_\mathrm{dc}, C_\mathrm{dc}, R_a, X_a, K_{PW}, K_{IW}, K_W, K_{PX} &\ge 0 \\
  C_1, C_2 &\ge 5 \\
  L_\mathrm{dc} &> 0 \text{ or } R_\mathrm{dc} \ge 0.01 \\
  R_a + X_a &> 0 \\
  K_\mathrm{CH} &\le 0 \\
  0 &\le K_\mathrm{fb} \le 1 \\
  s_I &\in \{0, 1\} \\
  M_k &\in \{0, 1, 2\} \quad k = 1, 2 \\
  0 &< \varphi_k^{\min}, \varphi_k^{\max} \le 1 \quad k = 1, 2 \\
  Q_k^{\min} &< Q_k^{\max} \quad k = 1, 2 \\
  E_c^{\min} &< E_c^{\max} \\
  X_{k,1} &< X_{k,2} < X_{k,3} < X_{k,4} < X_{k,5} < X_{k,6} \quad k = 1, 2 \\
  X_1^{\min} &< X_2^{\min} \\
  X_1^{\max} &< X_2^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_{\mathrm{base},k} &= \dfrac{S^\mathrm{sys}}{S_k^\mathrm{base}} \quad k = 1, 2 \\
  I_\mathrm{base}^\mathrm{dc} &= \dfrac{S_1^\mathrm{base}}{U_\mathrm{rated}} \\
  R &= R_\mathrm{dc}\dfrac{I_\mathrm{base}^\mathrm{dc}}{U_\mathrm{rated}} \\
  s_L &= \begin{cases} 1 & L_\mathrm{dc} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  s_C &= \begin{cases} 1 & C_\mathrm{dc} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  \omega_L &= \begin{cases} 2 \times 10^3 U_\mathrm{rated}/(L_\mathrm{dc}I_\mathrm{base}^\mathrm{dc}) & L_\mathrm{dc} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  \omega_C &= \begin{cases} 10^6 I_\mathrm{base}^\mathrm{dc}/(C_\mathrm{dc}U_\mathrm{rated}) & C_\mathrm{dc} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  G &= \begin{cases} 2/R & L_\mathrm{dc} = 0 \\
  0 & \text{otherwise} \end{cases} \\
  \omega_k &= \dfrac{10^6 I_\mathrm{base}^\mathrm{dc}}{C_k U_\mathrm{rated}} \quad k = 1, 2 \\
  c &= 1 + s_I \\
  s_{G1} &= 1 - s_I \\
  s_{G2} &= 1 \\
  s_{Vk} &= \begin{cases} s_{Gk} & M_k = 1 \\
  0 & \text{otherwise} \end{cases} \quad k = 1, 2 \\
  s_{Fk} &= \begin{cases} 1 & M_k = 2 \\
  0 & \text{otherwise} \end{cases} \quad k = 1, 2 \\
  s_{Nk} &= \begin{cases} 1 & I_k^{\max} > 0 \\
  0 & \text{otherwise} \end{cases} \quad k = 1, 2 \\
  \rho_k^{\max} &= \dfrac{1}{\varphi_k^{\max}}\sqrt{1 - (\varphi_k^{\max})^2} \quad k = 1, 2 \\
  \rho_k^{\min} &= -\dfrac{1}{\varphi_k^{\min}}\sqrt{1 - (\varphi_k^{\min})^2} \quad k = 1, 2 \\
  (z_k^{\min}, z_k^{\max}) &= \begin{cases} (\rho_k^{\min}, \rho_k^{\max}) & M_k = 2 \\
  (-\Delta V_k^{\max}, \Delta V_k^{\max}) & \text{otherwise} \end{cases} \quad k = 1, 2 \\
  (T_{Gk}, r_{Qk}^{\min}, r_{Qk}^{\max}) &= \begin{cases} (T_{Ok}, -10^4, 10^4) & M_k = 2 \\
  (T_\mathrm{rate}, R_{Qk}^{\min}, R_{Qk}^{\max}) & \text{otherwise} \end{cases} \quad k = 1, 2 \\
  T_{E1} &= (1 - s_I)T_{S1} + s_I T_W \\
  T_{E2} &= T_{S2} \\
  i_{c1}^{\max} &= (1 - s_I)I_{c1}^{\max} + s_I I_{cW}^{\max} \\
  i_{c2}^{\max} &= I_{c2}^{\max} \\
  \Delta i_{q1}^{\max} &= (1 - s_I)\Delta I_{q1}^{\max} + s_I I_{cW}^{\max} \\
  \Delta i_{q2}^{\max} &= \Delta I_{q2}^{\max} \\
  i_{q1}^{\max} &= (1 - s_I)I_{q1}^{\max} + s_I I_W^{\max} \\
  i_{q2}^{\max} &= I_{q2}^{\max} \\
  m_{k,1}, m_{k,7} &= 0 \quad k = 1, 2 \\
  m_{k,j} &= \dfrac{Y_{k,j} - Y_{k,j-1}}{X_{k,j} - X_{k,j-1}} \quad k = 1, 2 \quad j = 2, \ldots, 6 \\
  \ell_{Ak} &= \dfrac{10^{-3}A_k}{S_1^\mathrm{base}} \quad k = 1, 2 \\
  \ell_{Bk} &= \dfrac{B_k}{U_\mathrm{rated}} \quad k = 1, 2 \\
  \ell_{Ck} &= \dfrac{10^{-3}C_k^{\min}}{S_1^\mathrm{base}} \quad k = 1, 2 \\
  G_a &= \dfrac{s_I R_a}{R_a^2 + X_a^2} \\
  B_a &= -\dfrac{s_I X_a}{R_a^2 + X_a^2} \\
  \epsilon_V &= 0.01 \\
  T_\mathrm{rate} &= 0.01 \\
  T_s &= 5 \times 10^{-3}
\end{aligned}
```

## Model Ports

Name     | Port  | Init  | Description
---------|-------|-------|-----------------------------------------------
`bus1`   | Bus   | Known | Bus-1 terminal voltage; required
`bus2`   | Bus   | Known | Bus-2 terminal voltage; required
`pref`   | Input | Known | Active power reference of side 2
`udcref` | Input | Known | DC voltage reference
`vref1`  | Input | Known | Voltage reference of bus 1
`vref2`  | Input | Known | Voltage reference of bus 2
`qref1`  | Input | Known | Reactive power reference of side 1
`qref2`  | Input | Known | Reactive power reference of side 2
`qpref1` | Input | Known | Reference of Q over the magnitude of P, side 1
`qpref2` | Input | Known | Reference of Q over the magnitude of P, side 2

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description                                                                                | Note
----------------|--------|--------------------------------------------------------------------------------------------|---------------------------------------------
$u_1$           | [p.u.] | DC voltage of converter 1                                                                  | State 1 in Fig. 1
$u_2$           | [p.u.] | DC voltage of converter 2                                                                  | State 2 in Fig. 1
$u_C$           | [p.u.] | DC voltage at the middle of the line                                                       | State 3 in Fig. 1; constant with $s_C = 0$
$i_{L1}$        | [p.u.] | DC current of the inductance of side 1                                                     | State 4 in Fig. 1; constant with $s_L = 0$
$i_{L2}$        | [p.u.] | DC current of the inductance of side 2                                                     | State 5 in Fig. 1; constant with $s_L = 0$
$E_\mathrm{CH}$ | [MJ]   | Chopper energy                                                                             | State 6 in Fig. 1
$x_\mathrm{fb}$ | [p.u.] | Chopper current feedback                                                                   | State 7 in Fig. 1
$x_\mathrm{CH}$ | [p.u.] | Chopper integrator                                                                         | State 8 in Fig. 1
$\delta_k$      | [rad]  | PLL angle of side k                                                                        | States 9 and 26 in Fig. 1; k = 1, 2
$x_{Vk}$        | [p.u.] | Voltage control integrator of side k                                                       | States 10 and 27 in Fig. 1; k = 1, 2
$Q_{Rk}$        | [p.u.] | Ramp-limited reactive power reference of side k, or power-factor order with $M_k = 2$      | States 11, 12, 28 and 29 in Fig. 1; k = 1, 2
$V_{Mk}$        | [p.u.] | Filtered voltage of bus k                                                                  | States 13 and 30 in Fig. 1; k = 1, 2
$P_{Mk}$        | [p.u.] | Filtered active power into bus k                                                           | States 14 and 31 in Fig. 1; k = 1, 2
$x_D$           | [p.u.] | DC voltage control integrator of side c                                                    | States 15 and 32 in Fig. 1
$I_F$           | [p.u.] | Filtered active current of side c                                                          | States 16 and 33 in Fig. 1
$x_{Q1}$        | [p.u.] | Reactive current integrator of side 1, or island voltage control integrator with $s_I = 1$ | States 17 and 24 in Fig. 1
$x_{Q2}$        | [p.u.] | Reactive current integrator of side 2                                                      | State 34 in Fig. 1
$V_{Lk}$        | [p.u.] | Slow filtered voltage of bus k                                                             | States 18 and 35 in Fig. 1; k = 1, 2
$V_{S1}$        | [p.u.] | Second filtered voltage of bus 1, or third with $s_I = 1$                                  | States 19 and 25 in Fig. 1
$V_{S2}$        | [p.u.] | Second filtered voltage of bus 2                                                           | State 36 in Fig. 1
$V_{Tk}$        | [p.u.] | First filtered voltage of bus k                                                            | States 20 and 37 in Fig. 1; k = 1, 2
$I_{dk}^{\max}$ | [p.u.] | Maximum active current of side k                                                           | States 21 and 38 in Fig. 1; k = 1, 2
$E_X$           | [p.u.] | Island current control integrator                                                          | State 22 in Fig. 1
$x_X$           | [p.u.] | Filtered island current error                                                              | State 23 in Fig. 1
$I_{d2}^{\min}$ | [p.u.] | Minimum active current of side 2                                                           | State 39 in Fig. 1
$x_P$           | [p.u.] | Active power integrator                                                                    | State 40 in Fig. 1
$P_R$           | [p.u.] | Ramp-limited active power reference                                                        | State 41 in Fig. 1
$s_{Ak}$        | [-]    | First freeze logic of side k                                                               | Active above one half; k = 1, 2
$s_{Bk}$        | [-]    | Second freeze logic of side k                                                              | Active above one half; k = 1, 2
$s$             | [-]    | Trip command                                                                               |

#### Algebraic

Symbol               | Units  | Description         | Note
---------------------|--------|---------------------|-----------------------------------
$P_{\mathrm{loss}k}$ | [p.u.] | Loss of converter k | Base $S_1^\mathrm{base}$; k = 1, 2

### External Variables

#### Differential

None.

#### Algebraic

Symbol                | Units  | Description                                    | Note
----------------------|--------|------------------------------------------------|-------------------------------------------------------------------------------
$V_{r1}$              | [p.u.] | Voltage of bus 1, real component               | Bus input `bus1`
$V_{i1}$              | [p.u.] | Voltage of bus 1, imaginary component          | Bus input `bus1`
$V_{r2}$              | [p.u.] | Voltage of bus 2, real component               | Bus input `bus2`
$V_{i2}$              | [p.u.] | Voltage of bus 2, imaginary component          | Bus input `bus2`
$P^\mathrm{ref}$      | [p.u.] | Active power reference of side 2               | Signal port `pref`; system base; $P_\mathrm{ac2ref}$ in Fig. 1
$U^\mathrm{ref}$      | [kV]   | DC voltage reference                           | Signal port `udcref`; $V_\mathrm{dcpu1ref}$ or $V_\mathrm{dcpu2ref}$ in Fig. 1
$V_1^\mathrm{ref}$    | [p.u.] | Voltage reference of bus 1                     | Signal port `vref1`
$V_2^\mathrm{ref}$    | [p.u.] | Voltage reference of bus 2                     | Signal port `vref2`
$Q_1^\mathrm{ref}$    | [p.u.] | Reactive power reference of side 1             | Signal port `qref1`; system base
$Q_2^\mathrm{ref}$    | [p.u.] | Reactive power reference of side 2             | Signal port `qref2`; system base
$\rho_1^\mathrm{ref}$ | [-]    | Reference of Q over the magnitude of P, side 1 | Signal port `qpref1`
$\rho_2^\mathrm{ref}$ | [-]    | Reference of Q over the magnitude of P, side 2 | Signal port `qpref2`

## Model Equations

Functions: [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`linseg`](../../../../CommonMath.md#linear-segment), [`ramp`](../../../../CommonMath.md#ramp), [`sigmoid`](../../../../CommonMath.md#logistic-function).

```math
\begin{aligned}
  h(x) &= \dfrac{1}{2}\left(x + \sqrt{x^2 + 10^{-14}}\right) \\
  L(x;\, a, b) &= b - h\left(b - a - h(x - a)\right) \\
  E_{Ck} &= \sqrt{V_{rk}^2 + V_{ik}^2} \quad k = 1, 2 \\
  V_{dk} &= V_{rk}\cos\delta_k + V_{ik}\sin\delta_k \quad k = 1, 2 \\
  V_{qk} &= V_{ik}\cos\delta_k - V_{rk}\sin\delta_k \quad k = 1, 2 \\
  g &= \sigma\left(\tfrac{1}{2} - s\right) \\
  u_m &= s_C u_C + \dfrac{1}{2}(1 - s_C)(u_1 + u_2) \\
  i_1 &= s_L i_{L1} + G(u_1 - u_m) \\
  i_2 &= s_L i_{L2} + G(u_m - u_2) \\
  y_\mathrm{CH} &= K_\mathrm{CH}(U_\mathrm{on} - u_2) \\
  I_\mathrm{CH} &= g s_I L(y_\mathrm{CH} + x_\mathrm{CH} + x_\mathrm{fb};\, 0, I_\mathrm{CH}^{\max}) \\
  e_{Ak} &= V_k^\mathrm{ref} - V_{Sk} \quad k = 1, 2 \\
  e_{Bk} &= V_k^\mathrm{ref} - V_{Mk} \quad k = 1, 2 \\
  p_{Ak} &= \sigma\left(\dfrac{e_{Ak}^2}{\Delta V_{Ak}^2} - 1\right) \quad k = 1, 2 \\
  p_{Bk} &= \sigma\left(\dfrac{e_{Bk}^2}{\Delta V_{Bk}^2} - 1\right) \quad k = 1, 2 \\
  z_k &= L\left(s_{Vk}\,\text{deadband2}(e_{Bk} - K_{Rk}x_{Vk};\, -D_{Vk}, D_{Vk}) + s_{Fk}\rho_k^\mathrm{ref};\, z_k^{\min}, z_k^{\max}\right) \quad k = 1, 2 \\
  Q_k^\mathrm{set} &= L\left((1 - s_{Fk})k_{\mathrm{base},k}Q_k^\mathrm{ref} + s_{Fk}z_k\sqrt{P_{Mk}^2 + 10^{-12}};\, Q_k^{\min}, Q_k^{\max}\right) \quad k = 1, 2 \\
  Q_k^\mathrm{cmd} &= Q_{Rk} + s_{Vk}x_{Vk} \quad k = 1, 2 \\
  y_{Q1} &= x_{Q1} + \dfrac{(1 - s_I)Q_1^\mathrm{cmd}}{\epsilon_V + h(V_{L1} - \epsilon_V)} + s_I K_{PW}e_{A1} \\
  y_{Q2} &= x_{Q2} + \dfrac{Q_2^\mathrm{cmd}}{\epsilon_V + h(V_{L2} - \epsilon_V)} \\
  y_{S1} &= (1 - s_I)L\left(K_{S1}\,\text{deadband2}(e_{A1};\, -D_{S1}, D_{S1});\, -I_{q1}^{\max}, I_{q1}^{\max}\right) + s_I K_W e_{A1} \\
  y_{S2} &= L\left(K_{S2}\,\text{deadband2}(e_{A2};\, -D_{S2}, D_{S2});\, -I_{q2}^{\max}, I_{q2}^{\max}\right) \\
  I_{qk}^\mathrm{in} &= L\left(L(y_{Qk};\, -i_{ck}^{\max}, i_{ck}^{\max}) + y_{Sk};\, -i_{qk}^{\max}, i_{qk}^{\max}\right) \quad k = 1, 2 \\
  e_U &= u_c - \dfrac{U^\mathrm{ref}}{U_\mathrm{rated}} \\
  y_U &= I_F + L(K_{PUc}e_U + x_D;\, -\Delta I_{dc}^{\max}, \Delta I_{dc}^{\max}) + K_{Uc}\,\text{deadband2}(e_U;\, -D_{Uc}, D_{Uc}) \\
  y_P &= x_P + \dfrac{P_R}{\epsilon_V + h(V_{L2} - \epsilon_V)} \\
  I_{d1}^\mathrm{in} &= L(y_U;\, -I_{d1}^{\max}, I_{d1}^{\max}) \\
  I_{d2}^\mathrm{in} &= L\left(s_I y_U + (1 - s_I)y_P;\, I_{d2}^{\min}, I_{d2}^{\max}\right) \\
  \lambda_k &= 1 - s_{Nk} + \dfrac{s_{Nk}I_k^{\max}}{\sqrt{(I_k^{\max})^2 + h\left((I_{dk}^\mathrm{in})^2 + (I_{qk}^\mathrm{in})^2 - (I_k^{\max})^2\right)}} \quad k = 1, 2 \\
  E_c &= L(K_{PX}x_X + E_X;\, E_c^{\min}, E_c^{\max}) \\
  \Delta E_r &= E_c\cos\delta_{c0} - V_{r1} \\
  \Delta E_i &= E_c\sin\delta_{c0} - V_{i1} \\
  I_{Er} &= G_a\Delta E_r - B_a\Delta E_i \\
  I_{Ei} &= B_a\Delta E_r + G_a\Delta E_i \\
  I_{d1} &= g\left[(1 - s_I)\lambda_1 I_{d1}^\mathrm{in} + I_{Er}\cos\delta_1 + I_{Ei}\sin\delta_1\right] \\
  I_{q1} &= g\left[(1 - s_I)\lambda_1 I_{q1}^\mathrm{in} + I_{Er}\sin\delta_1 - I_{Ei}\cos\delta_1\right] \\
  I_{d2} &= g\lambda_2 I_{d2}^\mathrm{in} \\
  I_{q2} &= g\lambda_2 I_{q2}^\mathrm{in} \\
  I_{rk} &= \dfrac{1}{k_{\mathrm{base},k}}(I_{dk}\cos\delta_k + I_{qk}\sin\delta_k) \quad k = 1, 2 \\
  I_{ik} &= \dfrac{1}{k_{\mathrm{base},k}}(I_{dk}\sin\delta_k - I_{qk}\cos\delta_k) \quad k = 1, 2 \\
  P_k &= V_{dk}I_{dk} - V_{qk}I_{qk} \quad k = 1, 2 \\
  Q_k &= V_{qk}I_{dk} + V_{dk}I_{qk} \quad k = 1, 2 \\
  i_{dk} &= -\dfrac{u_k^3}{u_k^4 + 10^{-9}}\left(\dfrac{S_k^\mathrm{base}}{S_1^\mathrm{base}}P_k + g P_{\mathrm{loss}k}\right) \quad k = 1, 2 \\
  Y_{Vk} &= Y_{k,1} + \sum_{j=1}^{6}(m_{k,j+1} - m_{k,j})\,\text{ramp}(V_{Tk} - X_{k,j}) \quad k = 1, 2 \\
  Y_U^{\max} &= Y_1^{\max} + \text{linseg}(u_2;\, X_1^{\max}, X_2^{\max}, Y_2^{\max} - Y_1^{\max}) \\
  Y_U^{\min} &= Y_1^{\min} + \text{linseg}(u_2;\, X_1^{\min}, X_2^{\min}, Y_2^{\min} - Y_1^{\min}) \\
  I_{T1}^{\max} &= Y_{V1} \\
  I_{T2}^{\max} &= Y_{V2} - (1 - s_I)\,\text{ramp}(Y_{V2} - Y_U^{\max}) \\
  I_{T2}^{\min} &= -Y_{V2} + (1 - s_I)\,\text{ramp}(Y_{V2} + Y_U^{\min})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{u}_1 + \omega_1(i_{d1} - i_1) \\
  0 &= -\dot{u}_2 + \omega_2\left(i_{d2} + i_2 - \dfrac{I_\mathrm{nom}}{I_\mathrm{base}^\mathrm{dc}}I_\mathrm{CH}\right) \\
  0 &= -\dot{u}_C + \omega_C(i_1 - i_2) \\
  0 &= -\dot{i}_{L1} + \omega_L\left(u_1 - u_m - \dfrac{1}{2}R i_{L1}\right) \\
  0 &= -\dot{i}_{L2} + \omega_L\left(u_m - u_2 - \dfrac{1}{2}R i_{L2}\right) \\
  0 &= -\dot{E}_\mathrm{CH} + U_\mathrm{rated}I_\mathrm{nom}u_2 I_\mathrm{CH} \\
  0 &= -\dot{x}_\mathrm{fb} + \dfrac{1}{T_\mathrm{fb}}(K_\mathrm{fb}I_\mathrm{CH} - x_\mathrm{fb}) \\
  0 &= -\dot{x}_\mathrm{CH} + s_I L\left(\dfrac{1}{T_\mathrm{CH}}y_\mathrm{CH};\, -\dfrac{1}{\epsilon_T}x_\mathrm{CH}, \dfrac{1}{\epsilon_T}(I_\mathrm{CH}^{\max} - x_\mathrm{CH})\right) \\
  0 &= -\dot{\delta}_k + \dfrac{2}{T_\mathrm{PLL}}\arctan\left(\dfrac{V_{qk}}{\sqrt{E_{Ck}^2 + 10^{-12}} + V_{dk}}\right) \quad k = 1, 2 \\
  0 &= -\dot{x}_{Vk} + s_{Vk}\,\sigma\left(\tfrac{1}{2} - s_{Bk}\right)L\left(K_{Vk}z_k;\, \dfrac{1}{\epsilon_T}(Q_k^{\min} - k_{\mathrm{base},k}Q_k^\mathrm{ref} - x_{Vk}), \dfrac{1}{\epsilon_T}(Q_k^{\max} - k_{\mathrm{base},k}Q_k^\mathrm{ref} - x_{Vk})\right) \quad k = 1, 2 \\
  0 &= -\dot{Q}_{Rk} + L\left(\dfrac{1}{T_{Gk}}(Q_k^\mathrm{set} - Q_{Rk});\, r_{Qk}^{\min}, r_{Qk}^{\max}\right) \quad k = 1, 2 \\
  0 &= -\dot{V}_{Mk} + \dfrac{1}{T_{Vk}}(E_{Ck} - V_{Mk}) \quad k = 1, 2 \\
  0 &= -\dot{P}_{Mk} + \dfrac{1}{T_{Pk}}(P_k - P_{Mk}) \quad k = 1, 2 \\
  0 &= -\dot{x}_D + L\left(K_{IUc}e_U;\, \dfrac{1}{\epsilon_T}(-\Delta I_{dc}^{\max} - x_D), \dfrac{1}{\epsilon_T}(\Delta I_{dc}^{\max} - x_D)\right) \\
  0 &= -\dot{I}_F + \dfrac{1}{T_{Fc}}(I_{dc} - I_F) \\
  0 &= -\dot{x}_{Q1} + \sigma\left(\tfrac{1}{2} - s_{G1}s_{A1}\right)L\left(\dfrac{1}{T_{Q1}}(1 - s_I)(Q_1^\mathrm{cmd} - Q_1) + s_I K_{IW}e_{A1};\, \dfrac{1}{\epsilon_T}(-\Delta i_{q1}^{\max} - x_{Q1}), \dfrac{1}{\epsilon_T}(\Delta i_{q1}^{\max} - x_{Q1})\right) \\
  0 &= -\dot{x}_{Q2} + \sigma\left(\tfrac{1}{2} - s_{G2}s_{A2}\right)L\left(\dfrac{1}{T_{Q2}}(Q_2^\mathrm{cmd} - Q_2);\, \dfrac{1}{\epsilon_T}(-\Delta i_{q2}^{\max} - x_{Q2}), \dfrac{1}{\epsilon_T}(\Delta i_{q2}^{\max} - x_{Q2})\right) \\
  0 &= -\dot{V}_{Lk} + \dfrac{1}{T_{Lk}}(E_{Ck} - V_{Lk}) \quad k = 1, 2 \\
  0 &= -\dot{V}_{S1} + \dfrac{1}{T_{E1}}(E_{C1} - V_{S1}) \\
  0 &= -\dot{V}_{S2} + \dfrac{1}{T_{E2}}(E_{C2} - V_{S2}) \\
  0 &= -\dot{V}_{Tk} + \dfrac{1}{T_{Tk}}(E_{Ck} - V_{Tk}) \quad k = 1, 2 \\
  0 &= -\dot{I}_{dk}^{\max} + L\left(\dfrac{1}{T_\mathrm{rate}}(I_{Tk}^{\max} - I_{dk}^{\max});\, R_{Ik}^{\min}, R_{Ik}^{\max}\right) \quad k = 1, 2 \\
  0 &= -\dot{E}_X + s_I L\left(K_{IX}x_X;\, \dfrac{1}{\epsilon_T}(E_c^{\min} - E_X), \dfrac{1}{\epsilon_T}(E_c^{\max} - E_X)\right) \\
  0 &= -\dot{x}_X + \dfrac{s_I}{T_X}(I_{q1}^\mathrm{in} - I_{q1} - x_X) \\
  0 &= -\dot{I}_{d2}^{\min} + L\left(\dfrac{1}{T_\mathrm{rate}}(I_{T2}^{\min} - I_{d2}^{\min});\, -R_{I2}^{\max}, -R_{I2}^{\min}\right) \\
  0 &= -\dot{x}_P + (1 - s_I)\,\sigma\left(\tfrac{1}{2} - s_{A2}\right)L\left(\dfrac{1}{T_R}(P_R - P_2);\, \dfrac{1}{\epsilon_T}(-\Delta I_{d2}^{\max} - x_P), \dfrac{1}{\epsilon_T}(\Delta I_{d2}^{\max} - x_P)\right) \\
  0 &= -\dot{P}_R + L\left(\dfrac{1}{T_\mathrm{rate}}(k_{\mathrm{base},2}P^\mathrm{ref} - P_R);\, R_P^{\min}, R_P^{\max}\right) \\
  0 &= -\dot{s}_{Ak} + \dfrac{1}{T_s}p_{Ak}(1 - s_{Ak}) - \dfrac{\ln 2}{T_{Ak}}(1 - p_{Ak})s_{Ak} \quad k = 1, 2 \\
  0 &= -\dot{s}_{Bk} + \dfrac{1}{T_s}p_{Bk}(1 - s_{Bk}) - \dfrac{\ln 2}{T_{Bk}}(1 - p_{Bk})s_{Bk} \quad k = 1, 2 \\
  0 &= -\dot{s} + \dfrac{1}{T_s}\,\sigma\left(\dfrac{E_\mathrm{CH}}{E_\mathrm{CH}^{\max}} - 1\right)(1 - s)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -P_{\mathrm{loss}k} + \ell_{Ck} + h\left(\ell_{Ak} - \ell_{Ck} + \ell_{Bk}\sqrt{i_{dk}^2 + 10^{-12}}\right) \quad k = 1, 2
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

Symbol                | Units  | JSON         | Description                                         | Default
----------------------|--------|--------------|-----------------------------------------------------|--------
$I_{r1}$              | [p.u.] | `ir1`        | Initial real current into bus 1 on system base      |
$I_{i1}$              | [p.u.] | `ii1`        | Initial imaginary current into bus 1 on system base |
$I_{r2}$              | [p.u.] | `ir2`        | Initial real current into bus 2 on system base      |
$I_{i2}$              | [p.u.] | `ii2`        | Initial imaginary current into bus 2 on system base |
                      | -      | `in_service` | Initial service status                              | `true`
$P^\mathrm{ref}$      | [p.u.] | `pref`       | Active power reference of side 2                    | 0.0
$U^\mathrm{ref}$      | [kV]   | `udcref`     | DC voltage reference                                |
$V_1^\mathrm{ref}$    | [p.u.] | `vref1`      | Voltage reference of bus 1                          | 0.0
$V_2^\mathrm{ref}$    | [p.u.] | `vref2`      | Voltage reference of bus 2                          | 0.0
$Q_1^\mathrm{ref}$    | [p.u.] | `qref1`      | Reactive power reference of side 1                  | 0.0
$Q_2^\mathrm{ref}$    | [p.u.] | `qref2`      | Reactive power reference of side 2                  | 0.0
$\rho_1^\mathrm{ref}$ | [-]    | `qpref1`     | Reference of Q over the magnitude of P, side 1      | 0.0
$\rho_2^\mathrm{ref}$ | [-]    | `qpref2`     | Reference of Q over the magnitude of P, side 2      | 0.0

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
  P_k &\leftarrow k_{\mathrm{base},k}(V_{rk}I_{rk} + V_{ik}I_{ik}) \quad k = 1, 2 \\
  Q_k &\leftarrow k_{\mathrm{base},k}(V_{ik}I_{rk} - V_{rk}I_{ik}) \quad k = 1, 2 \\
  u_\mathrm{ref} &\leftarrow \dfrac{U^\mathrm{ref}}{U_\mathrm{rated}} \\
  \hat{u} &\leftarrow u_\mathrm{ref} + \dfrac{10^{-9}}{u_\mathrm{ref}^3} \\
  p_c &\leftarrow \dfrac{S_c^\mathrm{base}}{S_1^\mathrm{base}}P_c \\
  b_c &\leftarrow \begin{cases} \ell_{Bc} & p_c + \ell_{Ac} > 0 \\
  -\ell_{Bc} & \text{otherwise} \end{cases} \\
  i_c &\leftarrow \min\left(-\dfrac{p_c + \ell_{Ac}}{\hat{u} - b_c}, -\dfrac{p_c + \ell_{Cc}}{\hat{u}}\right) \\
  i_{L1}, i_{L2} &\leftarrow (1 - 2s_I)i_c \\
  u_1 &\leftarrow u_\mathrm{ref} + s_I R i_{L1} \\
  u_2 &\leftarrow u_1 - R i_{L1} \\
  u_C &\leftarrow \dfrac{1}{2}(u_1 + u_2) \\
  P_{\mathrm{loss}k} &\leftarrow \ell_{Ck} + h\left(\ell_{Ak} - \ell_{Ck} + \ell_{Bk}\sqrt{i_{L1}^2 + 10^{-12}}\right) \quad k = 1, 2 \\
  E_\mathrm{CH}, x_\mathrm{fb}, x_\mathrm{CH}, s &\leftarrow 0 \\
  s_{Ak}, s_{Bk} &\leftarrow 0 \quad k = 1, 2 \\
  \delta_k &\leftarrow \text{atan2}(V_{ik}, V_{rk}) \quad k = 1, 2 \\
  V_{Mk}, V_{Lk}, V_{Sk}, V_{Tk} &\leftarrow E_{Ck} \quad k = 1, 2 \\
  P_{Mk} &\leftarrow P_k \quad k = 1, 2 \\
  Q_{Rk} &\leftarrow L\left((1 - s_{Fk})k_{\mathrm{base},k}Q_k^\mathrm{ref} + s_{Fk}L(\rho_k^\mathrm{ref};\, z_k^{\min}, z_k^{\max})\sqrt{P_{Mk}^2 + 10^{-12}};\, Q_k^{\min}, Q_k^{\max}\right) \quad k = 1, 2 \\
  x_{Vk} &\leftarrow s_{Vk}(Q_k - Q_{Rk}) \quad k = 1, 2 \\
  I_F &\leftarrow \dfrac{P_c}{E_{Cc}} \\
  x_{Q1} &\leftarrow \dfrac{s_I Q_1}{E_{C1}} \\
  x_{Q2}, x_D, x_P &\leftarrow 0 \\
  P_R &\leftarrow k_{\mathrm{base},2}P^\mathrm{ref} \\
  I_{dk}^{\max} &\leftarrow I_{Tk}^{\max} \quad k = 1, 2 \\
  I_{d2}^{\min} &\leftarrow I_{T2}^{\min} \\
  E_{Xr} &\leftarrow V_{r1} + k_{\mathrm{base},1}(R_a I_{r1} - X_a I_{i1}) \\
  E_{Xi} &\leftarrow V_{i1} + k_{\mathrm{base},1}(R_a I_{i1} + X_a I_{r1}) \\
  E_X &\leftarrow \sqrt{E_{Xr}^2 + E_{Xi}^2} \\
  \delta_{c0} &\leftarrow \text{atan2}(E_{Xi}, E_{Xr}) \\
  x_X &\leftarrow 0
\end{aligned}
```

### Initialization Validation

```math
\begin{aligned}
  i_{d1} &= i_{L1} \\
  i_{d2} &= -i_{L1}
\end{aligned}
```

## Monitors

Monitor | Units  | Description                             | Note
--------|--------|-----------------------------------------|----------------
`p1`    | [p.u.] | Active power into bus 1                 | System base
`q1`    | [p.u.] | Reactive power into bus 1               | System base
`p2`    | [p.u.] | Active power into bus 2                 | System base
`q2`    | [p.u.] | Reactive power into bus 2               | System base
`udc1`  | [kV]   | DC voltage of converter 1               |
`udc2`  | [kV]   | DC voltage of converter 2               |
`idc1`  | [kA]   | DC current of converter 1 into the line |
`idc2`  | [kA]   | DC current of converter 2 into the line |
`ich`   | [kA]   | Chopper current                         |
`ech`   | [MJ]   | Chopper energy                          | $E_\mathrm{CH}$
`trip`  | [-]    | Trip command                            | $s$
