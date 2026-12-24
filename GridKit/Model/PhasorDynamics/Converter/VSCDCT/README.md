# VSCDCT

VSCDCT is a generic model of a DC line between two voltage-source converters.
One converter controls the active power and the other the DC voltage. Each
converter controls its bus voltage or reactive power inside a current limit.

## Notes

- Bus 1 is the From end and bus 2 the To end. One end controls the active power
  into its AC bus, the other the DC voltage. The DC line is algebraic.
- The first group of parameters comes from the power flow. $S_1^{\max} =
  S^\mathrm{base}$.
- The state file must obey the losses: the power at the voltage-controlling end
  may differ from the computed one by $10^{-4}$ p.u. on component base. The
  rest stays as the constant $\Delta P$.
- Power is converted to current with a voltage phasor that follows the terminal
  voltage with a lag of 1 ms. PowerWorld solves this loop in its network
  iteration.
- Without an active current limit in effect, the power limit follows the power
  reference, as the initial condition of the page implies.
- A converter whose limited active current is below the desired one sends its
  present power as a limit. The indicator $g_k$ is a smooth switch, so the
  power settles slightly above the limit, where PowerWorld switches back and
  forth.
- The shared reduction of both currents solves the quadratic equation of the
  page. $\lambda_k$ is its root of smallest absolute value: the active current
  changes by $(1 - m_k)\lambda_k$ and the reactive current by $m_k\lambda_k$ of
  its desired value.
- Without a real root ($r_k = 0$) the page gives the whole current to the
  active power.
- `Xreact1` and `Xreact2` have no effect: the reactive current source and its
  shunt cancel when the network and the model are solved together.
- The controlled voltage is the terminal voltage. A remote bus is not modeled.
- `Iacmax1` and `Iacmax2` are the single `Iacmax` of the page, given for each
  converter.
- The page is corrected in three places: the sign in its fallback of the
  quadratic equation, the term $V_\mathrm{set} - B$ at the To end for `RDC` =
  0, and the minimum loss, which is in kW.
- The state file gives `idc` next to the terminal currents. The desired
  currents start at the terminal currents, so an operating point beyond a
  current limit is not at rest.
- The rule $\text{sqrtramp}$ is defined in [Appendix A](#appendix-a-sqrtramp).

## Block Diagram

![VSCDCT VSC DC line block diagram](../../../../../docs/Figures/PhasorDynamics/VSCDCT/diagram.png)

Figure 1: VSCDCT VSC DC line model. Figure courtesy of the
[PowerWorld VSCDCT model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/VSC%20DC%20Line%20VSCDT.htm).

## Model Parameters

Symbol             | Units      | JSON          | Description                                                    | Typical Value | Note
-------------------|------------|---------------|----------------------------------------------------------------|---------------|-----------------------------------------
$S^\mathrm{base}$  | [MVA]      | `SMAXFROM`    | Rating of the From converter                                   | 1000.0        |
$S_2^{\max}$       | [MVA]      | `SMAXTO`      | Rating of the To converter                                     | 1000.0        |
$w_1$              | [fraction] | `PWFFROM`     | Power weighting factor of the From converter                   | 0.5           | 1 keeps active, 0 keeps reactive current
$w_2$              | [fraction] | `PWFTO`       | Power weighting factor of the To converter                     | 0.5           | 1 keeps active, 0 keeps reactive current
$s_{A1}$           | [boolean]  | `ACMODEFROM`  | AC control mode of the From converter                          | `true`        | 1 voltage; 0 power factor
$s_{A2}$           | [boolean]  | `ACMODETO`    | AC control mode of the To converter                            | `true`        | 1 voltage; 0 power factor
$s_F$              | [boolean]  | `DCMODEFROM`  | DC control mode of the From converter                          | `false`       | 1 power; 0 voltage
$s_T$              | [boolean]  | `DCMODETO`    | DC control mode of the To converter                            | `true`        | 1 power; 0 voltage
$R_\mathrm{dc}$    | [Ohm]      | `RDC`         | Resistance of the DC line                                      | 1.0           |
$U_1^\mathrm{set}$ | [kV]       | `FromVDCSet`  | DC voltage setpoint of the From converter                      | 400.0         | Used at the voltage-controlling end
$U_2^\mathrm{set}$ | [kV]       | `ToVDCSet`    | DC voltage setpoint of the To converter                        | 400.0         | Used at the voltage-controlling end
$L_1^{\min}$       | [kW]       | `FromMinLoss` | Minimum loss of the From converter                             | 0.0           |
$A_1$              | [kW]       | `FromALoss`   | Constant loss of the From converter                            | 1000.0        |
$B_1$              | [kW/A]     | `FromBLoss`   | Loss per DC current of the From converter                      | 2.0           |
$L_2^{\min}$       | [kW]       | `ToMinLoss`   | Minimum loss of the To converter                               | 0.0           |
$A_2$              | [kW]       | `ToALoss`     | Constant loss of the To converter                              | 1000.0        |
$B_2$              | [kW/A]     | `ToBLoss`     | Loss per DC current of the To converter                        | 2.0           |
$T_{po1}$          | [s]        | `Tpo1`        | Active power lag of the From converter                         | 0.05          |
$T_{acm1}$         | [s]        | `Tacm1`       | Voltage measurement lag of the From converter                  | 0.02          |
$K_{p1}$           | [p.u.]     | `Kp1`         | Reactive control gain of the From converter                    | 1.0           |
$T_{ac1}$          | [s]        | `Tac1`        | Reactive control integral time constant of the From converter  | 0.1           |
$D_1$              | [p.u.]     | `Droop1`      | Reactive droop gain of the From converter                      | 0.0           |
$K_{t1}$           | [p.u.]     | `Kt1`         | Reactive power limit feedback gain of the From converter       | 1.0           |
$K_{tp1}$          | [p.u.]     | `Ktp1`        | Reactive current limit feedback gain of the From converter     | 1.0           |
$L_{VC1}$          | [p.u.]     | `VCLimit1`    | Symmetric reactive control limit of the From converter         | 0.0           | Above 0 it replaces `Qmax1` and `Qmin1`
$Q_1^{\max}$       | [Mvar]     | `Qmax1`       | Maximum reactive power of the From converter                   | 500.0         |
$Q_1^{\min}$       | [Mvar]     | `Qmin1`       | Minimum reactive power of the From converter                   | -500.0        |
$I_1^{\max}$       | [p.u.]     | `Iacmax1`     | Maximum AC current of the From converter                       | 1.2           |
$X_{r1}$           | [p.u.]     | `Xreact1`     | Reactance of the reactive current source of the From converter | 0.1           | No effect in a simultaneous solution
$V_1^{\max}$       | [p.u.]     | `Vcmx1`       | High-voltage limit of the From terminal                        | 1.2           |
$T_{po2}$          | [s]        | `Tpo2`        | Active power lag of the To converter                           | 0.05          |
$T_{acm2}$         | [s]        | `Tacm2`       | Voltage measurement lag of the To converter                    | 0.02          |
$K_{p2}$           | [p.u.]     | `Kp2`         | Reactive control gain of the To converter                      | 1.0           |
$T_{ac2}$          | [s]        | `Tac2`        | Reactive control integral time constant of the To converter    | 0.1           |
$D_2$              | [p.u.]     | `Droop2`      | Reactive droop gain of the To converter                        | 0.0           |
$K_{t2}$           | [p.u.]     | `Kt2`         | Reactive power limit feedback gain of the To converter         | 1.0           |
$K_{tp2}$          | [p.u.]     | `Ktp2`        | Reactive current limit feedback gain of the To converter       | 1.0           |
$L_{VC2}$          | [p.u.]     | `VCLimit2`    | Symmetric reactive control limit of the To converter           | 0.0           | Above 0 it replaces `Qmax2` and `Qmin2`
$Q_2^{\max}$       | [Mvar]     | `Qmax2`       | Maximum reactive power of the To converter                     | 500.0         |
$Q_2^{\min}$       | [Mvar]     | `Qmin2`       | Minimum reactive power of the To converter                     | -500.0        |
$I_2^{\max}$       | [p.u.]     | `Iacmax2`     | Maximum AC current of the To converter                         | 1.2           |
$X_{r2}$           | [p.u.]     | `Xreact2`     | Reactance of the reactive current source of the To converter   | 0.1           | No effect in a simultaneous solution
$V_2^{\max}$       | [p.u.]     | `Vcmx2`       | High-voltage limit of the To terminal                          | 1.2           |
$T_\mathrm{DCL}$   | [s]        | `TpoDCL`      | DC power order lag                                             | 0.05          |
$T_\mathrm{lim}$   | [s]        | `Tpolim`      | Power limit lag                                                | 0.05          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_{po1}, T_{acm1}, T_{ac1}, T_{po2}, T_{acm2}, T_{ac2}, T_\mathrm{DCL}, T_\mathrm{lim}\} \\
  S^\mathrm{base} &> 0 \\
  w_1, w_2, R_\mathrm{dc}, L_1^{\min}, A_1, B_1, L_2^{\min}, A_2, B_2, D_1, K_{t1}, K_{tp1}, L_{VC1}, X_{r1}, D_2, K_{t2}, K_{tp2}, L_{VC2}, X_{r2} &\ge 0 \\
  s_{A1}, s_{A2}, s_F, s_T &\in \{0, 1\} \\
  S_2^{\max} &> 0 \\
  s_F + s_T &= 1 \\
  U^\mathrm{set} &> 0 \\
  w_1 &\le 1 \\
  K_{p1} &> 0 \\
  q_1^{\min} &< q_1^{\max} \\
  I_1^{\max} &> 0 \\
  w_2 &\le 1 \\
  K_{p2} &> 0 \\
  q_2^{\min} &< q_2^{\max} \\
  I_2^{\max} &> 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  k_S &= \dfrac{S_2^{\max}}{S^\mathrm{base}} \\
  n_d &= 1 - 2s_F \\
  U^\mathrm{set} &= s_F U_2^\mathrm{set} + (1 - s_F)U_1^\mathrm{set} \\
  k_U &= \dfrac{n_d U^\mathrm{set}}{S^\mathrm{base}} \\
  k_R &= \dfrac{R_\mathrm{dc}}{S^\mathrm{base}} \\
  s_{L1} &= \begin{cases} 1 & L_1^{\min} > A_1 \\
  0 & \text{otherwise} \end{cases} \\
  s_{Q1} &= \begin{cases} 1 & w_1 = 0 \\
  0 & \text{otherwise} \end{cases} \\
  s_{P1} &= \begin{cases} 1 & w_1 = 1 \\
  0 & \text{otherwise} \end{cases} \\
  m_1 &= \begin{cases} w_1 & 0 < w_1 < 1 \\
  \dfrac{1}{2} & \text{otherwise} \end{cases} \\
  q_1^{\min}, q_1^{\max} &= \begin{cases} -L_{VC1}, L_{VC1} & L_{VC1} > 0 \\
  \dfrac{Q_1^{\min}}{S_1^{\max}}, \dfrac{Q_1^{\max}}{S_1^{\max}} & \text{otherwise} \end{cases} \\
  s_{L2} &= \begin{cases} 1 & L_2^{\min} > A_2 \\
  0 & \text{otherwise} \end{cases} \\
  s_{Q2} &= \begin{cases} 1 & w_2 = 0 \\
  0 & \text{otherwise} \end{cases} \\
  s_{P2} &= \begin{cases} 1 & w_2 = 1 \\
  0 & \text{otherwise} \end{cases} \\
  m_2 &= \begin{cases} w_2 & 0 < w_2 < 1 \\
  \dfrac{1}{2} & \text{otherwise} \end{cases} \\
  q_2^{\min}, q_2^{\max} &= \begin{cases} -L_{VC2}, L_{VC2} & L_{VC2} > 0 \\
  \dfrac{Q_2^{\min}}{S_2^{\max}}, \dfrac{Q_2^{\max}}{S_2^{\max}} & \text{otherwise} \end{cases} \\
  T_V &= 10^{-3} \\
  \Delta P &= P_v - P_v^\mathrm{calc} \quad \text{initially}
\end{aligned}
```

## Model Ports

Name     | Port  | Init  | Description
---------|-------|-------|----------------------------------------------------
`bus1`   | Bus   | Known | Bus-1 terminal voltage; required
`bus2`   | Bus   | Known | Bus-2 terminal voltage; required
`pref`   | Input | Known | Active power reference of the power-controlling end
`vqref1` | Input | Known | Reactive control reference of bus 1
`vqref2` | Input | Known | Reactive control reference of bus 2

## Model Variables

### Internal Variables

#### Differential

Symbol           | Units  | Description                                                    | Note
-----------------|--------|----------------------------------------------------------------|-----------------------------------
$P_{d1}$         | [p.u.] | Desired active power into bus 1                                | State 1 in Fig. 1; on $S_1^{\max}$
$x_{Q1}$         | [p.u.] | Reactive control integrator, bus 1                             | State 2 in Fig. 1; on $S_1^{\max}$
$V_{f1}$         | [p.u.] | Filtered voltage of bus 1                                      | State 3 in Fig. 1
$P_{d2}$         | [p.u.] | Desired active power into bus 2                                | State 4 in Fig. 1; on $S_2^{\max}$
$x_{Q2}$         | [p.u.] | Reactive control integrator, bus 2                             | State 5 in Fig. 1; on $S_2^{\max}$
$V_{f2}$         | [p.u.] | Filtered voltage of bus 2                                      | State 6 in Fig. 1
$V_{Tr1}$        | [p.u.] | Real part of the voltage that converts the power of end 1      | Lag of 1 ms
$V_{Tr2}$        | [p.u.] | Real part of the voltage that converts the power of end 2      | Lag of 1 ms
$V_{Ti1}$        | [p.u.] | Imaginary part of the voltage that converts the power of end 1 | Lag of 1 ms
$V_{Ti2}$        | [p.u.] | Imaginary part of the voltage that converts the power of end 2 | Lag of 1 ms
$P_\mathrm{ord}$ | [p.u.] | Power order at the power-controlling end                       | State 7 in Fig. 1; component base
$P_\mathrm{lim}$ | [p.u.] | Power limit at the power-controlling end                       | State 8 in Fig. 1; component base

#### Algebraic

Symbol                  | Units  | Description                                                            | Note
------------------------|--------|------------------------------------------------------------------------|-------------------------------------------
$P_\mathrm{in}$         | [p.u.] | Input of the power limit                                               | $P_{limitinput}$ in Fig. 1; component base
$I_\mathrm{dc}$         | [kA]   | DC current from bus 1 to bus 2                                         |
$P_v$                   | [p.u.] | Power setpoint of the voltage-controlling end                          | Component base
$I_\mathrm{t}$          | [kA]   | DC current of the translated power limit                               |
$P_\mathrm{t}$          | [p.u.] | Power limit of the voltage-controlling end translated to the other end | Component base
$Q_1$                   | [p.u.] | Reactive power into bus 1                                              | On $S_1^{\max}$
$u_{Q1}$                | [p.u.] | Proportional part of the reactive control, bus 1                       | On $S_1^{\max}$
$I_{pd1}$               | [p.u.] | Desired active current, bus 1                                          | On $S_1^{\max}$
$I_{qd1}$               | [p.u.] | Desired reactive current, bus 1                                        | On $S_1^{\max}$
$I_{\mathrm{circ}1}$    | [p.u.] | Current left beside the current with priority, bus 1                   | On $S_1^{\max}$
$\lambda_1$             | [p.u.] | Relative change by the shared reduction, bus 1                         |
$I_{p1}$                | [p.u.] | Limited active current, bus 1                                          | On $S_1^{\max}$
$I_{q1}$                | [p.u.] | Limited reactive current, bus 1                                        | On $S_1^{\max}$
$I_{q1}^\mathrm{extra}$ | [p.u.] | Reactive current absorbed by the high-voltage limit, bus 1             | On $S_1^{\max}$
$Q_2$                   | [p.u.] | Reactive power into bus 2                                              | On $S_2^{\max}$
$u_{Q2}$                | [p.u.] | Proportional part of the reactive control, bus 2                       | On $S_2^{\max}$
$I_{pd2}$               | [p.u.] | Desired active current, bus 2                                          | On $S_2^{\max}$
$I_{qd2}$               | [p.u.] | Desired reactive current, bus 2                                        | On $S_2^{\max}$
$I_{\mathrm{circ}2}$    | [p.u.] | Current left beside the current with priority, bus 2                   | On $S_2^{\max}$
$\lambda_2$             | [p.u.] | Relative change by the shared reduction, bus 2                         |
$I_{p2}$                | [p.u.] | Limited active current, bus 2                                          | On $S_2^{\max}$
$I_{q2}$                | [p.u.] | Limited reactive current, bus 2                                        | On $S_2^{\max}$
$I_{q2}^\mathrm{extra}$ | [p.u.] | Reactive current absorbed by the high-voltage limit, bus 2             | On $S_2^{\max}$
$I_{r1}$                | [p.u.] | Real current into bus 1                                                | System base
$I_{i1}$                | [p.u.] | Imaginary current into bus 1                                           | System base
$I_{r2}$                | [p.u.] | Real current into bus 2                                                | System base
$I_{i2}$                | [p.u.] | Imaginary current into bus 2                                           | System base

### External Variables

#### Differential

None.

#### Algebraic

Symbol             | Units  | Description                                         | Note
-------------------|--------|-----------------------------------------------------|----------------------------------------------------------------------------------------------------------------
$V_{r1}$           | [p.u.] | Voltage of bus 1, real component                    | Bus input `bus1`
$V_{i1}$           | [p.u.] | Voltage of bus 1, imaginary component               | Bus input `bus1`
$V_{r2}$           | [p.u.] | Voltage of bus 2, real component                    | Bus input `bus2`
$V_{i2}$           | [p.u.] | Voltage of bus 2, imaginary component               | Bus input `bus2`
$P^\mathrm{ref}$   | [p.u.] | Active power reference of the power-controlling end | Signal port `pref`; system base; $P_{main}$ in Fig. 1
$X_1^\mathrm{ref}$ | [p.u.] | Reactive control reference of bus 1                 | Signal port `vqref1`; $VQ_{ref1}$ in Fig. 1; voltage with $s_{A1} = 1$, otherwise reactive power on system base
$X_2^\mathrm{ref}$ | [p.u.] | Reactive control reference of bus 2                 | Signal port `vqref2`; $VQ_{ref2}$ in Fig. 1; voltage with $s_{A2} = 1$, otherwise reactive power on system base

## Model Equations

Functions: [`clamp`](../../../../CommonMath.md#clamp), [`min`](../../../../CommonMath.md#minimum), [`ramp`](../../../../CommonMath.md#ramp), [`sigmoid`](../../../../CommonMath.md#logistic-function).

```math
\begin{aligned}
  E_{C1} &= \sqrt{V_{r1}^2 + V_{i1}^2} \\
  E_{C2} &= \sqrt{V_{r2}^2 + V_{i2}^2} \\
  P_\mathrm{main} &= k_\mathrm{base}P^\mathrm{ref} \\
  s_\mathrm{main} &= \text{sigmoid}(|P_\mathrm{lim}| - |P_\mathrm{main}|) \\
  V_{T1} &= \sqrt[4]{(V_{Tr1}^2 + V_{Ti1}^2)^2 + 10^{-8}} \\
  g_1 &= \text{sigmoid}\left(\sqrt{(1 - s_{P1})I_{qd1}^2 + I_{pd1}^2 + 10^{-12}} - I_1^{\max}\right) \\
  P_{L1} &= V_{T1}I_{p1} \\
  c_1 &= I_{pd1}^2 + I_{qd1}^2 - (I_1^{\max})^2 \\
  a_1 &= (1 - m_1)^2I_{pd1}^2 + m_1^2I_{qd1}^2 + 10^{-9} \\
  b_1 &= (1 - m_1)I_{pd1}^2 + m_1 I_{qd1}^2 \\
  r_1 &= \text{sigmoid}\left(\dfrac{b_1^2}{a_1} - c_1\right) \\
  V_{T2} &= \sqrt[4]{(V_{Tr2}^2 + V_{Ti2}^2)^2 + 10^{-8}} \\
  g_2 &= \text{sigmoid}\left(\sqrt{(1 - s_{P2})I_{qd2}^2 + I_{pd2}^2 + 10^{-12}} - I_2^{\max}\right) \\
  P_{L2} &= k_S V_{T2}I_{p2} \\
  c_2 &= I_{pd2}^2 + I_{qd2}^2 - (I_2^{\max})^2 \\
  a_2 &= (1 - m_2)^2I_{pd2}^2 + m_2^2I_{qd2}^2 + 10^{-9} \\
  b_2 &= (1 - m_2)I_{pd2}^2 + m_2 I_{qd2}^2 \\
  r_2 &= \text{sigmoid}\left(\dfrac{b_2^2}{a_2} - c_2\right) \\
  g_p &= s_F g_1 + (1 - s_F)g_2 \\
  g_v &= s_F g_2 + (1 - s_F)g_1 \\
  P_{Lp} &= s_F P_{L1} + (1 - s_F)P_{L2} \\
  P_{Lv} &= s_F P_{L2} + (1 - s_F)P_{L1} \\
  s_\mathrm{both} &= \text{sigmoid}(|P_\mathrm{t}| - |P_{Lp}|) \\
  P_\mathrm{VSC1} &= s_F P_\mathrm{ord} + (1 - s_F)P_v \\
  P_\mathrm{VSC2} &= s_F P_v + (1 - s_F)P_\mathrm{ord} \\
  L_1(I) &= 10^{-3}A_1 + B_1\sqrt{I^2 + 10^{-12}} + s_{L1}\,\text{ramp}\left(10^{-3}L_1^{\min} - 10^{-3}A_1 - B_1\sqrt{I^2 + 10^{-12}}\right) \\
  L_2(I) &= 10^{-3}A_2 + B_2\sqrt{I^2 + 10^{-12}} + s_{L2}\,\text{ramp}\left(10^{-3}L_2^{\min} - 10^{-3}A_2 - B_2\sqrt{I^2 + 10^{-12}}\right) \\
  L_p(I) &= s_F L_1(I) + (1 - s_F)L_2(I) \\
  L_v(I) &= s_F L_2(I) + (1 - s_F)L_1(I)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{P}_{d1} + \dfrac{1}{T_{po1}}\left(P_\mathrm{VSC1} - P_{d1}\right) \\
  0 &= -\dot{x}_{Q1} + \dfrac{1}{T_{ac1}}\left[u_{Q1} - K_{t1}(u_{Q1} + x_{Q1} - V_{T1}I_{qd1}) - K_{tp1}(I_{qd1} - I_{q1})\right] \\
  0 &= -\dot{V}_{f1} + \dfrac{1}{T_{acm1}}(E_{C1} - V_{f1}) \\
  0 &= -\dot{P}_{d2} + \dfrac{1}{T_{po2}}\left(\dfrac{P_\mathrm{VSC2}}{k_S} - P_{d2}\right) \\
  0 &= -\dot{x}_{Q2} + \dfrac{1}{T_{ac2}}\left[u_{Q2} - K_{t2}(u_{Q2} + x_{Q2} - V_{T2}I_{qd2}) - K_{tp2}(I_{qd2} - I_{q2})\right] \\
  0 &= -\dot{V}_{f2} + \dfrac{1}{T_{acm2}}(E_{C2} - V_{f2}) \\
  0 &= -\dot{V}_{Tr1} + \dfrac{1}{T_V}(V_{r1} - V_{Tr1}) \\
  0 &= -\dot{V}_{Tr2} + \dfrac{1}{T_V}(V_{r2} - V_{Tr2}) \\
  0 &= -\dot{V}_{Ti1} + \dfrac{1}{T_V}(V_{i1} - V_{Ti1}) \\
  0 &= -\dot{V}_{Ti2} + \dfrac{1}{T_V}(V_{i2} - V_{Ti2}) \\
  0 &= -\dot{P}_\mathrm{ord} + \dfrac{1}{T_\mathrm{DCL}}\left[s_\mathrm{main}P_\mathrm{main} + (1 - s_\mathrm{main})P_\mathrm{lim} - P_\mathrm{ord}\right] \\
  0 &= -\dot{P}_\mathrm{lim} + \dfrac{1}{T_\mathrm{lim}}(P_\mathrm{in} - P_\mathrm{lim})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -P_\mathrm{in} + (1 - g_p)(1 - g_v)P_\mathrm{main} + g_p(1 - g_v)P_{Lp} + (1 - g_p)g_v P_\mathrm{t} + g_p g_v\left[s_\mathrm{both}P_{Lp} + (1 - s_\mathrm{both})P_\mathrm{t}\right] \\
  0 &= -P_\mathrm{ord} + k_U I_\mathrm{dc} - k_R I_\mathrm{dc}^2 - \dfrac{L_p(I_\mathrm{dc})}{S^\mathrm{base}} \\
  0 &= -P_v + \Delta P - k_U I_\mathrm{dc} - \dfrac{L_v(I_\mathrm{dc})}{S^\mathrm{base}} \\
  0 &= -P_{Lv} + \Delta P - k_U I_\mathrm{t} - \dfrac{L_v(I_\mathrm{t})}{S^\mathrm{base}} \\
  0 &= -P_\mathrm{t} + k_U I_\mathrm{t} - k_R I_\mathrm{t}^2 - \dfrac{L_p(I_\mathrm{t})}{S^\mathrm{base}} \\
  0 &= -Q_1 + V_{T1}(I_{q1} - I_{q1}^\mathrm{extra}) \\
  0 &= -u_{Q1} + K_{p1}\left[\left(s_{A1} + (1 - s_{A1})k_\mathrm{base}\right)X_1^\mathrm{ref} - s_{A1}(V_{f1} + D_1 Q_1) - (1 - s_{A1})Q_1\right] \\
  0 &= -I_{pd1} + \dfrac{P_{d1}}{V_{T1}} \\
  0 &= -I_{qd1} + \dfrac{1}{V_{T1}}\,\text{clamp}(u_{Q1} + x_{Q1};\, q_1^{\min}, q_1^{\max}) \\
  0 &= -I_{\mathrm{circ}1} + \text{sqrtramp}\left((I_1^{\max})^2 - (s_{Q1}I_{qd1} + s_{P1}I_{pd1})^2\right) \\
  0 &= -\lambda_1 - \dfrac{\text{ramp}(c_1)}{b_1 + \text{sqrtramp}\left(b_1^2 - a_1\,\text{ramp}(c_1)\right) + 10^{-9}} \\
  0 &= -I_{p1} + s_{Q1}\,\text{clamp}(I_{pd1};\, -I_{\mathrm{circ}1}, I_{\mathrm{circ}1}) + s_{P1}\,\text{clamp}(I_{pd1};\, -I_1^{\max}, I_1^{\max}) + (1 - s_{Q1} - s_{P1})\left[r_1\left(1 + (1 - m_1)\lambda_1\right)I_{pd1} + (1 - r_1)\dfrac{I_1^{\max}I_{pd1}}{\sqrt{I_{pd1}^2 + 10^{-12}}}\right] \\
  0 &= -I_{q1} + s_{Q1}\,\text{clamp}(I_{qd1};\, -I_1^{\max}, I_1^{\max}) + s_{P1}\,\text{clamp}(I_{qd1};\, -I_{\mathrm{circ}1}, I_{\mathrm{circ}1}) + (1 - s_{Q1} - s_{P1})r_1(1 + m_1\lambda_1)I_{qd1} \\
  0 &= -\text{min}(I_{q1}^\mathrm{extra}, V_1^{\max} - E_{C1}) \\
  0 &= -Q_2 + V_{T2}(I_{q2} - I_{q2}^\mathrm{extra}) \\
  0 &= -u_{Q2} + K_{p2}\left[\left(s_{A2} + (1 - s_{A2})\dfrac{k_\mathrm{base}}{k_S}\right)X_2^\mathrm{ref} - s_{A2}(V_{f2} + D_2 Q_2) - (1 - s_{A2})Q_2\right] \\
  0 &= -I_{pd2} + \dfrac{P_{d2}}{V_{T2}} \\
  0 &= -I_{qd2} + \dfrac{1}{V_{T2}}\,\text{clamp}(u_{Q2} + x_{Q2};\, q_2^{\min}, q_2^{\max}) \\
  0 &= -I_{\mathrm{circ}2} + \text{sqrtramp}\left((I_2^{\max})^2 - (s_{Q2}I_{qd2} + s_{P2}I_{pd2})^2\right) \\
  0 &= -\lambda_2 - \dfrac{\text{ramp}(c_2)}{b_2 + \text{sqrtramp}\left(b_2^2 - a_2\,\text{ramp}(c_2)\right) + 10^{-9}} \\
  0 &= -I_{p2} + s_{Q2}\,\text{clamp}(I_{pd2};\, -I_{\mathrm{circ}2}, I_{\mathrm{circ}2}) + s_{P2}\,\text{clamp}(I_{pd2};\, -I_2^{\max}, I_2^{\max}) + (1 - s_{Q2} - s_{P2})\left[r_2\left(1 + (1 - m_2)\lambda_2\right)I_{pd2} + (1 - r_2)\dfrac{I_2^{\max}I_{pd2}}{\sqrt{I_{pd2}^2 + 10^{-12}}}\right] \\
  0 &= -I_{q2} + s_{Q2}\,\text{clamp}(I_{qd2};\, -I_2^{\max}, I_2^{\max}) + s_{P2}\,\text{clamp}(I_{qd2};\, -I_{\mathrm{circ}2}, I_{\mathrm{circ}2}) + (1 - s_{Q2} - s_{P2})r_2(1 + m_2\lambda_2)I_{qd2} \\
  0 &= -\text{min}(I_{q2}^\mathrm{extra}, V_2^{\max} - E_{C2}) \\
  0 &= -k_\mathrm{base} I_{r1} + \dfrac{I_{p1}V_{Tr1} + (I_{q1} - I_{q1}^\mathrm{extra})V_{Ti1}}{V_{T1}} \\
  0 &= -k_\mathrm{base} I_{i1} + \dfrac{I_{p1}V_{Ti1} - (I_{q1} - I_{q1}^\mathrm{extra})V_{Tr1}}{V_{T1}} \\
  0 &= -\dfrac{k_\mathrm{base}}{k_S} I_{r2} + \dfrac{I_{p2}V_{Tr2} + (I_{q2} - I_{q2}^\mathrm{extra})V_{Ti2}}{V_{T2}} \\
  0 &= -\dfrac{k_\mathrm{base}}{k_S} I_{i2} + \dfrac{I_{p2}V_{Ti2} - (I_{q2} - I_{q2}^\mathrm{extra})V_{Tr2}}{V_{T2}}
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

Symbol             | Units  | JSON         | Description                                         | Default
-------------------|--------|--------------|-----------------------------------------------------|--------
$I_{r1}$           | [p.u.] | `ir1`        | Initial real current into bus 1 on system base      |
$I_{i1}$           | [p.u.] | `ii1`        | Initial imaginary current into bus 1 on system base |
$I_{r2}$           | [p.u.] | `ir2`        | Initial real current into bus 2 on system base      |
$I_{i2}$           | [p.u.] | `ii2`        | Initial imaginary current into bus 2 on system base |
                   | -      | `in_service` | Initial service status                              | `true`
$P^\mathrm{ref}$   | [p.u.] | `pref`       | Active power reference of the power-controlling end | 0.0
$X_1^\mathrm{ref}$ | [p.u.] | `vqref1`     | Reactive control reference of bus 1                 | 0.0
$X_2^\mathrm{ref}$ | [p.u.] | `vqref2`     | Reactive control reference of bus 2                 | 0.0
$I_\mathrm{dc}$    | [kA]   | `idc`        | DC current from bus 1 to bus 2                      |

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
  I_{q1}^\mathrm{extra} &\leftarrow \text{ramp}(E_{C1} - V_1^{\max}) \\
  V_{Ti1} &\leftarrow V_{i1} \\
  V_{Tr1} &\leftarrow V_{r1} \\
  V_{T1} &\leftarrow \sqrt[4]{(V_{Tr1}^2 + V_{Ti1}^2)^2 + 10^{-8}} \\
  I_{q1} &\leftarrow \dfrac{V_{T1}}{E_{C1}^2}k_\mathrm{base}(V_{i1}I_{r1} - V_{r1}I_{i1}) + I_{q1}^\mathrm{extra} \\
  Q_1 &\leftarrow V_{T1}(I_{q1} - I_{q1}^\mathrm{extra}) \\
  I_{q2}^\mathrm{extra} &\leftarrow \text{ramp}(E_{C2} - V_2^{\max}) \\
  V_{Ti2} &\leftarrow V_{i2} \\
  V_{Tr2} &\leftarrow V_{r2} \\
  V_{T2} &\leftarrow \sqrt[4]{(V_{Tr2}^2 + V_{Ti2}^2)^2 + 10^{-8}} \\
  I_{q2} &\leftarrow \dfrac{V_{T2}}{E_{C2}^2}\dfrac{k_\mathrm{base}}{k_S}(V_{i2}I_{r2} - V_{r2}I_{i2}) + I_{q2}^\mathrm{extra} \\
  Q_2 &\leftarrow V_{T2}(I_{q2} - I_{q2}^\mathrm{extra}) \\
  V_{f1} &\leftarrow E_{C1} \\
  I_{p1} &\leftarrow \dfrac{V_{T1}}{E_{C1}^2}k_\mathrm{base}(V_{r1}I_{r1} + V_{i1}I_{i1}) \\
  I_{pd1} &\leftarrow I_{p1} \\
  I_{qd1} &\leftarrow I_{q1} \\
  I_{\mathrm{circ}1} &\leftarrow \text{sqrtramp}\left((I_1^{\max})^2 - (s_{Q1}I_{qd1} + s_{P1}I_{pd1})^2\right) \\
  a_1 &\leftarrow (1 - m_1)^2I_{pd1}^2 + m_1^2I_{qd1}^2 + 10^{-9} \\
  b_1 &\leftarrow (1 - m_1)I_{pd1}^2 + m_1 I_{qd1}^2 \\
  c_1 &\leftarrow I_{pd1}^2 + I_{qd1}^2 - (I_1^{\max})^2 \\
  \lambda_1 &\leftarrow -\dfrac{\text{ramp}(c_1)}{b_1 + \text{sqrtramp}\left(b_1^2 - a_1\,\text{ramp}(c_1)\right) + 10^{-9}} \\
  P_{d1} &\leftarrow V_{T1}I_{pd1} \\
  u_{Q1} &\leftarrow K_{p1}\left[\left(s_{A1} + (1 - s_{A1})k_\mathrm{base}\right)X_1^\mathrm{ref} - s_{A1}(V_{f1} + D_1 Q_1) - (1 - s_{A1})Q_1\right] \\
  x_{Q1} &\leftarrow V_{T1}I_{qd1} - u_{Q1} \\
  V_{f2} &\leftarrow E_{C2} \\
  I_{p2} &\leftarrow \dfrac{V_{T2}}{E_{C2}^2}\dfrac{k_\mathrm{base}}{k_S}(V_{r2}I_{r2} + V_{i2}I_{i2}) \\
  I_{pd2} &\leftarrow I_{p2} \\
  I_{qd2} &\leftarrow I_{q2} \\
  I_{\mathrm{circ}2} &\leftarrow \text{sqrtramp}\left((I_2^{\max})^2 - (s_{Q2}I_{qd2} + s_{P2}I_{pd2})^2\right) \\
  a_2 &\leftarrow (1 - m_2)^2I_{pd2}^2 + m_2^2I_{qd2}^2 + 10^{-9} \\
  b_2 &\leftarrow (1 - m_2)I_{pd2}^2 + m_2 I_{qd2}^2 \\
  c_2 &\leftarrow I_{pd2}^2 + I_{qd2}^2 - (I_2^{\max})^2 \\
  \lambda_2 &\leftarrow -\dfrac{\text{ramp}(c_2)}{b_2 + \text{sqrtramp}\left(b_2^2 - a_2\,\text{ramp}(c_2)\right) + 10^{-9}} \\
  P_{d2} &\leftarrow V_{T2}I_{pd2} \\
  u_{Q2} &\leftarrow K_{p2}\left[\left(s_{A2} + (1 - s_{A2})\dfrac{k_\mathrm{base}}{k_S}\right)X_2^\mathrm{ref} - s_{A2}(V_{f2} + D_2 Q_2) - (1 - s_{A2})Q_2\right] \\
  x_{Q2} &\leftarrow V_{T2}I_{qd2} - u_{Q2} \\
  P_\mathrm{ord} &\leftarrow s_F P_{d1} + (1 - s_F)k_S P_{d2} \\
  P_v &\leftarrow s_F k_S P_{d2} + (1 - s_F)P_{d1} \\
  I_\mathrm{t} &\leftarrow I_\mathrm{dc} \\
  P_\mathrm{t} &\leftarrow k_U I_\mathrm{t} - k_R I_\mathrm{t}^2 - \dfrac{L_p(I_\mathrm{t})}{S^\mathrm{base}} \\
  P_{L1} &\leftarrow V_{T1}I_{p1} \\
  P_{L2} &\leftarrow k_S V_{T2}I_{p2} \\
  P_{Lp} &\leftarrow s_F P_{L1} + (1 - s_F)P_{L2} \\
  s_\mathrm{both} &\leftarrow \text{sigmoid}(|P_\mathrm{t}| - |P_{Lp}|) \\
  g_1 &\leftarrow \text{sigmoid}\left(\sqrt{(1 - s_{P1})I_{qd1}^2 + I_{pd1}^2 + 10^{-12}} - I_1^{\max}\right) \\
  g_2 &\leftarrow \text{sigmoid}\left(\sqrt{(1 - s_{P2})I_{qd2}^2 + I_{pd2}^2 + 10^{-12}} - I_2^{\max}\right) \\
  g_p &\leftarrow s_F g_1 + (1 - s_F)g_2 \\
  g_v &\leftarrow s_F g_2 + (1 - s_F)g_1 \\
  P_\mathrm{main} &\leftarrow k_\mathrm{base}P^\mathrm{ref} \\
  P_\mathrm{in} &\leftarrow (1 - g_p)(1 - g_v)P_\mathrm{main} + g_p(1 - g_v)P_{Lp} + (1 - g_p)g_v P_\mathrm{t} + g_p g_v\left[s_\mathrm{both}P_{Lp} + (1 - s_\mathrm{both})P_\mathrm{t}\right] \\
  P_\mathrm{lim} &\leftarrow P_\mathrm{in} \\
  \Delta P &\leftarrow P_v + k_U I_\mathrm{dc} + \dfrac{L_v(I_\mathrm{dc})}{S^\mathrm{base}}
\end{aligned}
```

## Monitors

Monitor   | Units  | Description                      | Note
----------|--------|----------------------------------|------------
`p1`      | [p.u.] | Active power into bus 1          | System base
`q1`      | [p.u.] | Reactive power into bus 1        | System base
`p2`      | [p.u.] | Active power into bus 2          | System base
`q2`      | [p.u.] | Reactive power into bus 2        | System base
`idc`     | [kA]   | DC current from bus 1 to bus 2   |
`vdcfrom` | [kV]   | DC voltage of the From converter |
`vdcto`   | [kV]   | DC voltage of the To converter   |

## Appendix A: `sqrtramp`

The current left on the current circle uses a smooth $\sqrt{\max(x, 0)}$
with the CommonMath
[smoothing scale](../../../../CommonMath.md#primitives) $\mu$:

```math
\begin{aligned}
  h(x) &= \dfrac{1}{2}\left(x + \sqrt{x^2 + 10^{-12}}\right) \\
  \text{sqrtramp}(x) &= \dfrac{h(x)}{\sqrt{h(x) + \mu^{-2}}}
\end{aligned}
```
