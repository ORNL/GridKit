# VHVDC2

VHVDC2 is a generic model of a DC line between two voltage-source converters.
The rectifier controls the DC voltage, the inverter the transferred power, and
each converter its reactive power or bus voltage. It is VHVDC1 with per-unit
controls on an AC base, optional limit curves, and blocking voltages that
depend on the initial power.

## Notes

- Bus 1 is the From end and bus 2 the To end. The converter that takes active
  power from its bus initially is the rectifier and controls the DC voltage;
  the other is the inverter and controls the power.
- The state file gives `udc` and `idc` next to the terminal currents. The two
  converter efficiencies follow from them and are constant, as in PowerWorld.
- DC voltages are in per unit of $U_\mathrm{dc0}$ and DC currents in per unit
  of $I_\mathrm{base}^\mathrm{dc}$. The monitors give kV and kA.
- Blocking has no memory: `plldelay` must be 0 and `Vunblk` must not exceed an
  enabled blocking voltage. The timed and latched restart of PowerWorld is not
  modeled.
- PowerWorld ramps the references through a delay of two time steps. Here the
  delay is the constant $T_\mathrm{rate}$.
- Active power has no current limit: a deep voltage dip increases the active
  current until the filtered voltage lowers the power limit or blocks the line.
- The power is converted to current with a voltage phasor that follows the
  terminal voltage with a lag of 1 ms. PowerWorld solves the constant power in
  its network iteration, which has no solution in a deep fault.
- The capability curve uses $V_{Tk}$, close to the terminal voltage of the
  pseudo code of the page. Its figure names the filtered voltage.
- `RefFlag` = 2 is treated as 0 at a bus with less than 0.001 MW or with a
  reactive power above ten times the active power initially. The page misplaces
  a parenthesis in this condition.
- The smooth deadbands pass a small error inside $D_1$ and $D_2$. The integral
  gains accumulate it slowly, so the output drifts toward the reference.
- The points of the two limit curves must be distinct and in order. PowerWorld
  corrects them; GridKit rejects them.
- Reactive power, active power and voltage are measured at the terminal buses.
  The remote measurement of `MeasFlag`, `MeasBus` and `MeasBranch` is not
  modeled, so states 18 to 21 equal states 5, 6, 9 and 10.
- The blocking voltage is read from the table at the initial DC power. The
  table ends before the first `Pb` that decreases and is constant beyond its
  end points. With all `Pb` at 0 the last points, `Vbf4` and `Vbt4`, apply at
  every power.
- The rule $\text{sqrtramp}$ is defined in [Appendix A](#appendix-a-sqrtramp).

## Block Diagram

![VHVDC2 VSC DC line block diagram](../../../../../docs/Figures/PhasorDynamics/VHVDC2/diagram.png)

Figure 1: VHVDC2 VSC DC line model. Figure courtesy of the
[PowerWorld VHVDC2 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/VSC%20DC%20Line%20VHVDC2.htm).

## Model Parameters

Symbol                        | Units       | JSON        | Description                                      | Typical Value | Note
------------------------------|-------------|-------------|--------------------------------------------------|---------------|----------------------------------------------------------------------
$S^\mathrm{base}$             | [MVA]       | `ACMVABase` | AC power base of both converters                 | 1000.0        |
$P_\mathrm{rate}^\mathrm{dc}$ | [MW]        | `DCMWRate`  | DC power rating of the line                      | 1000.0        |
$R_\mathrm{dc}$               | [Ohm]       | `Rdc`       | Resistance of the DC line                        | 3.0           | Power-flow data
$L$                           | [mH]        | `L`         | Inductance of the DC line                        | 0.0           | Below 5 mH, $L = C = 0$
$C$                           | [uF]        | `C`         | Capacitance of the DC line                       | 0.0           | Below 5 uF, $C = 0$
$K_\mathrm{ii}$               | [kA/(kV s)] | `Kii`       | DC voltage control integral gain                 | 0.2           |
$K_\mathrm{pi}$               | [kA/kV]     | `Kpi`       | DC voltage control proportional gain             | 0.01          |
$I_d^{\max}$                  | [kA]        | `Idmax`     | Maximum DC current                               | 2.0           |
$I_d^{\min}$                  | [kA]        | `Idmin`     | Minimum DC current                               | 0.0           |
$K_\mathrm{iu}$               | [kV/(kA s)] | `Kiu`       | DC current control integral gain                 | 400.0         |
$K_\mathrm{pu}$               | [kV/kA]     | `Kpu`       | DC current control proportional gain             | 15.0          |
$U_d^{\max}$                  | [kV]        | `Udmax`     | Maximum DC voltage of the inverter               | 800.0         |
$U_d^{\min}$                  | [kV]        | `Udmin`     | Minimum DC voltage of the inverter               | 100.0         |
$R_P^{\max}$                  | [p.u./s]    | `dPmax`     | Maximum ramp rate of the power reference         | 0.0           | Zero with `dPmin` disables both limits; DC base
$R_P^{\min}$                  | [p.u./s]    | `dPmin`     | Minimum ramp rate of the power reference         | 0.0           | DC base
$P^{\min}$                    | [p.u.]      | `Pmin`      | Minimum power reference                          | 0.0           | DC base
$s_\mathrm{VP}$               | [boolean]   | `VPFlag`    | Voltage-dependent power limit flag               | `true`        | 0 leaves $P^{\max}$ as the limit
$P^{\max}$                    | [p.u.]      | `Pmax`      | Maximum power reference                          | 1.1           | DC base
$P_{c1}$                      | [p.u.]      | `P1`        | Power 1 of the power limit curve                 | 0.2           | DC base
$P_{c2}$                      | [p.u.]      | `P2`        | Power 2 of the power limit curve                 | 0.5           | DC base
$P_{c3}$                      | [p.u.]      | `P3`        | Power 3 of the power limit curve                 | 0.8           | DC base
$P_{c4}$                      | [p.u.]      | `P4`        | Power 4 of the power limit curve                 | 1.0           | DC base
$V_{c1}$                      | [p.u.]      | `V1`        | Voltage 1 of the power limit curve               | 0.2           |
$V_{c2}$                      | [p.u.]      | `V2`        | Voltage 2 of the power limit curve               | 0.5           |
$V_{c3}$                      | [p.u.]      | `V3`        | Voltage 3 of the power limit curve               | 0.8           |
$V_{c4}$                      | [p.u.]      | `V4`        | Voltage 4 of the power limit curve               | 0.9           |
$V_{c5}$                      | [p.u.]      | `V5`        | Voltage 5 of the power limit curve               | 1.2           |
$V_{c6}$                      | [p.u.]      | `V6`        | Voltage 6 of the power limit curve               | 1.3           |
$T_q$                         | [s]         | `Tq`        | Reactive power filter time constant              | 0.02          |
$T_r$                         | [s]         | `Tr`        | Voltage filter time constant                     | 0.02          |
$T_p$                         | [s]         | `Tp`        | Active power filter time constant                | 0.02          |
$K_c$                         | [p.u.]      | `Kc`        | Reactive droop gain                              | 0.0           |
$D_1$                         | [p.u.]      | `dbd1`      | Voltage deadband                                 | 0.0           |
$K_\mathrm{pv}$               | [p.u.]      | `Kpv`       | Voltage control proportional gain                | 0.0           |
$K_\mathrm{iv}$               | [p.u./s]    | `Kiv`       | Voltage control integral gain                    | 5.0           |
$n_\mathrm{ref}$              | [integer]   | `RefFlag`   | Reactive control mode                            | 0             | 1 voltage; 2 constant power factor; otherwise constant reactive power
$D_2$                         | [p.u.]      | `dbd2`      | Reactive power deadband                          | 0.0           |
$K_\mathrm{pq}$               | [p.u.]      | `Kpq`       | Reactive power control proportional gain         | 0.1           |
$K_\mathrm{iq}$               | [p.u./s]    | `Kiq`       | Reactive power control integral gain             | 10.0          |
$R_Q^{\max}$                  | [p.u./s]    | `dQmax`     | Maximum ramp rate of the reactive control        | 0.0           | Zero with `dQmin` disables both limits
$R_Q^{\min}$                  | [p.u./s]    | `dQmin`     | Minimum ramp rate of the reactive control        | 0.0           |
$s_D$                         | [boolean]   | `DFlag`     | Capability curve flag                            | `true`        | 0 leaves the circle $I^{\max}$ as the limit
$I^{\max}$                    | [p.u.]      | `Imax`      | Maximum converter current                        | 1.2           |
$I_{p1}^{\max}$               | [p.u.]      | `Ipmax1`    | Active current 1 of the upper capability curve   | 1.0           |
$I_{p2}^{\max}$               | [p.u.]      | `Ipmax2`    | Active current 2 of the upper capability curve   | 0.6           |
$I_{p3}^{\max}$               | [p.u.]      | `Ipmax3`    | Active current 3 of the upper capability curve   | 0.3           |
$I_{q2}^{\max}$               | [p.u.]      | `Iqmax2`    | Reactive current 2 of the upper capability curve | 0.6           |
$I_{q3}^{\max}$               | [p.u.]      | `Iqmax3`    | Reactive current 3 of the upper capability curve | 0.6           |
$I_{p1}^{\min}$               | [p.u.]      | `Ipmin1`    | Active current 1 of the lower capability curve   | 1.0           |
$I_{p2}^{\min}$               | [p.u.]      | `Ipmin2`    | Active current 2 of the lower capability curve   | 0.6           |
$I_{p3}^{\min}$               | [p.u.]      | `Ipmin3`    | Active current 3 of the lower capability curve   | 0.3           |
$I_{q2}^{\min}$               | [p.u.]      | `Iqmin2`    | Reactive current 2 of the lower capability curve | -0.6          |
$I_{q3}^{\min}$               | [p.u.]      | `Iqmin3`    | Reactive current 3 of the lower capability curve | -0.6          |
$P_{b1}$                      | [p.u.]      | `Pb1`       | Power 1 of the blocking voltage tables           | 0.0           | DC base
$P_{b2}$                      | [p.u.]      | `Pb2`       | Power 2 of the blocking voltage tables           | 0.0           | DC base
$P_{b3}$                      | [p.u.]      | `Pb3`       | Power 3 of the blocking voltage tables           | 0.0           | DC base
$P_{b4}$                      | [p.u.]      | `Pb4`       | Power 4 of the blocking voltage tables           | 0.0           | DC base
$V_{bf1}$                     | [p.u.]      | `Vbf1`      | Blocking voltage 1 of the From converter         | 0.0           |
$V_{bf2}$                     | [p.u.]      | `Vbf2`      | Blocking voltage 2 of the From converter         | 0.0           |
$V_{bf3}$                     | [p.u.]      | `Vbf3`      | Blocking voltage 3 of the From converter         | 0.0           |
$V_{bf4}$                     | [p.u.]      | `Vbf4`      | Blocking voltage 4 of the From converter         | 0.0           |
$V_{bt1}$                     | [p.u.]      | `Vbt1`      | Blocking voltage 1 of the To converter           | 0.0           |
$V_{bt2}$                     | [p.u.]      | `Vbt2`      | Blocking voltage 2 of the To converter           | 0.0           |
$V_{bt3}$                     | [p.u.]      | `Vbt3`      | Blocking voltage 3 of the To converter           | 0.0           |
$V_{bt4}$                     | [p.u.]      | `Vbt4`      | Blocking voltage 4 of the To converter           | 0.0           |
$V_\mathrm{unblk}$            | [p.u.]      | `Vunblk`    | Voltage above which a converter restarts         | 0.0           | Not above an enabled blocking voltage
$T_\mathrm{pll}$              | [s]         | `plldelay`  | Restart delay                                    | 0.0           | Must be 0

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_q, T_r, T_p\} \\
  S^\mathrm{base} &> 0 \\
  R_\mathrm{dc}, L, C, K_\mathrm{ii}, K_\mathrm{pi}, K_\mathrm{iu}, K_\mathrm{pu}, R_P^{\max}, P_{c1}, P_{c2}, P_{c3}, P_{c4}, K_c, D_1, K_\mathrm{pv}, K_\mathrm{iv}, D_2, K_\mathrm{pq}, K_\mathrm{iq}, R_Q^{\max}, I_{p1}^{\max}, I_{p2}^{\max}, I_{p3}^{\max}, I_{p1}^{\min}, I_{p2}^{\min}, I_{p3}^{\min}, P_{b1}, P_{b2}, P_{b3}, P_{b4}, V_{bf1}, V_{bf2}, V_{bf3}, V_{bf4}, V_{bt1}, V_{bt2}, V_{bt3}, V_{bt4}, V_\mathrm{unblk}, T_\mathrm{pll} &\ge 0 \\
  s_\mathrm{VP}, s_D &\in \{0, 1\} \\
  P_\mathrm{rate}^\mathrm{dc} &> 0 \\
  U_\mathrm{dc0}, I_\mathrm{dc0} &> 0 \\
  I_d^{\min} &< I_d^{\max} \\
  0 &< U_d^{\min} < U_d^{\max} \\
  R_P^{\min} &< 0 < R_P^{\max} \quad \text{or} \quad R_P^{\min} = R_P^{\max} = 0 \\
  R_Q^{\min} &< 0 < R_Q^{\max} \quad \text{or} \quad R_Q^{\min} = R_Q^{\max} = 0 \\
  P^{\min} &< P^{\max} \\
  0 &< V_{c1} < V_{c2} < V_{c3} < V_{c4} \le V_{c5} < V_{c6} \\
  I_{p3}^{\max} &< I_{p2}^{\max} < I_{p1}^{\max} \le I^{\max} \\
  I_{p3}^{\min} &< I_{p2}^{\min} < I_{p1}^{\min} \le I^{\max} \\
  I_{q2}^{\max}, I_{q3}^{\max} &\ge 0 \\
  I_{q2}^{\min}, I_{q3}^{\min} &\le 0 \\
  T_\mathrm{pll} &= 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  I_\mathrm{base}^\mathrm{dc} &= \dfrac{P_\mathrm{rate}^\mathrm{dc}}{U_\mathrm{dc0}} \\
  s_L &= \begin{cases} 1 & L \ge 5 \\
  0 & \text{otherwise} \end{cases} \\
  s_C &= \begin{cases} 1 & L \ge 5 \text{ and } C \ge 5 \\
  0 & \text{otherwise} \end{cases} \\
  R &= R_\mathrm{dc}\dfrac{I_\mathrm{base}^\mathrm{dc}}{U_\mathrm{dc0}} \\
  \omega_L &= s_L\dfrac{10^3 U_\mathrm{dc0}}{L I_\mathrm{base}^\mathrm{dc}} \\
  \omega_C &= s_C\dfrac{10^6 I_\mathrm{base}^\mathrm{dc}}{C U_\mathrm{dc0}} \\
  k_\mathrm{ii}, k_\mathrm{pi} &= \dfrac{U_\mathrm{dc0}}{I_\mathrm{base}^\mathrm{dc}}(K_\mathrm{ii}, K_\mathrm{pi}) \\
  k_\mathrm{iu}, k_\mathrm{pu} &= \dfrac{I_\mathrm{base}^\mathrm{dc}}{U_\mathrm{dc0}}(K_\mathrm{iu}, K_\mathrm{pu}) \\
  i^{\min}, i^{\max} &= \dfrac{1}{I_\mathrm{base}^\mathrm{dc}}(I_d^{\min}, I_d^{\max}) \\
  u^{\min}, u^{\max} &= \dfrac{1}{U_\mathrm{dc0}}(U_d^{\min}, U_d^{\max}) \\
  a &= s_L k_\mathrm{pu} + (1 - s_L)R \\
  a_\mathrm{div} &= \max(a, 10^{-3}) \\
  k_\mathrm{dc} &= \dfrac{P_\mathrm{rate}^\mathrm{dc}}{S^\mathrm{base}} \\
  T_V &= 10^{-3} \\
  T_\mathrm{rate} &= 0.01 \\
  s_{RP} &= \begin{cases} 0 & R_P^{\max} = R_P^{\min} = 0 \\
  1 & \text{otherwise} \end{cases} \\
  s_{RQ} &= \begin{cases} 0 & R_Q^{\max} = R_Q^{\min} = 0 \\
  1 & \text{otherwise} \end{cases} \\
  r_{Q0} &= s_{RQ}\,\text{clamp}(0;\, R_Q^{\min}, R_Q^{\max}) \\
  i_{q1}^{\max} &= \sqrt{(I^{\max})^2 - (I_{p1}^{\max})^2} \\
  i_{q2}^{\max} &= \min\left(I_{q2}^{\max}, \sqrt{(I^{\max})^2 - (I_{p2}^{\max})^2}\right) \\
  i_{q3}^{\max} &= \min\left(I_{q3}^{\max}, \sqrt{(I^{\max})^2 - (I_{p3}^{\max})^2}\right) \\
  i_{q1}^{\min} &= -\sqrt{(I^{\max})^2 - (I_{p1}^{\min})^2} \\
  i_{q2}^{\min} &= \max\left(I_{q2}^{\min}, -\sqrt{(I^{\max})^2 - (I_{p2}^{\min})^2}\right) \\
  i_{q3}^{\min} &= \max\left(I_{q3}^{\min}, -\sqrt{(I^{\max})^2 - (I_{p3}^{\min})^2}\right) \\
  \kappa_{qk}^{\max} &= \dfrac{i_{qk}^{\max} - i_{q,k+1}^{\max}}{I_{pk}^{\max} - I_{p,k+1}^{\max}}, \quad k = 1, 2 \\
  \kappa_{qk}^{\min} &= \dfrac{i_{qk}^{\min} - i_{q,k+1}^{\min}}{I_{pk}^{\min} - I_{p,k+1}^{\min}}, \quad k = 1, 2 \\
  \kappa_1 &= \dfrac{P_{c1}}{V_{c1}}, \quad \kappa_5 = \dfrac{P_{c4}}{V_{c6} - V_{c5}} \\
  \kappa_k &= \dfrac{P_{ck} - P_{c,k-1}}{V_{ck} - V_{c,k-1}}, \quad k = 2, 3, 4 \\
  s_V &= \begin{cases} 1 & n_\mathrm{ref} = 1 \\
  0 & \text{otherwise} \end{cases} \\
  k_{XP}, k_{XI} &= s_V K_\mathrm{pv} + 1 - s_V,\ s_V K_\mathrm{iv} \\
  V_\mathrm{blkf} &= \text{table } (P_{bk}, V_{bfk}) \text{ at } i_0 \\
  s_{B1} &= \begin{cases} 1 & V_\mathrm{blkf} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  V_\mathrm{blkt} &= \text{table } (P_{bk}, V_{btk}) \text{ at } i_0 \\
  s_{B2} &= \begin{cases} 1 & V_\mathrm{blkt} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  s_{F1} &= \begin{cases} 1 & n_\mathrm{ref} = 2,\ |P_{1}|S^\mathrm{base} \ge 0.001 \text{ and } |Q_{1}| \le 10|P_{1}| \text{ initially} \\
  0 & \text{otherwise} \end{cases} \\
  s_{F2} &= \begin{cases} 1 & n_\mathrm{ref} = 2,\ |P_{2}|S^\mathrm{base} \ge 0.001 \text{ and } |Q_{2}| \le 10|P_{2}| \text{ initially} \\
  0 & \text{otherwise} \end{cases} \\
  k_{Q1} &= (1 - s_V - s_{F1})k_\mathrm{base} \\
  k_{Q2} &= (1 - s_V - s_{F2})k_\mathrm{base} \\
  s_R &= \begin{cases} 1 & P_1 < 0 \text{ initially} \\
  0 & \text{otherwise} \end{cases} \\
  \eta_R &= \dfrac{k_\mathrm{dc} i_0}{-P_R} \\
  \eta_I &= \dfrac{P_I}{k_\mathrm{dc} (1 - R i_0)i_0}
\end{aligned}
```

## Model Ports

Name     | Port  | Init  | Description
---------|-------|-------|---------------------------------------
`bus1`   | Bus   | Known | Bus-1 terminal voltage; required
`bus2`   | Bus   | Known | Bus-2 terminal voltage; required
`pref`   | Input | Known | Active power reference of the inverter
`udcref` | Input | Known | DC voltage reference of the rectifier
`vqref1` | Input | Known | Reactive control reference of bus 1
`vqref2` | Input | Known | Reactive control reference of bus 2

## Model Variables

### Internal Variables

#### Differential

Symbol             | Units  | Description                                                    | Note
-------------------|--------|----------------------------------------------------------------|---------------------------------------------------------------
$u_C$              | [p.u.] | Voltage of the DC capacitance                                  | State 1 in Fig. 1; constant with $s_C = 0$
$i_L$              | [p.u.] | Current of the DC inductance                                   | State 2 in Fig. 1; constant with $s_L = 0$
$x_U$              | [p.u.] | DC voltage control integrator                                  | State 3 in Fig. 1; constant with $s_C = 0$
$x_I$              | [p.u.] | DC current control integrator                                  | State 4 in Fig. 1; constant with $s_L = 0$
$V_{M1}$           | [p.u.] | Filtered voltage of bus 1                                      | State 5 in Fig. 1
$V_{M2}$           | [p.u.] | Filtered voltage of bus 2                                      | State 6 in Fig. 1
$x_{V1}$           | [p.u.] | Voltage control integrator, bus 1                              | State 7 in Fig. 1; component base
$x_{V2}$           | [p.u.] | Voltage control integrator, bus 2                              | State 8 in Fig. 1; component base
$P_{M1}$           | [p.u.] | Filtered active power into bus 1                               | State 9 in Fig. 1; component base
$P_{M2}$           | [p.u.] | Filtered active power into bus 2                               | State 10 in Fig. 1; component base
$x_{Q1}$           | [p.u.] | Reactive power control integrator, bus 1                       | State 11 in Fig. 1; component base
$x_{Q2}$           | [p.u.] | Reactive power control integrator, bus 2                       | State 12 in Fig. 1; component base
$Q_{M1}$           | [p.u.] | Filtered reactive power into bus 1                             | State 13 in Fig. 1; component base
$Q_{M2}$           | [p.u.] | Filtered reactive power into bus 2                             | State 14 in Fig. 1; component base
$P_R^\mathrm{ref}$ | [p.u.] | Ramp-limited power reference                                   | State 15 in Fig. 1; constant with $s_{RP} = 0$
$Q_{R1}$           | [p.u.] | Ramp-limited reactive command, bus 1                           | State 16 in Fig. 1; component base; constant with $s_{RQ} = 0$
$Q_{R2}$           | [p.u.] | Ramp-limited reactive command, bus 2                           | State 17 in Fig. 1; component base; constant with $s_{RQ} = 0$
$V_{Tr1}$          | [p.u.] | Real part of the voltage that converts the power of end 1      | Lag of 1 ms
$V_{Tr2}$          | [p.u.] | Real part of the voltage that converts the power of end 2      | Lag of 1 ms
$V_{Ti1}$          | [p.u.] | Imaginary part of the voltage that converts the power of end 1 | Lag of 1 ms
$V_{Ti2}$          | [p.u.] | Imaginary part of the voltage that converts the power of end 2 | Lag of 1 ms

#### Algebraic

Symbol               | Units  | Description                                        | Note
---------------------|--------|----------------------------------------------------|-----------------------------------------------------------------------------------
$P_\mathrm{lim}$     | [p.u.] | Voltage-dependent power limit                      | DC base
$p_\mathrm{ref}$     | [p.u.] | DC power reference                                 | DC base
$b$                  | [p.u.] | Inverter voltage at zero current reference         |
$p_\mathrm{tr}$      | [p.u.] | DC power reference inside the power-transfer limit | DC base
$i_\mathrm{ref}$     | [p.u.] | DC current reference                               | DC base
$u_I$                | [p.u.] | DC voltage of the inverter                         | $U_{dcInv}$ in Fig. 1
$i_I$                | [p.u.] | DC current of the inverter                         | $I_{dcInv}$ in Fig. 1
$u_R$                | [p.u.] | DC voltage of the rectifier                        | $U_{dcRect}$ in Fig. 1
$i_R$                | [p.u.] | DC current of the rectifier                        | $I_{dcRect}$ in Fig. 1
$P_1$                | [p.u.] | Active power into bus 1                            | Component base
$Q_1$                | [p.u.] | Reactive power into bus 1                          | Component base
$I_{p1}$             | [p.u.] | Active current of the capability curve, bus 1      | Component base
$I_{\mathrm{circ}1}$ | [p.u.] | Reactive current left on the current circle, bus 1 | Component base
$u_{X1}$             | [p.u.] | Reactive control input, bus 1                      | Voltage error with $s_V = 1$, otherwise reactive power reference on component base
$e_{Q1}$             | [p.u.] | Reactive power error, bus 1                        | Component base
$Q_1^{\max}$         | [p.u.] | Maximum reactive power into bus 1                  | Component base
$Q_1^{\min}$         | [p.u.] | Minimum reactive power into bus 1                  | Component base
$Q_{\mathrm{sel}1}$  | [p.u.] | Limited reactive power reference, bus 1            | Component base
$Q_{\mathrm{cmd}1}$  | [p.u.] | Reactive power command, bus 1                      | Component base
$P_2$                | [p.u.] | Active power into bus 2                            | Component base
$Q_2$                | [p.u.] | Reactive power into bus 2                          | Component base
$I_{p2}$             | [p.u.] | Active current of the capability curve, bus 2      | Component base
$I_{\mathrm{circ}2}$ | [p.u.] | Reactive current left on the current circle, bus 2 | Component base
$u_{X2}$             | [p.u.] | Reactive control input, bus 2                      | Voltage error with $s_V = 1$, otherwise reactive power reference on component base
$e_{Q2}$             | [p.u.] | Reactive power error, bus 2                        | Component base
$Q_2^{\max}$         | [p.u.] | Maximum reactive power into bus 2                  | Component base
$Q_2^{\min}$         | [p.u.] | Minimum reactive power into bus 2                  | Component base
$Q_{\mathrm{sel}2}$  | [p.u.] | Limited reactive power reference, bus 2            | Component base
$Q_{\mathrm{cmd}2}$  | [p.u.] | Reactive power command, bus 2                      | Component base
$I_{r1}$             | [p.u.] | Real current into bus 1                            | System base
$I_{i1}$             | [p.u.] | Imaginary current into bus 1                       | System base
$I_{r2}$             | [p.u.] | Real current into bus 2                            | System base
$I_{i2}$             | [p.u.] | Imaginary current into bus 2                       | System base

### External Variables

#### Differential

None.

#### Algebraic

Symbol                       | Units  | Description                            | Note
-----------------------------|--------|----------------------------------------|-----------------------------------------------------------------------------------------------------------------------------------------
$V_{r1}$                     | [p.u.] | Voltage of bus 1, real component       | Bus input `bus1`
$V_{i1}$                     | [p.u.] | Voltage of bus 1, imaginary component  | Bus input `bus1`
$V_{r2}$                     | [p.u.] | Voltage of bus 2, real component       | Bus input `bus2`
$V_{i2}$                     | [p.u.] | Voltage of bus 2, imaginary component  | Bus input `bus2`
$P^\mathrm{ref}$             | [p.u.] | Active power reference of the inverter | Signal port `pref`; system base; $P_{acref}$ in Fig. 1
$U_\mathrm{dc}^\mathrm{ref}$ | [kV]   | DC voltage reference of the rectifier  | Signal port `udcref`
$X_1^\mathrm{ref}$           | [p.u.] | Reactive control reference of bus 1    | Signal port `vqref1`; $VQ_{refFrom}$ in Fig. 1; voltage with $s_V = 1$, $Q/P$ with $s_{F1} = 1$, otherwise reactive power on system base
$X_2^\mathrm{ref}$           | [p.u.] | Reactive control reference of bus 2    | Signal port `vqref2`; $VQ_{refTo}$ in Fig. 1; voltage with $s_V = 1$, $Q/P$ with $s_{F2} = 1$, otherwise reactive power on system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`below`](../../../../CommonMath.md#below), [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum), [`ramp`](../../../../CommonMath.md#ramp).

```math
\begin{aligned}
  E_{C1} &= \sqrt{V_{r1}^2 + V_{i1}^2} \\
  E_{C2} &= \sqrt{V_{r2}^2 + V_{i2}^2} \\
  g_1 &= 1 - s_{B1}\,\text{below}(V_{M1};\, V_\mathrm{blkf}) \\
  g_2 &= 1 - s_{B2}\,\text{below}(V_{M2};\, V_\mathrm{blkt}) \\
  g &= g_1 g_2 \\
  P_\mathrm{g}^\mathrm{ref} &= \dfrac{g}{k_\mathrm{dc}}k_\mathrm{base} P^\mathrm{ref} \\
  V_\mathrm{lo} &= \text{min}(V_{M1}, V_{M2}) \\
  P_V &= \kappa_1 V_\mathrm{lo} + \sum_{k=1}^{3}(\kappa_{k+1} - \kappa_k)\,\text{ramp}(V_\mathrm{lo} - V_{ck}) - \kappa_4\,\text{ramp}(V_\mathrm{lo} - V_{c4}) - \kappa_5\left[\text{ramp}(V_\mathrm{lo} - V_{c5}) - \text{ramp}(V_\mathrm{lo} - V_{c6})\right] \\
  u_\mathrm{ref} &= \dfrac{U_\mathrm{dc}^\mathrm{ref}}{U_\mathrm{dc0}} \\
  \Delta &= b^2 - 4a p_\mathrm{tr} \\
  d &= \sqrt{\dfrac{1}{2}\left(\Delta + \sqrt{\Delta^2 + 10^{-12}}\right)} \\
  P_R &= -\dfrac{k_\mathrm{dc} u_R i_R}{\eta_R} \\
  P_I &= k_\mathrm{dc} \eta_I u_I i_I \\
  V_{T1} &= \sqrt[4]{(V_{Tr1}^2 + V_{Ti1}^2)^2 + 10^{-8}} \\
  u_{Q1} &= K_\mathrm{pq}e_{Q1} + x_{Q1} \\
  V_{T2} &= \sqrt[4]{(V_{Tr2}^2 + V_{Ti2}^2)^2 + 10^{-8}} \\
  u_{Q2} &= K_\mathrm{pq}e_{Q2} + x_{Q2}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{u}_C + \omega_C(i_R - i_I) \\
  0 &= -\dot{i}_L + \omega_L(u_R - R i_L - u_I) \\
  0 &= -\dot{x}_U + s_C\,\text{antiwindup}\left(x_U, k_\mathrm{ii}(u_\mathrm{ref} - u_C);\, i^{\min}, i^{\max}\right) \\
  0 &= -\dot{x}_I + s_L\,\text{antiwindup}\left(x_I, k_\mathrm{iu}(i_L - i_\mathrm{ref});\, u^{\min}, u^{\max}\right) \\
  0 &= -\dot{V}_{M1} + \dfrac{1}{T_r}(E_{C1} - V_{M1}) \\
  0 &= -\dot{V}_{M2} + \dfrac{1}{T_r}(E_{C2} - V_{M2}) \\
  0 &= -\dot{x}_{V1} + \text{antiwindup}(x_{V1}, k_{XI}u_{X1};\, Q_1^{\min}, Q_1^{\max}) \\
  0 &= -\dot{x}_{V2} + \text{antiwindup}(x_{V2}, k_{XI}u_{X2};\, Q_2^{\min}, Q_2^{\max}) \\
  0 &= -\dot{P}_{M1} + \dfrac{1}{T_p}(P_1 - P_{M1}) \\
  0 &= -\dot{P}_{M2} + \dfrac{1}{T_p}(P_2 - P_{M2}) \\
  0 &= -\dot{x}_{Q1} + \text{antiwindup}(x_{Q1}, K_\mathrm{iq}e_{Q1};\, Q_1^{\min}, Q_1^{\max}) \\
  0 &= -\dot{x}_{Q2} + \text{antiwindup}(x_{Q2}, K_\mathrm{iq}e_{Q2};\, Q_2^{\min}, Q_2^{\max}) \\
  0 &= -\dot{Q}_{M1} + \dfrac{1}{T_q}(Q_1 - Q_{M1}) \\
  0 &= -\dot{Q}_{M2} + \dfrac{1}{T_q}(Q_2 - Q_{M2}) \\
  0 &= -\dot{P}_R^\mathrm{ref} + s_{RP}\,\text{clamp}\left(\dfrac{1}{T_\mathrm{rate}}(P_\mathrm{g}^\mathrm{ref} - P_R^\mathrm{ref});\, R_P^{\min}, R_P^{\max}\right) \\
  0 &= -\dot{Q}_{R1} + s_{RQ}\left[\text{clamp}\left(\dfrac{1}{T_\mathrm{rate}}(u_{Q1} - Q_{R1});\, R_Q^{\min}, R_Q^{\max}\right) - r_{Q0}\right] \\
  0 &= -\dot{Q}_{R2} + s_{RQ}\left[\text{clamp}\left(\dfrac{1}{T_\mathrm{rate}}(u_{Q2} - Q_{R2});\, R_Q^{\min}, R_Q^{\max}\right) - r_{Q0}\right] \\
  0 &= -\dot{V}_{Tr1} + \dfrac{1}{T_V}(V_{r1} - V_{Tr1}) \\
  0 &= -\dot{V}_{Tr2} + \dfrac{1}{T_V}(V_{r2} - V_{Tr2}) \\
  0 &= -\dot{V}_{Ti1} + \dfrac{1}{T_V}(V_{i1} - V_{Ti1}) \\
  0 &= -\dot{V}_{Ti2} + \dfrac{1}{T_V}(V_{i2} - V_{Ti2})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -P_\mathrm{lim} + s_\mathrm{VP}\,\text{min}\left(P_V, P^{\max}\right) + (1 - s_\mathrm{VP})P^{\max} \\
  0 &= -p_\mathrm{ref} + \dfrac{1}{\eta_I}\text{clamp}(s_{RP}P_R^\mathrm{ref} + (1 - s_{RP})P_\mathrm{g}^\mathrm{ref};\, P^{\min}, P_\mathrm{lim}) \\
  0 &= -b + s_L(k_\mathrm{pu}i_L + x_I) + (1 - s_L)u_\mathrm{ref} \\
  0 &= -p_\mathrm{tr} + \text{min}\left(p_\mathrm{ref}, \dfrac{b^2}{4a_\mathrm{div}}\right) \\
  0 &= -i_\mathrm{ref} + g\,\text{clamp}\left(\dfrac{2p_\mathrm{tr}}{b + d};\, i^{\min}, i^{\max}\right) \\
  0 &= -u_I + s_L\,\text{clamp}\left(k_\mathrm{pu}(i_L - i_\mathrm{ref}) + x_I;\, u^{\min}, u^{\max}\right) + (1 - s_L)(u_\mathrm{ref} - R i_\mathrm{ref}) \\
  0 &= -i_I + s_L i_L + (1 - s_L)i_\mathrm{ref} \\
  0 &= -u_R + s_C u_C + (1 - s_C)u_\mathrm{ref} \\
  0 &= -i_R + s_C\,\text{clamp}\left(k_\mathrm{pi}(u_\mathrm{ref} - u_C) + x_U;\, i^{\min}, i^{\max}\right) + (1 - s_C)i_I \\
  0 &= -P_1 + g\left[s_R P_R + (1 - s_R)P_I\right] \\
  0 &= -Q_1 + g_1 Q_{\mathrm{cmd}1} \\
  0 &= -I_{p1} + \dfrac{\sqrt{P_{M1}^2 + 10^{-12}}}{V_{T1}} \\
  0 &= -I_{\mathrm{circ}1} + \text{sqrtramp}\left((I^{\max} - I_{p1})(I^{\max} + I_{p1})\right) \\
  0 &= -u_{X1} + s_V\,\text{deadband2}(X_1^\mathrm{ref} - V_{M1} - K_c Q_{M1};\, -D_1, D_1) + (s_{F1}P_{M1} + k_{Q1})X_1^\mathrm{ref} \\
  0 &= -e_{Q1} + \text{deadband2}(Q_{\mathrm{sel}1} - Q_{M1};\, -D_2, D_2) \\
  0 &= -Q_1^{\max} + V_{T1}\,\text{min}\left(s_D\left[i_{q3}^{\max} + \kappa_{q2}^{\max}\,\text{ramp}(I_{p1} - I_{p3}^{\max}) + (\kappa_{q1}^{\max} - \kappa_{q2}^{\max})\,\text{ramp}(I_{p1} - I_{p2}^{\max}) - \kappa_{q1}^{\max}\,\text{ramp}(I_{p1} - I_{p1}^{\max})\right] + (1 - s_D)I^{\max}, I_{\mathrm{circ}1}\right) \\
  0 &= -Q_1^{\min} + V_{T1}\,\text{max}\left(s_D\left[i_{q3}^{\min} + \kappa_{q2}^{\min}\,\text{ramp}(I_{p1} - I_{p3}^{\min}) + (\kappa_{q1}^{\min} - \kappa_{q2}^{\min})\,\text{ramp}(I_{p1} - I_{p2}^{\min}) - \kappa_{q1}^{\min}\,\text{ramp}(I_{p1} - I_{p1}^{\min})\right] - (1 - s_D)I^{\max}, -I_{\mathrm{circ}1}\right) \\
  0 &= -Q_{\mathrm{sel}1} + \text{clamp}\left(k_{XP}u_{X1} + x_{V1};\, Q_1^{\min}, Q_1^{\max}\right) \\
  0 &= -Q_{\mathrm{cmd}1} + \text{clamp}\left(s_{RQ}Q_{R1} + (1 - s_{RQ})u_{Q1};\, Q_1^{\min}, Q_1^{\max}\right) \\
  0 &= -P_2 + g\left[(1 - s_R)P_R + s_R P_I\right] \\
  0 &= -Q_2 + g_2 Q_{\mathrm{cmd}2} \\
  0 &= -I_{p2} + \dfrac{\sqrt{P_{M2}^2 + 10^{-12}}}{V_{T2}} \\
  0 &= -I_{\mathrm{circ}2} + \text{sqrtramp}\left((I^{\max} - I_{p2})(I^{\max} + I_{p2})\right) \\
  0 &= -u_{X2} + s_V\,\text{deadband2}(X_2^\mathrm{ref} - V_{M2} - K_c Q_{M2};\, -D_1, D_1) + (s_{F2}P_{M2} + k_{Q2})X_2^\mathrm{ref} \\
  0 &= -e_{Q2} + \text{deadband2}(Q_{\mathrm{sel}2} - Q_{M2};\, -D_2, D_2) \\
  0 &= -Q_2^{\max} + V_{T2}\,\text{min}\left(s_D\left[i_{q3}^{\max} + \kappa_{q2}^{\max}\,\text{ramp}(I_{p2} - I_{p3}^{\max}) + (\kappa_{q1}^{\max} - \kappa_{q2}^{\max})\,\text{ramp}(I_{p2} - I_{p2}^{\max}) - \kappa_{q1}^{\max}\,\text{ramp}(I_{p2} - I_{p1}^{\max})\right] + (1 - s_D)I^{\max}, I_{\mathrm{circ}2}\right) \\
  0 &= -Q_2^{\min} + V_{T2}\,\text{max}\left(s_D\left[i_{q3}^{\min} + \kappa_{q2}^{\min}\,\text{ramp}(I_{p2} - I_{p3}^{\min}) + (\kappa_{q1}^{\min} - \kappa_{q2}^{\min})\,\text{ramp}(I_{p2} - I_{p2}^{\min}) - \kappa_{q1}^{\min}\,\text{ramp}(I_{p2} - I_{p1}^{\min})\right] - (1 - s_D)I^{\max}, -I_{\mathrm{circ}2}\right) \\
  0 &= -Q_{\mathrm{sel}2} + \text{clamp}\left(k_{XP}u_{X2} + x_{V2};\, Q_2^{\min}, Q_2^{\max}\right) \\
  0 &= -Q_{\mathrm{cmd}2} + \text{clamp}\left(s_{RQ}Q_{R2} + (1 - s_{RQ})u_{Q2};\, Q_2^{\min}, Q_2^{\max}\right) \\
  0 &= -k_\mathrm{base} I_{r1} + \dfrac{P_1 V_{Tr1} + Q_1 V_{Ti1}}{V_{T1}^2} \\
  0 &= -k_\mathrm{base} I_{i1} + \dfrac{P_1 V_{Ti1} - Q_1 V_{Tr1}}{V_{T1}^2} \\
  0 &= -k_\mathrm{base} I_{r2} + \dfrac{P_2 V_{Tr2} + Q_2 V_{Ti2}}{V_{T2}^2} \\
  0 &= -k_\mathrm{base} I_{i2} + \dfrac{P_2 V_{Ti2} - Q_2 V_{Tr2}}{V_{T2}^2}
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
$U_\mathrm{dc0}$             | [kV]   | `udc`        | Initial DC voltage of the rectifier                 |
$I_\mathrm{dc0}$             | [kA]   | `idc`        | Initial current of the DC line                      |
$P^\mathrm{ref}$             | [p.u.] | `pref`       | Active power reference of the inverter              | 0.0
$U_\mathrm{dc}^\mathrm{ref}$ | [kV]   | `udcref`     | DC voltage reference of the rectifier               | 0.0
$X_1^\mathrm{ref}$           | [p.u.] | `vqref1`     | Reactive control reference of bus 1                 | 0.0
$X_2^\mathrm{ref}$           | [p.u.] | `vqref2`     | Reactive control reference of bus 2                 | 0.0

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
  i_0 &\leftarrow \dfrac{I_\mathrm{dc0}}{I_\mathrm{base}^\mathrm{dc}} \\
  u_I &\leftarrow 1 - R i_0 \\
  u_C &\leftarrow 1 \\
  u_\mathrm{ref} &\leftarrow \dfrac{U_\mathrm{dc}^\mathrm{ref}}{U_\mathrm{dc0}} \\
  u_R &\leftarrow s_C u_C + (1 - s_C)u_\mathrm{ref} \\
  i_L &\leftarrow i_0 \\
  V_{M1} &\leftarrow E_{C1} \\
  V_{M2} &\leftarrow E_{C2} \\
  V_{Tr1} &\leftarrow V_{r1} \\
  V_{Tr2} &\leftarrow V_{r2} \\
  V_{Ti1} &\leftarrow V_{i1} \\
  V_{Ti2} &\leftarrow V_{i2} \\
  x_U &\leftarrow i_0 \\
  x_I &\leftarrow u_I \\
  b &\leftarrow s_L(k_\mathrm{pu}i_L + x_I) + (1 - s_L)u_\mathrm{ref} \\
  V_\mathrm{lo} &\leftarrow \text{min}(V_{M1}, V_{M2}) \\
  P_\mathrm{lim} &\leftarrow s_\mathrm{VP}\,\text{min}\left(P_V, P^{\max}\right) + (1 - s_\mathrm{VP})P^{\max} \\
  g_1 &\leftarrow 1 - s_{B1}\,\text{below}(V_{M1};\, V_\mathrm{blkf}) \\
  g_2 &\leftarrow 1 - s_{B2}\,\text{below}(V_{M2};\, V_\mathrm{blkt}) \\
  g &\leftarrow g_1 g_2 \\
  P_\mathrm{g}^\mathrm{ref} &\leftarrow \dfrac{g}{k_\mathrm{dc}}k_\mathrm{base} P^\mathrm{ref} \\
  P_R^\mathrm{ref} &\leftarrow P_\mathrm{ac}^\mathrm{ref} \\
  V_{T1} &\leftarrow \sqrt[4]{(V_{Tr1}^2 + V_{Ti1}^2)^2 + 10^{-8}} \\
  P_1 &\leftarrow \dfrac{V_{T1}^2}{E_{C1}^2}k_\mathrm{base}(V_{r1}I_{r1} + V_{i1}I_{i1}) \\
  P_{M1} &\leftarrow P_1 \\
  I_{p1} &\leftarrow \dfrac{\sqrt{P_{M1}^2 + 10^{-12}}}{V_{T1}} \\
  I_{\mathrm{circ}1} &\leftarrow \text{sqrtramp}\left((I^{\max} - I_{p1})(I^{\max} + I_{p1})\right) \\
  Q_1^{\max} &\leftarrow V_{T1}\,\text{min}\left(s_D\left[i_{q3}^{\max} + \kappa_{q2}^{\max}\,\text{ramp}(I_{p1} - I_{p3}^{\max}) + (\kappa_{q1}^{\max} - \kappa_{q2}^{\max})\,\text{ramp}(I_{p1} - I_{p2}^{\max}) - \kappa_{q1}^{\max}\,\text{ramp}(I_{p1} - I_{p1}^{\max})\right] + (1 - s_D)I^{\max}, I_{\mathrm{circ}1}\right) \\
  Q_1^{\min} &\leftarrow V_{T1}\,\text{max}\left(s_D\left[i_{q3}^{\min} + \kappa_{q2}^{\min}\,\text{ramp}(I_{p1} - I_{p3}^{\min}) + (\kappa_{q1}^{\min} - \kappa_{q2}^{\min})\,\text{ramp}(I_{p1} - I_{p2}^{\min}) - \kappa_{q1}^{\min}\,\text{ramp}(I_{p1} - I_{p1}^{\min})\right] - (1 - s_D)I^{\max}, -I_{\mathrm{circ}1}\right) \\
  Q_1 &\leftarrow \dfrac{V_{T1}^2}{E_{C1}^2}k_\mathrm{base}(V_{i1}I_{r1} - V_{r1}I_{i1}) \\
  Q_{M1} &\leftarrow Q_1 \\
  u_{X1} &\leftarrow s_V\,\text{deadband2}(X_1^\mathrm{ref} - V_{M1} - K_c Q_{M1};\, -D_1, D_1) + (s_{F1}P_{M1} + k_{Q1})X_1^\mathrm{ref} \\
  x_{V1} &\leftarrow s_V Q_1 \\
  Q_{\mathrm{sel}1} &\leftarrow \text{clamp}\left(k_{XP}u_{X1} + x_{V1};\, Q_1^{\min}, Q_1^{\max}\right) \\
  e_{Q1} &\leftarrow \text{deadband2}(Q_{\mathrm{sel}1} - Q_{M1};\, -D_2, D_2) \\
  x_{Q1} &\leftarrow \dfrac{Q_1}{g_1} \\
  u_{Q1} &\leftarrow K_\mathrm{pq}e_{Q1} + x_{Q1} \\
  Q_{R1} &\leftarrow u_{Q1} \\
  Q_{\mathrm{cmd}1} &\leftarrow \text{clamp}\left(s_{RQ}Q_{R1} + (1 - s_{RQ})u_{Q1};\, Q_1^{\min}, Q_1^{\max}\right) \\
  V_{T2} &\leftarrow \sqrt[4]{(V_{Tr2}^2 + V_{Ti2}^2)^2 + 10^{-8}} \\
  P_2 &\leftarrow \dfrac{V_{T2}^2}{E_{C2}^2}k_\mathrm{base}(V_{r2}I_{r2} + V_{i2}I_{i2}) \\
  \eta_I &\leftarrow \dfrac{\max(P_1, P_2)}{k_\mathrm{dc} u_I i_0} \\
  p_\mathrm{ref} &\leftarrow \dfrac{1}{\eta_I}\text{clamp}(s_{RP}P_R^\mathrm{ref} + (1 - s_{RP})P_\mathrm{g}^\mathrm{ref};\, P^{\min}, P_\mathrm{lim}) \\
  p_\mathrm{tr} &\leftarrow \text{min}\left(p_\mathrm{ref}, \dfrac{b^2}{4a_\mathrm{div}}\right) \\
  \Delta &\leftarrow b^2 - 4a p_\mathrm{tr} \\
  d &\leftarrow \sqrt{\dfrac{1}{2}\left(\Delta + \sqrt{\Delta^2 + 10^{-12}}\right)} \\
  i_\mathrm{ref} &\leftarrow g\,\text{clamp}\left(\dfrac{2p_\mathrm{tr}}{b + d};\, i^{\min}, i^{\max}\right) \\
  i_I &\leftarrow s_L i_L + (1 - s_L)i_\mathrm{ref} \\
  i_R &\leftarrow s_C\,\text{clamp}\left(k_\mathrm{pi}(u_\mathrm{ref} - u_C) + x_U;\, i^{\min}, i^{\max}\right) + (1 - s_C)i_I \\
  P_{M2} &\leftarrow P_2 \\
  I_{p2} &\leftarrow \dfrac{\sqrt{P_{M2}^2 + 10^{-12}}}{V_{T2}} \\
  I_{\mathrm{circ}2} &\leftarrow \text{sqrtramp}\left((I^{\max} - I_{p2})(I^{\max} + I_{p2})\right) \\
  Q_2^{\max} &\leftarrow V_{T2}\,\text{min}\left(s_D\left[i_{q3}^{\max} + \kappa_{q2}^{\max}\,\text{ramp}(I_{p2} - I_{p3}^{\max}) + (\kappa_{q1}^{\max} - \kappa_{q2}^{\max})\,\text{ramp}(I_{p2} - I_{p2}^{\max}) - \kappa_{q1}^{\max}\,\text{ramp}(I_{p2} - I_{p1}^{\max})\right] + (1 - s_D)I^{\max}, I_{\mathrm{circ}2}\right) \\
  Q_2^{\min} &\leftarrow V_{T2}\,\text{max}\left(s_D\left[i_{q3}^{\min} + \kappa_{q2}^{\min}\,\text{ramp}(I_{p2} - I_{p3}^{\min}) + (\kappa_{q1}^{\min} - \kappa_{q2}^{\min})\,\text{ramp}(I_{p2} - I_{p2}^{\min}) - \kappa_{q1}^{\min}\,\text{ramp}(I_{p2} - I_{p1}^{\min})\right] - (1 - s_D)I^{\max}, -I_{\mathrm{circ}2}\right) \\
  \eta_R &\leftarrow -\dfrac{k_\mathrm{dc} i_0}{\min(P_1, P_2)} \\
  Q_2 &\leftarrow \dfrac{V_{T2}^2}{E_{C2}^2}k_\mathrm{base}(V_{i2}I_{r2} - V_{r2}I_{i2}) \\
  Q_{M2} &\leftarrow Q_2 \\
  u_{X2} &\leftarrow s_V\,\text{deadband2}(X_2^\mathrm{ref} - V_{M2} - K_c Q_{M2};\, -D_1, D_1) + (s_{F2}P_{M2} + k_{Q2})X_2^\mathrm{ref} \\
  x_{V2} &\leftarrow s_V Q_2 \\
  Q_{\mathrm{sel}2} &\leftarrow \text{clamp}\left(k_{XP}u_{X2} + x_{V2};\, Q_2^{\min}, Q_2^{\max}\right) \\
  e_{Q2} &\leftarrow \text{deadband2}(Q_{\mathrm{sel}2} - Q_{M2};\, -D_2, D_2) \\
  x_{Q2} &\leftarrow \dfrac{Q_2}{g_2} \\
  u_{Q2} &\leftarrow K_\mathrm{pq}e_{Q2} + x_{Q2} \\
  Q_{R2} &\leftarrow u_{Q2} \\
  Q_{\mathrm{cmd}2} &\leftarrow \text{clamp}\left(s_{RQ}Q_{R2} + (1 - s_{RQ})u_{Q2};\, Q_2^{\min}, Q_2^{\max}\right)
\end{aligned}
```

## Monitors

Monitor   | Units  | Description                 | Note
----------|--------|-----------------------------|------------
`p1`      | [p.u.] | Active power into bus 1     | System base
`q1`      | [p.u.] | Reactive power into bus 1   | System base
`p2`      | [p.u.] | Active power into bus 2     | System base
`q2`      | [p.u.] | Reactive power into bus 2   | System base
`udcrect` | [kV]   | DC voltage of the rectifier |
`udcinv`  | [kV]   | DC voltage of the inverter  |
`idcrect` | [kA]   | DC current of the rectifier |
`idcinv`  | [kA]   | DC current of the inverter  |

## Appendix A: `sqrtramp`

The reactive current left on the current circle uses a smooth
$\sqrt{\max(x, 0)}$ with the CommonMath
[smoothing scale](../../../../CommonMath.md#primitives) $\mu$:

```math
\begin{aligned}
  h(x) &= \dfrac{1}{2}\left(x + \sqrt{x^2 + 10^{-12}}\right) \\
  \text{sqrtramp}(x) &= \dfrac{h(x)}{\sqrt{h(x) + \mu^{-2}}}
\end{aligned}
```
