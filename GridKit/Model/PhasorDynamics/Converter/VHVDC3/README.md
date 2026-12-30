# VHVDC3

VHVDC3 is the WECC generic model of a DC line between two voltage-source
converters with a voltage source behind a filter at each bus. One converter
controls the active power or forms its grid, the other controls the DC voltage.

## Notes

- Converter 1 controls the active power, or forms the voltage and frequency of
  its grid with `GFMflag` = 1. Converter 2 follows its grid and controls the DC
  voltage. Either one can be the rectifier.
- `pref` is positive into bus 1. The power limit curve lowers `Pmax` only.
- With `GFMflag` = 1 `vqref1` and `qref1` are the voltage and reactive power
  references of converter 1, and `freq1` acts on the secondary frequency
  control. `RefFlag` and `vaux1` then have no effect on converter 1.
- The specification has no names for `GFMflag`, `Vdcrated` and `ECHmax`.
- DC voltages are in per unit of `Vdcrated` and DC currents in per unit of
  $I_\mathrm{base}^\mathrm{dc}$. The monitors give kV and kA.
- The active power limiter lowers the frequency above `Pmax` and raises it below
  `Pmin`. A DC voltage above its reference raises the active current into bus 2.
  The signs in Fig. 1 are the opposite.
- When the chopper energy reaches `ECHmax`, both converters block permanently.
- The rule [`sqrtramp`](../VHVDC1/README.md#appendix-a-sqrtramp) is defined in
  the VHVDC1 README and
  [`droop`](../../Controller/REPCA/README.md#appendix-a-droop) in the REPCA
  README.

## Block Diagram

![VHVDC3 VSC DC line block diagram](../../../../../docs/Figures/PhasorDynamics/VHVDC3/diagram.png)

Figure 1: VHVDC3 VSC DC line model. Figure courtesy of the
[WECC VHVDC3 model specification](https://www.wecc.org/sites/default/files/documents/progress_report/2025/Memo_Spec_VHVDC3_Rev2.pdf).

## Model Parameters

Symbol                 | Units     | JSON       | Description                                              | Typical Value | Note
-----------------------|-----------|------------|----------------------------------------------------------|---------------|--------------------------------------------------------------
$S^\mathrm{base}$      | [MW]      | `MWRate`   | Power rating of the line                                 | 1000.0        |
$s_G$                  | [boolean] | `GFMflag`  | Control mode of converter 1                              | `false`       | 0 grid following; 1 grid forming
$U_\mathrm{rated}$     | [kV]      | `Vdcrated` | Rated DC voltage                                         | 525.0         |
$R_\mathrm{dc}$        | [Ohm]     | `Rdc`      | Resistance of the DC line                                | 3.0           |
$L_\mathrm{dc}$        | [mH]      | `Ldc`      | Inductance of the DC line                                | 129.3         |
$C_\mathrm{dc}$        | [uF]      | `Cdc`      | Capacitance at each end of the DC line                   | 221.7         |
$\eta_R$               | [-]       | `Effrec`   | Efficiency of a converter as a rectifier                 | 0.99          |
$\eta_I$               | [-]       | `Effinv`   | Efficiency of a converter as an inverter                 | 0.99          |
$R_\mathrm{ch}$        | [p.u.]    | `Rchop`    | Chopper resistance                                       | 1.0           | DC base; 0 disables
$U_\mathrm{on}$        | [p.u.]    | `Vchopon`  | Chopper activation voltage                               | 1.1           |
$U_\mathrm{off}$       | [p.u.]    | `Vchopoff` | Chopper deactivation voltage                             | 1.05          |
$T_\mathrm{diss}$      | [s]       | `Tdiss`    | Heat dissipation time constant of the chopper            | 60.0          |
$E_\mathrm{CH}^{\max}$ | [MJ]      | `ECHmax`   | Maximum chopper energy                                   | 2000.0        |
$T_r$                  | [s]       | `Tr`       | Voltage, frequency and active power filter time constant | 0.02          | Also reactive power with $s_G = 1$
$D_Q$                  | [p.u.]    | `Qdrp`     | Grid-forming reactive power droop                        | 0.05          |
$K_\mathrm{pg}$        | [p.u.]    | `K_pv`     | Grid-forming voltage control proportional gain           | 1.0           |
$K_\mathrm{ig}$        | [p.u./s]  | `K_iv`     | Grid-forming voltage control integral gain               | 30.0          |
$I_d^{\max}$           | [p.u.]    | `Idmax`    | Maximum active current                                   | 1.1           |
$I_d^{\min}$           | [p.u.]    | `Idmin`    | Minimum active current                                   | -1.1          |
$I_q^{\max}$           | [p.u.]    | `Iqmax`    | Maximum grid-forming reactive current                    | 1.1           |
$I_q^{\min}$           | [p.u.]    | `Iqmin`    | Minimum grid-forming reactive current                    | -1.1          |
$T_\mathrm{gr}$        | [s]       | `Tg_r`     | Grid-forming inner control time constant                 | 0.005         |
$K_\mathrm{p\omega}$   | [p.u.]    | `kpw`      | Secondary frequency control proportional gain            | 0.0           |
$K_\mathrm{i\omega}$   | [p.u./s]  | `kiw`      | Secondary frequency control integral gain                | 0.0           |
$D_P$                  | [p.u.]    | `Drp`      | Active power and frequency droop gain                    | 0.005         |
$d$                    | [p.u.]    | `d`        | Damping                                                  | 1.0           |
$M$                    | [s]       | `M`        | Virtual inertia                                          | 0.0           | 0 leaves the droop control
$K_\mathrm{pl}$        | [p.u.]    | `kplim`    | Active power limiter proportional gain                   | 0.01          |
$K_\mathrm{il}$        | [p.u./s]  | `kilim`    | Active power limiter integral gain                       | 0.1           |
$D_{f\mathrm{up}}$     | [p.u.]    | `dbdup`    | Deadband below nominal frequency                         | 0.0006        |
$D_{f\mathrm{dn}}$     | [p.u.]    | `dbddn`    | Deadband above nominal frequency                         | 0.0006        |
$D_\mathrm{up}$        | [p.u.]    | `Drpup`    | Droop gain below nominal frequency                       | 0.0           |
$D_\mathrm{dn}$        | [p.u.]    | `Drpdn`    | Droop gain above nominal frequency                       | 20.0          |
$R_P^{\max}$           | [p.u./s]  | `dPmax`    | Maximum ramp rate of the power reference                 | 0.0           | Zero with `dPmin` disables both limits
$R_P^{\min}$           | [p.u./s]  | `dPmin`    | Minimum ramp rate of the power reference                 | 0.0           |
$P^{\min}$             | [p.u.]    | `Pmin`     | Minimum active power of converter 1                      | -1.1          |
$P^{\max}$             | [p.u.]    | `Pmax`     | Maximum active power of converter 1                      | 1.1           |
$P_{c1}$               | [p.u.]    | `P1`       | Power 1 of the power limit curve                         | 0.2           |
$P_{c2}$               | [p.u.]    | `P2`       | Power 2 of the power limit curve                         | 0.5           |
$P_{c3}$               | [p.u.]    | `P3`       | Power 3 of the power limit curve                         | 0.8           |
$P_{c4}$               | [p.u.]    | `P4`       | Power 4 of the power limit curve                         | 1.1           |
$V_{c1}$               | [p.u.]    | `V1`       | Voltage 1 of the power limit curve                       | 0.2           |
$V_{c2}$               | [p.u.]    | `V2`       | Voltage 2 of the power limit curve                       | 0.5           |
$V_{c3}$               | [p.u.]    | `V3`       | Voltage 3 of the power limit curve                       | 0.8           |
$V_{c4}$               | [p.u.]    | `V4`       | Voltage 4 of the power limit curve                       | 0.9           |
$V_{c5}$               | [p.u.]    | `V5`       | Voltage 5 of the power limit curve                       | 1.2           |
$V_{c6}$               | [p.u.]    | `V6`       | Voltage 6 of the power limit curve                       | 1.3           |
$K_\mathrm{pp}$        | [p.u.]    | `kpp_ir`   | Active power control proportional gain                   | 0.1           |
$K_\mathrm{ip}$        | [p.u./s]  | `kip_ir`   | Active power control integral gain                       | 10.0          |
$K_\mathrm{pi}$        | [p.u.]    | `kpp_i`    | DC voltage control proportional gain                     | 2.0           |
$K_\mathrm{ii}$        | [p.u./s]  | `kip_i`    | DC voltage control integral gain                         | 10.0          |
$T_g$                  | [s]       | `Tg`       | Active current command time constant                     | 0.02          |
$T_q$                  | [s]       | `Tq`       | Reactive power filter time constant                      | 0.02          |
$T_p$                  | [s]       | `Tp`       | Active power filter time constant                        | 0.02          | Constant power factor mode
$K_c$                  | [p.u.]    | `Kc`       | Reactive droop gain                                      | 0.0           |
$D_1$                  | [p.u.]    | `dbd1`     | Voltage deadband                                         | 0.0           |
$K_\mathrm{pv}$        | [p.u.]    | `Kpv`      | Voltage control proportional gain                        | 0.0           |
$K_\mathrm{iv}$        | [p.u./s]  | `Kiv`      | Voltage control integral gain                            | 5.0           |
$n_\mathrm{ref}$       | [integer] | `RefFlag`  | Reactive control mode                                    | 0             | 0 constant reactive power; 1 voltage; 2 constant power factor
$D_2$                  | [p.u.]    | `dbd2`     | Reactive power deadband                                  | 0.0           |
$K_\mathrm{pq}$        | [p.u.]    | `Kpq`      | Reactive power control proportional gain                 | 0.1           |
$K_\mathrm{iq}$        | [p.u./s]  | `Kiq`      | Reactive power control integral gain                     | 10.0          |
$R_Q^{\max}$           | [p.u./s]  | `dQmax`    | Maximum ramp rate of the reactive control                | 0.0           | Zero with `dQmin` disables both limits
$R_Q^{\min}$           | [p.u./s]  | `dQmin`    | Minimum ramp rate of the reactive control                | 0.0           |
$I^{\max}$             | [p.u.]    | `Imax`     | Maximum converter current                                | 1.2           |
$I_{p1}^{\max}$        | [p.u.]    | `Ipmax1`   | Active current 1 of the capability curve                 | 1.0           |
$I_{p2}^{\max}$        | [p.u.]    | `Ipmax2`   | Active current 2 of the capability curve                 | 0.6           |
$I_{p3}^{\max}$        | [p.u.]    | `Ipmax3`   | Active current 3 of the capability curve                 | 0.3           |
$I_{q2}^{\max}$        | [p.u.]    | `Iqmax2`   | Maximum reactive current 2 of the capability curve       | 0.6           |
$I_{q3}^{\max}$        | [p.u.]    | `Iqmax3`   | Maximum reactive current 3 of the capability curve       | 0.6           |
$I_{q2}^{\min}$        | [p.u.]    | `Iqmin2`   | Minimum reactive current 2 of the capability curve       | -0.6          |
$I_{q3}^{\min}$        | [p.u.]    | `Iqmin3`   | Minimum reactive current 3 of the capability curve       | -0.6          |
$V_\mathrm{blkf}$      | [p.u.]    | `Vblkf`    | Blocking voltage of converter 1                          | 0.0           | 0 disables
$V_\mathrm{blkt}$      | [p.u.]    | `Vblkt`    | Blocking voltage of converter 2                          | 0.0           | 0 disables
$V_\mathrm{unblk}$     | [p.u.]    | `Vunblk`   | Voltage above which a converter restarts                 | 0.9           |
$T_\mathrm{pll}$       | [s]       | `plldelay` | Restart delay                                            | 0.05          |
$T_e$                  | [s]       | `Te`       | Source voltage time constant                             | 0.01          |
$R_f$                  | [p.u.]    | `Rfilt`    | Filter resistance                                        | 0.0           |
$X_f$                  | [p.u.]    | `Xfilt`    | Filter reactance                                         | 0.15          |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{diss}, T_r, T_\mathrm{gr}, T_g, T_q, T_p, T_\mathrm{pll}, T_e\} \\
  S^\mathrm{base}, U_\mathrm{rated}, L_\mathrm{dc}, C_\mathrm{dc}, E_\mathrm{CH}^{\max}, d, I^{\max}, X_f &> 0 \\
  R_\mathrm{dc}, R_\mathrm{ch}, D_Q, K_\mathrm{pg}, K_\mathrm{ig}, K_\mathrm{p\omega}, K_\mathrm{i\omega}, D_P, M, K_\mathrm{pl}, K_\mathrm{il}, D_{f\mathrm{up}}, D_{f\mathrm{dn}}, D_\mathrm{up}, D_\mathrm{dn}, K_\mathrm{pp}, K_\mathrm{ip}, K_\mathrm{pi}, K_\mathrm{ii}, K_c, D_1, K_\mathrm{pv}, K_\mathrm{iv}, D_2, K_\mathrm{pq}, K_\mathrm{iq}, V_\mathrm{blkf}, V_\mathrm{blkt}, R_f &\ge 0 \\
  s_G &\in \{0, 1\} \\
  n_\mathrm{ref} &\in \{0, 1, 2\} \\
  0 &< \eta_R, \eta_I \le 1 \\
  1 &< U_\mathrm{on} \\
  U_\mathrm{off} &< U_\mathrm{on} \\
  I_d^{\min}, I_q^{\min} &< 0 < I_d^{\max}, I_q^{\max} \\
  P^{\min} &\le 0 < P^{\max} \\
  R_P^{\min} &< 0 < R_P^{\max} \text{ or } R_P^{\min} = R_P^{\max} = 0 \\
  R_Q^{\min} &< 0 < R_Q^{\max} \text{ or } R_Q^{\min} = R_Q^{\max} = 0 \\
  P_{c1}, P_{c2}, P_{c3}, P_{c4} &\ge 0 \\
  0 &< V_{c1} < V_{c2} < V_{c3} < V_{c4} \le V_{c5} < V_{c6} \\
  0 &\le I_{p3}^{\max} < I_{p2}^{\max} < I_{p1}^{\max} \le I^{\max} \\
  I_{q2}^{\min}, I_{q3}^{\min} &\le 0 \le I_{q2}^{\max}, I_{q3}^{\max} \\
  V_\mathrm{blkf}, V_\mathrm{blkt} &< V_\mathrm{unblk} < 1
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  \omega_0 &= 2\pi f^\mathrm{base} \\
  I_\mathrm{base}^\mathrm{dc} &= \dfrac{S^\mathrm{base}}{U_\mathrm{rated}} \\
  R &= R_\mathrm{dc}\dfrac{I_\mathrm{base}^\mathrm{dc}}{U_\mathrm{rated}} \\
  \omega_L &= \dfrac{10^3 U_\mathrm{rated}}{L_\mathrm{dc}I_\mathrm{base}^\mathrm{dc}} \\
  \omega_C &= \dfrac{10^6 I_\mathrm{base}^\mathrm{dc}}{C_\mathrm{dc}U_\mathrm{rated}} \\
  G_\mathrm{ch} &= \begin{cases} 1/R_\mathrm{ch} & R_\mathrm{ch} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  G &= \dfrac{R_f}{R_f^2 + X_f^2} \\
  B &= -\dfrac{X_f}{R_f^2 + X_f^2} \\
  T_M &= \max\left(\dfrac{M}{d}, \epsilon_T\right) \\
  T_{D1} &= s_G T_\mathrm{gr} + (1 - s_G)T_g \\
  T_{D2} &= T_g \\
  T_{Q1} &= s_G T_r + (1 - s_G)T_q \\
  T_{Q2} &= T_q \\
  \epsilon_K &= 10^{-6} \\
  S_l &= \max(K_\mathrm{pl}, \epsilon_K) \\
  R_l &= \max(K_\mathrm{il}, \epsilon_K) \\
  s_\omega &= \begin{cases} 1 & s_G = 1 \text{ and } K_\mathrm{i\omega} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  s_V &= \begin{cases} 1 & n_\mathrm{ref} = 1 \\
  0 & \text{otherwise} \end{cases} \\
  s_F &= \begin{cases} 1 & n_\mathrm{ref} = 2 \\
  0 & \text{otherwise} \end{cases} \\
  s_{RP} &= \begin{cases} 0 & R_P^{\max} = R_P^{\min} = 0 \\
  1 & \text{otherwise} \end{cases} \\
  s_{RQ} &= \begin{cases} 0 & R_Q^{\max} = R_Q^{\min} = 0 \\
  1 & \text{otherwise} \end{cases} \\
  s_{A1} &= 1 - s_G \\
  s_{A2} &= 1 \\
  V_{B1} &= V_\mathrm{blkf} \\
  V_{B2} &= V_\mathrm{blkt} \\
  s_{Nk} &= \begin{cases} 1 & V_{Bk} > 0 \\
  0 & \text{otherwise} \end{cases} \quad k = 1, 2 \\
  k_{XP} &= s_V K_\mathrm{pv} + 1 - s_V \\
  k_{XI} &= s_V K_\mathrm{iv} \\
  i_{q1}^{\max} &= \sqrt{(I^{\max})^2 - (I_{p1}^{\max})^2} \\
  i_{q1}^{\min} &= -i_{q1}^{\max} \\
  i_{qj}^{\max} &= \min\left(I_{qj}^{\max}, \sqrt{(I^{\max})^2 - (I_{pj}^{\max})^2}\right) \quad j = 2, 3 \\
  i_{qj}^{\min} &= \max\left(I_{qj}^{\min}, -\sqrt{(I^{\max})^2 - (I_{pj}^{\max})^2}\right) \quad j = 2, 3 \\
  \kappa_{qj}^{\max} &= \dfrac{i_{qj}^{\max} - i_{q,j+1}^{\max}}{I_{pj}^{\max} - I_{p,j+1}^{\max}} \quad j = 1, 2 \\
  \kappa_{qj}^{\min} &= \dfrac{i_{qj}^{\min} - i_{q,j+1}^{\min}}{I_{pj}^{\max} - I_{p,j+1}^{\max}} \quad j = 1, 2 \\
  \kappa_1 &= \dfrac{P_{c1}}{V_{c1}} \\
  \kappa_j &= \dfrac{P_{cj} - P_{c,j-1}}{V_{cj} - V_{c,j-1}} \quad j = 2, 3, 4 \\
  \kappa_5 &= \dfrac{P_{c4}}{V_{c6} - V_{c5}} \\
  u^{\min} &= \dfrac{0.1}{U_\mathrm{rated}} \\
  \epsilon_V &= 0.01 \\
  T_\mathrm{rate} &= 0.01 \\
  T_\mathrm{rst} &= 5 \times 10^{-3} \\
  T_s &= 5 \times 10^{-3}
\end{aligned}
```

## Model Ports

Name     | Port  | Init  | Description
---------|-------|-------|--------------------------------------
`bus1`   | Bus   | Known | Bus-1 terminal voltage; required
`bus2`   | Bus   | Known | Bus-2 terminal voltage; required
`pref`   | Input | Known | Active power reference of converter 1
`udcref` | Input | Known | DC voltage reference of converter 2
`vqref1` | Input | Known | Reactive control reference of bus 1
`vqref2` | Input | Known | Reactive control reference of bus 2
`qref1`  | Input | Known | Grid-forming reactive power reference
`vaux1`  | Input | Known | Auxiliary voltage signal of bus 1
`vaux2`  | Input | Known | Auxiliary voltage signal of bus 2
`freq1`  | Input | Known | Frequency of bus 1, absolute per unit

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units  | Description                                         | Note
----------------|--------|-----------------------------------------------------|-----------------------------------------------------
$u_1$           | [p.u.] | DC voltage of converter 1                           |
$u_2$           | [p.u.] | DC voltage of converter 2                           |
$i_L$           | [p.u.] | Current of the DC line                              | Positive from converter 1 to converter 2
$s_\mathrm{ch}$ | [-]    | Chopper state                                       | 1 with the chopper connected
$E_\mathrm{CH}$ | [MJ]   | Chopper energy                                      |
$s$             | [-]    | Trip command                                        |
$V_{Mk}$        | [p.u.] | Filtered voltage of bus k                           | k = 1, 2
$P_{Mk}$        | [p.u.] | Filtered active power into bus k                    | Component base; k = 1, 2
$Q_{Mk}$        | [p.u.] | Filtered reactive power into bus k                  | Component base; k = 1, 2
$x_{Vk}$        | [p.u.] | Voltage control integrator, bus k                   | Component base; k = 1, 2
$x_{Qk}$        | [p.u.] | Reactive power control integrator, bus k            | Component base; k = 1, 2
$Q_{Rk}$        | [p.u.] | Ramp-limited reactive command, bus k                | Component base; constant with $s_{RQ} = 0$; k = 1, 2
$P_F$           | [p.u.] | Filtered active power of converter 1                | $P_\mathrm{filt}$ in Fig. 1; component base
$\omega_M$      | [p.u.] | Filtered frequency deviation of bus 1               |
$P_R$           | [p.u.] | Ramp-limited power reference                        | Component base; constant with $s_{RP} = 0$
$x_P$           | [p.u.] | Active power control integrator                     | Component base; constant with $s_G = 1$
$x_U$           | [p.u.] | DC voltage control integrator                       | Component base
$x_\omega$      | [p.u.] | Secondary frequency control integrator              | Component base; constant with $s_G = 0$
$\omega$        | [p.u.] | Frequency deviation of the droop control            | $\Delta\omega$ in Fig. 1; constant with $s_G = 0$
$x_H$           | [p.u.] | Maximum active power limiter integrator             | Constant with $s_G = 0$
$x_L$           | [p.u.] | Minimum active power limiter integrator             | Constant with $s_G = 0$
$\delta$        | [rad]  | Angle of the grid-forming frame                     | $\Delta\theta$ in Fig. 1; constant with $s_G = 0$
$x_d$           | [p.u.] | Grid-forming active current integrator              | Component base; constant with $s_G = 0$
$x_q$           | [p.u.] | Grid-forming reactive current integrator            | Component base; constant with $s_G = 0$
$I_G$           | [p.u.] | Grid-forming reactive current                       | Component base; constant with $s_G = 0$
$I_{dk}$        | [p.u.] | Active current of converter k                       | Component base; k = 1, 2
$E_{dk}$        | [p.u.] | Source voltage of converter k, direct component     | k = 1, 2
$E_{qk}$        | [p.u.] | Source voltage of converter k, quadrature component | k = 1, 2
$s_{Bk}$        | [-]    | Blocking of converter k                             | k = 1, 2
$x_{Bk}$        | [-]    | Normalized timer of the restart of converter k      | k = 1, 2

#### Algebraic

Symbol   | Units  | Description                             | Note
---------|--------|-----------------------------------------|------------
$i_{dk}$ | [p.u.] | DC current of converter k into the line | k = 1, 2
$I_{r1}$ | [p.u.] | Real current into bus 1                 | System base
$I_{i1}$ | [p.u.] | Imaginary current into bus 1            | System base
$I_{r2}$ | [p.u.] | Real current into bus 2                 | System base
$I_{i2}$ | [p.u.] | Imaginary current into bus 2            | System base

### External Variables

#### Differential

None.

#### Algebraic

Symbol                       | Units  | Description                           | Note
-----------------------------|--------|---------------------------------------|---------------------------------------------------------------------------------------------------------------------------------------------
$V_{r1}$                     | [p.u.] | Voltage of bus 1, real component      | Bus input `bus1`
$V_{i1}$                     | [p.u.] | Voltage of bus 1, imaginary component | Bus input `bus1`
$V_{r2}$                     | [p.u.] | Voltage of bus 2, real component      | Bus input `bus2`
$V_{i2}$                     | [p.u.] | Voltage of bus 2, imaginary component | Bus input `bus2`
$P^\mathrm{ref}$             | [p.u.] | Active power reference of converter 1 | Signal port `pref`; system base
$U_\mathrm{dc}^\mathrm{ref}$ | [kV]   | DC voltage reference of converter 2   | Signal port `udcref`
$X_1^\mathrm{ref}$           | [p.u.] | Reactive control reference of bus 1   | Signal port `vqref1`; voltage with $s_G = 1$ or $s_V = 1$, power factor angle in rad with $s_F = 1$, otherwise reactive power on system base
$X_2^\mathrm{ref}$           | [p.u.] | Reactive control reference of bus 2   | Signal port `vqref2`; voltage with $s_V = 1$, power factor angle in rad with $s_F = 1$, otherwise reactive power on system base
$Q_1^\mathrm{ref}$           | [p.u.] | Grid-forming reactive power reference | Signal port `qref1`; system base
$V_1^\mathrm{aux}$           | [p.u.] | Auxiliary voltage signal of bus 1     | Signal port `vaux1`
$V_2^\mathrm{aux}$           | [p.u.] | Auxiliary voltage signal of bus 2     | Signal port `vaux2`
$f_1$                        | [p.u.] | Frequency of bus 1                    | Signal port `freq1`; absolute; in Fig. 1 $\Delta\omega_\mathrm{grid}$ is $1 - f_1$ and $\Delta\omega$ is $f_1 - 1$

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`latch`](../../../../CommonMath.md#latch), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum), [`ramp`](../../../../CommonMath.md#ramp), [`sigmoid`](../../../../CommonMath.md#logistic-function).

```math
\begin{aligned}
  E_{Ck} &= \sqrt{V_{rk}^2 + V_{ik}^2} \quad k = 1, 2 \\
  V_{Tk} &= \text{max}(E_{Ck}, \epsilon_V) \quad k = 1, 2 \\
  c_k &= \dfrac{s_{Ak}V_{rk}}{V_{Tk}} + (1 - s_{Ak})\cos\delta \quad k = 1, 2 \\
  n_k &= \dfrac{s_{Ak}V_{ik}}{V_{Tk}} + (1 - s_{Ak})\sin\delta \quad k = 1, 2 \\
  V_{dk} &= V_{rk}c_k + V_{ik}n_k \quad k = 1, 2 \\
  V_{qk} &= V_{ik}c_k - V_{rk}n_k \quad k = 1, 2 \\
  P_k &= k_\mathrm{base}(V_{rk}I_{rk} + V_{ik}I_{ik}) \quad k = 1, 2 \\
  Q_k &= k_\mathrm{base}(V_{ik}I_{rk} - V_{rk}I_{ik}) \quad k = 1, 2 \\
  P_{\mathrm{dc}k} &= \eta_R P_k + \left(\dfrac{1}{\eta_I} - \eta_R\right)\text{ramp}(P_k) \quad k = 1, 2 \\
  i_\mathrm{ch} &= G_\mathrm{ch}s_\mathrm{ch}u_2 \\
  g_k &= \sigma\left(\tfrac{1}{2} - s_{Bk}\right)\sigma\left(\tfrac{1}{2} - s\right) \quad k = 1, 2 \\
  p_{Bk} &= \sigma\left(\dfrac{1}{1 - V_\mathrm{unblk}}(E_{Ck} - V_\mathrm{unblk})\right)\sigma\left(s_{Bk} - \tfrac{1}{4}\right) \quad k = 1, 2 \\
  f_{Bk} &= \dfrac{p_{Bk}}{T_\mathrm{pll}} - \dfrac{1}{T_\mathrm{rst}}(1 - p_{Bk})x_{Bk} \quad k = 1, 2 \\
  V_\mathrm{lo} &= \text{min}(V_{M1}, V_{M2}) \\
  P_V &= \kappa_1 V_\mathrm{lo} + \sum_{j=1}^{3}(\kappa_{j+1} - \kappa_j)\,\text{ramp}(V_\mathrm{lo} - V_{cj}) - \kappa_4\,\text{ramp}(V_\mathrm{lo} - V_{c4}) - \kappa_5\left[\text{ramp}(V_\mathrm{lo} - V_{c5}) - \text{ramp}(V_\mathrm{lo} - V_{c6})\right] \\
  P_\mathrm{lim} &= \text{min}(P_V, P^{\max}) \\
  P_\mathrm{g}^\mathrm{ref} &= g_1 g_2 k_\mathrm{base}P^\mathrm{ref} \\
  e_f &= \text{deadband2}(-\omega_0\omega_M;\, -\omega_0 D_{f\mathrm{dn}}, \omega_0 D_{f\mathrm{up}}) \\
  P_\mathrm{cmd} &= P_\mathrm{g}^\mathrm{ref} + \dfrac{1}{\omega_0}\text{droop}(e_f; D_\mathrm{dn}, D_\mathrm{up}) \\
  e_P &= \text{clamp}\left(s_{RP}P_R + (1 - s_{RP})P_\mathrm{cmd};\, P^{\min}, P_\mathrm{lim}\right) - P_F \\
  P_\mathrm{ord} &= \text{clamp}(K_\mathrm{pp}e_P + x_P;\, P^{\min}, P_\mathrm{lim}) \\
  I_P &= \text{clamp}\left(\dfrac{P_\mathrm{ord}}{\text{max}(V_{M1}, \epsilon_V)};\, I_d^{\min}, I_d^{\max}\right) \\
  e_U &= u_2 - \dfrac{U_\mathrm{dc}^\mathrm{ref}}{U_\mathrm{rated}} \\
  I_U &= \text{clamp}(K_\mathrm{pi}e_U + x_U;\, I_d^{\min}, I_d^{\max}) \\
  e_V &= X_1^\mathrm{ref} - D_Q(Q_{M1} - k_\mathrm{base}Q_1^\mathrm{ref}) - V_{M1} \\
  I_d^\mathrm{r} &= \text{clamp}(x_d - K_\mathrm{pg}V_{q1};\, I_d^{\min}, I_d^{\max}) \\
  I_q^\mathrm{r} &= \text{clamp}(K_\mathrm{pg}e_V + x_q;\, I_q^{\min}, I_q^{\max}) \\
  \lambda &= \dfrac{I^{\max}}{\sqrt{(I^{\max})^2 + \text{ramp}\left((I_d^\mathrm{r})^2 + (I_q^\mathrm{r})^2 - (I^{\max})^2\right)}} \\
  I_{d1}^\mathrm{cmd} &= g_1 g_2\left[s_G\lambda I_d^\mathrm{r} + (1 - s_G)I_P\right] \\
  I_{d2}^\mathrm{cmd} &= g_1 g_2 I_U \\
  P_G &= \text{clamp}(P_\mathrm{g}^\mathrm{ref} - K_\mathrm{p\omega}\omega_M + x_\omega;\, P^{\min}, P_\mathrm{lim}) \\
  \omega_\mathrm{hi} &= S_l\,\text{min}\left(\dfrac{1}{S_l}\left[K_\mathrm{pl}(P_\mathrm{lim} - P_F) + x_H\right], 0\right) \\
  \omega_\mathrm{lo} &= S_l\,\text{max}\left(\dfrac{1}{S_l}\left[K_\mathrm{pl}(P^{\min} - P_F) + x_L\right], 0\right) \\
  I_{ak} &= \sqrt{I_{dk}^2 + 10^{-12}} \quad k = 1, 2 \\
  I_{\mathrm{circ}k} &= \text{sqrtramp}\left((I^{\max} - I_{ak})(I^{\max} + I_{ak})\right) \quad k = 1, 2 \\
  Q_k^{\max} &= V_{Tk}\,\text{min}\left(i_{q3}^{\max} + \kappa_{q2}^{\max}\,\text{ramp}(I_{ak} - I_{p3}^{\max}) + (\kappa_{q1}^{\max} - \kappa_{q2}^{\max})\,\text{ramp}(I_{ak} - I_{p2}^{\max}) - \kappa_{q1}^{\max}\,\text{ramp}(I_{ak} - I_{p1}^{\max}), I_{\mathrm{circ}k}\right) \quad k = 1, 2 \\
  Q_k^{\min} &= V_{Tk}\,\text{max}\left(i_{q3}^{\min} + \kappa_{q2}^{\min}\,\text{ramp}(I_{ak} - I_{p3}^{\max}) + (\kappa_{q1}^{\min} - \kappa_{q2}^{\min})\,\text{ramp}(I_{ak} - I_{p2}^{\max}) - \kappa_{q1}^{\min}\,\text{ramp}(I_{ak} - I_{p1}^{\max}), -I_{\mathrm{circ}k}\right) \quad k = 1, 2 \\
  u_{Xk} &= s_V\,\text{deadband2}(X_k^\mathrm{ref} + V_k^\mathrm{aux} - V_{Mk} - K_c Q_{Mk};\, -D_1, D_1) + (1 - s_V - s_F)k_\mathrm{base}X_k^\mathrm{ref} + P_{Mk}\tan(s_F X_k^\mathrm{ref}) \quad k = 1, 2 \\
  e_{Qk} &= \text{deadband2}\left(\text{clamp}(k_{XP}u_{Xk} + x_{Vk};\, Q_k^{\min}, Q_k^{\max}) - Q_{Mk};\, -D_2, D_2\right) \quad k = 1, 2 \\
  Q_{\mathrm{cmd}k} &= \text{clamp}\left(s_{RQ}Q_{Rk} + (1 - s_{RQ})(K_\mathrm{pq}e_{Qk} + x_{Qk});\, Q_k^{\min}, Q_k^{\max}\right) \quad k = 1, 2 \\
  I_{Qk} &= \dfrac{s_{Ak}g_k Q_{\mathrm{cmd}k}}{V_{Tk}} + (1 - s_{Ak})I_G \quad k = 1, 2 \\
  \Delta E_{rk} &= E_{dk}c_k - E_{qk}n_k - V_{rk} \quad k = 1, 2 \\
  \Delta E_{ik} &= E_{dk}n_k + E_{qk}c_k - V_{ik} \quad k = 1, 2
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{u}_1 + \omega_C(i_{d1} - i_L) \\
  0 &= -\dot{u}_2 + \omega_C(i_{d2} + i_L - i_\mathrm{ch}) \\
  0 &= -\dot{i}_L + \omega_L(u_1 - u_2 - R i_L) \\
  0 &= -\dot{s}_\mathrm{ch} + \dfrac{1}{T_s}\text{latch}\left(s_\mathrm{ch}, \sigma\left(\dfrac{1}{U_\mathrm{on} - U_\mathrm{off}}(u_2 - U_\mathrm{on}) + s_\mathrm{ch}\right), \sigma\left(\dfrac{1}{U_\mathrm{on} - U_\mathrm{off}}(U_\mathrm{off} - u_2)\right)\right) \\
  0 &= -\dot{E}_\mathrm{CH} + S^\mathrm{base}u_2 i_\mathrm{ch} - \dfrac{1}{T_\mathrm{diss}}E_\mathrm{CH} \\
  0 &= -\dot{s} + \dfrac{1}{T_s}\text{latch}\left(s, \sigma\left(\dfrac{E_\mathrm{CH}}{E_\mathrm{CH}^{\max}} - 1\right), 0\right) \\
  0 &= -\dot{V}_{Mk} + \dfrac{1}{T_r}(E_{Ck} - V_{Mk}) \quad k = 1, 2 \\
  0 &= -\dot{P}_{Mk} + \dfrac{1}{T_p}(P_k - P_{Mk}) \quad k = 1, 2 \\
  0 &= -\dot{Q}_{Mk} + \dfrac{1}{T_{Qk}}(Q_k - Q_{Mk}) \quad k = 1, 2 \\
  0 &= -\dot{x}_{Vk} + s_{Ak}g_k\,\text{antiwindup}(x_{Vk}, k_{XI}u_{Xk};\, Q_k^{\min}, Q_k^{\max}) \quad k = 1, 2 \\
  0 &= -\dot{x}_{Qk} + s_{Ak}g_k\,\text{antiwindup}(x_{Qk}, K_\mathrm{iq}e_{Qk};\, Q_k^{\min}, Q_k^{\max}) \quad k = 1, 2 \\
  0 &= -\dot{Q}_{Rk} + s_{Ak}s_{RQ}\,\text{clamp}\left(\dfrac{1}{T_\mathrm{rate}}(K_\mathrm{pq}e_{Qk} + x_{Qk} - Q_{Rk});\, R_Q^{\min}, R_Q^{\max}\right) \quad k = 1, 2 \\
  0 &= -\dot{P}_F + \dfrac{1}{T_r}(P_1 - P_F) \\
  0 &= -\dot{\omega}_M + \dfrac{1}{T_r}(f_1 - 1 - \omega_M) \\
  0 &= -\dot{P}_R + s_{RP}\,\text{clamp}\left(\dfrac{1}{T_\mathrm{rate}}(P_\mathrm{cmd} - P_R);\, R_P^{\min}, R_P^{\max}\right) \\
  0 &= -\dot{x}_P + (1 - s_G)\,\text{antiwindup}(x_P, K_\mathrm{ip}e_P;\, P^{\min}, P_\mathrm{lim}) \\
  0 &= -\dot{x}_U + \text{antiwindup}(x_U, K_\mathrm{ii}e_U;\, I_d^{\min}, I_d^{\max}) \\
  0 &= -\dot{x}_\omega - s_G K_\mathrm{i\omega}\omega_M \\
  0 &= -\dot{\omega} + \dfrac{s_G}{T_M}\left[\dfrac{D_P}{d}(P_G - P_F) - \omega\right] \\
  0 &= -\dot{x}_H + s_G K_\mathrm{il}\,\text{min}\left(P_\mathrm{lim} - P_F, -\dfrac{x_H}{\epsilon_T R_l}\right) \\
  0 &= -\dot{x}_L + s_G K_\mathrm{il}\,\text{max}\left(P^{\min} - P_F, -\dfrac{x_L}{\epsilon_T R_l}\right) \\
  0 &= -\dot{\delta} + s_G\omega_0(\omega + \omega_\mathrm{hi} + \omega_\mathrm{lo}) \\
  0 &= -\dot{x}_d + s_G\,\text{antiwindup}(x_d, -K_\mathrm{ig}V_{q1};\, I_d^{\min}, I_d^{\max}) \\
  0 &= -\dot{x}_q + s_G\,\text{antiwindup}(x_q, K_\mathrm{ig}e_V;\, I_q^{\min}, I_q^{\max}) \\
  0 &= -\dot{I}_G + \dfrac{s_G}{T_\mathrm{gr}}(g_1\lambda I_q^\mathrm{r} - I_G) \\
  0 &= -\dot{I}_{dk} + \dfrac{1}{T_{Dk}}(I_{dk}^\mathrm{cmd} - I_{dk}) \quad k = 1, 2 \\
  0 &= -\dot{E}_{dk} + \dfrac{1}{T_e}(V_{dk} + R_f I_{dk} + X_f I_{Qk} - E_{dk}) \quad k = 1, 2 \\
  0 &= -\dot{E}_{qk} + \dfrac{1}{T_e}(V_{qk} + X_f I_{dk} - R_f I_{Qk} - E_{qk}) \quad k = 1, 2 \\
  0 &= -\dot{s}_{Bk} + \dfrac{1}{T_s}\text{latch}\left(s_{Bk}, s_{Nk}\,\sigma\left(\dfrac{1}{1 - V_{Bk}}(V_{Bk} - E_{Ck})\right), \sigma(x_{Bk} - 1)\right) \quad k = 1, 2 \\
  0 &= -\dot{x}_{Bk} + \text{antiwindup}(x_{Bk}, f_{Bk};\, 0, 1) \quad k = 1, 2
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -i_{dk}\,\text{max}(u_k, u^{\min}) - P_{\mathrm{dc}k} \quad k = 1, 2 \\
  0 &= -k_\mathrm{base}I_{r1} + G\,\Delta E_{r1} - B\,\Delta E_{i1} \\
  0 &= -k_\mathrm{base}I_{i1} + B\,\Delta E_{r1} + G\,\Delta E_{i1} \\
  0 &= -k_\mathrm{base}I_{r2} + G\,\Delta E_{r2} - B\,\Delta E_{i2} \\
  0 &= -k_\mathrm{base}I_{i2} + B\,\Delta E_{r2} + G\,\Delta E_{i2}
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
$P^\mathrm{ref}$             | [p.u.] | `pref`       | Active power reference of converter 1               | 0.0
$U_\mathrm{dc}^\mathrm{ref}$ | [kV]   | `udcref`     | DC voltage reference of converter 2                 | 0.0
$X_1^\mathrm{ref}$           | [p.u.] | `vqref1`     | Reactive control reference of bus 1                 | 0.0
$X_2^\mathrm{ref}$           | [p.u.] | `vqref2`     | Reactive control reference of bus 2                 | 0.0
$Q_1^\mathrm{ref}$           | [p.u.] | `qref1`      | Grid-forming reactive power reference               | 0.0
$V_1^\mathrm{aux}$           | [p.u.] | `vaux1`      | Auxiliary voltage signal of bus 1                   | 0.0
$V_2^\mathrm{aux}$           | [p.u.] | `vaux2`      | Auxiliary voltage signal of bus 2                   | 0.0
$f_1$                        | [p.u.] | `freq1`      | Frequency of bus 1, absolute per unit               | 1.0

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
  P_k &\leftarrow k_\mathrm{base}(V_{rk}I_{rk} + V_{ik}I_{ik}) \quad k = 1, 2 \\
  Q_k &\leftarrow k_\mathrm{base}(V_{ik}I_{rk} - V_{rk}I_{ik}) \quad k = 1, 2 \\
  P_{\mathrm{dc}k} &\leftarrow \eta_R P_k + \left(\dfrac{1}{\eta_I} - \eta_R\right)\text{ramp}(P_k) \quad k = 1, 2 \\
  u_2 &\leftarrow \dfrac{U_\mathrm{dc}^\mathrm{ref}}{U_\mathrm{rated}} \\
  i_{d2} &\leftarrow -\dfrac{P_{\mathrm{dc}2}}{u_2} \\
  i_L &\leftarrow -i_{d2} \\
  u_1 &\leftarrow u_2 + R i_L \\
  i_{d1} &\leftarrow -\dfrac{P_{\mathrm{dc}1}}{u_1} \\
  s_\mathrm{ch}, E_\mathrm{CH}, s &\leftarrow 0 \\
  s_{Bk}, x_{Bk} &\leftarrow 0 \quad k = 1, 2 \\
  V_{Mk} &\leftarrow E_{Ck} \quad k = 1, 2 \\
  P_{Mk} &\leftarrow P_k \quad k = 1, 2 \\
  Q_{Mk} &\leftarrow Q_k \quad k = 1, 2 \\
  x_{Vk} &\leftarrow s_V Q_k \quad k = 1, 2 \\
  x_{Qk} &\leftarrow Q_k \quad k = 1, 2 \\
  Q_{Rk} &\leftarrow Q_k \quad k = 1, 2 \\
  P_F &\leftarrow P_1 \\
  \omega_M &\leftarrow f_1 - 1 \\
  e_f &\leftarrow \text{deadband2}(-\omega_0\omega_M;\, -\omega_0 D_{f\mathrm{dn}}, \omega_0 D_{f\mathrm{up}}) \\
  P_R &\leftarrow k_\mathrm{base}P^\mathrm{ref} + \dfrac{1}{\omega_0}\text{droop}(e_f; D_\mathrm{dn}, D_\mathrm{up}) \\
  x_P &\leftarrow P_1 \\
  I_{dk} &\leftarrow \dfrac{P_k}{E_{Ck}} \quad k = 1, 2 \\
  I_{Qk} &\leftarrow \dfrac{Q_k}{E_{Ck}} \quad k = 1, 2 \\
  x_U &\leftarrow I_{d2} \\
  x_\omega &\leftarrow s_\omega(P_1 - k_\mathrm{base}P^\mathrm{ref} + K_\mathrm{p\omega}\omega_M) \\
  \omega, x_H, x_L &\leftarrow 0 \\
  \delta &\leftarrow \text{atan2}(V_{i1}, V_{r1}) \\
  x_d &\leftarrow I_{d1} \\
  x_q, I_G &\leftarrow I_{Q1} \\
  E_{dk} &\leftarrow E_{Ck} + R_f I_{dk} + X_f I_{Qk} \quad k = 1, 2 \\
  E_{qk} &\leftarrow X_f I_{dk} - R_f I_{Qk} \quad k = 1, 2
\end{aligned}
```

### Initialization Validation

```math
\begin{aligned}
  i_{d1} &= i_L
\end{aligned}
```

## Monitors

Monitor  | Units  | Description                                     | Note
---------|--------|-------------------------------------------------|---------------------------------------------------
`p1`     | [p.u.] | Active power into bus 1                         | System base
`q1`     | [p.u.] | Reactive power into bus 1                       | System base
`p2`     | [p.u.] | Active power into bus 2                         | System base
`q2`     | [p.u.] | Reactive power into bus 2                       | System base
`udc1`   | [kV]   | DC voltage of converter 1                       |
`udc2`   | [kV]   | DC voltage of converter 2                       |
`idc`    | [kA]   | Current of the DC line                          |
`ich`    | [kA]   | Chopper current                                 |
`ech`    | [MJ]   | Chopper energy                                  | $E_\mathrm{CH}$
`speed`  | [p.u.] | Frequency deviation of the grid-forming control | $\omega + \omega_\mathrm{hi} + \omega_\mathrm{lo}$
`block1` | [-]    | Blocking of converter 1                         | $s_{B1}$
`block2` | [-]    | Blocking of converter 2                         | $s_{B2}$
`trip`   | [-]    | Trip command                                    | $s$
