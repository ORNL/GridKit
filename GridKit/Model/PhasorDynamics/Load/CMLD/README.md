# CMLD

CMLD is the WECC composite load with the parameters of PSS/E. Three three-phase
motors, a single-phase motor, an electronic load, and a static load are
connected to a load bus behind a transformer and a feeder. The model has no
motor stalling, tripping, or tap changing, so it does not show fault-induced
delayed voltage recovery.

## Notes

- Source: [PowerWorld CMLD model
  reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Load%20Characteristic%20CMLD.htm).
- The three-phase motors are those of [MOTORCMP](../MOTORCMP/README.md), not
  the CIM5 and CIM6 models of PSS/E. Motor D is [LD1PAC](../LD1PAC/README.md)
  with its constants as parameters. The electronic load is that of
  [LDELEC](../LDELEC/README.md).
- The page refers to [CMPLDW](../CMPLDW/README.md) for the structure.
- Events are not modeled, and the settings that need them are rejected. A
  published data set needs these edits: `Frcel` = 1; `LTC` = -1; `Ftr1A` to
  `Ftr1C` and `Ftrt2A` to `Ftrt2C` = 0; `Tstall` = 9999, `Fuvr` = 0, `Vc1on` =
  `Vc1off`, and `Vc2on` = `Vc2off`. Motors with a fraction of 0 need none.
- The state file gives the total load current and the speeds of the three-phase
  motors. The loading factor of each motor is its initial power on its own
  rating.
- The fractions must not sum above 1. PowerWorld normalizes a larger sum.
- A motor with a fraction of 0 stays at rest and sets no condition on the
  initial voltage.
- The static load has the constant-power terms $P_3$ and $Q_3$ of the WECC
  specification. `PFs` is its power factor at 1 p.u. voltage.
- A three-phase motor with a torque exponent of 0 has a constant load torque,
  which also turns a stalled motor backwards.
- The electronic and static loads are admittances with a 1 ms lag, constant
  below $V_\mathrm{lo}$, so a solution exists at any voltage.
- The shunts $B_\mathrm{f1}$ and $B_\mathrm{f2}$ stay constant. The WECC
  specification reduces the shunt compensation with the fraction of the load
  that contactors and relays disconnect.
- The settings of the undervoltage trips (`Vtr1`, `Ttr1`, `Vrc1`, `Trc1`,
  `Vtr2`, `Ttr2`, `Vrc2`, and `Trc2` of each three-phase motor), of the
  undervoltage relays (`UVtr1`, `Ttr1`, `UVtr2`, and `Ttr2`), and of stalling
  (`Trestart`, `Vstall`, `Frst`, and `Vrst`) are omitted.
- The transformer reactance is on the high side, $X_\mathrm{xf}
  T_\mathrm{fixhs}^2$ in PowerWorld, and the variable tap on the low side.
  `Xxf` = 0 omits the transformer.
- The feeder impedance is reduced at initialization as in PowerWorld, so that
  the load bus is not below 0.95 p.u. and not more than 0.1 p.u. above the
  low-side bus. With the low-side bus at or below 0.95 p.u. it is $10^{-7} +
  j10^{-5}$ p.u. on the system base instead.
- The state file gives the total feeder compensation $B_\mathrm{f}$, which can
  be negative.
- `LTC` = -1 sets the tap at initialization, with the low-side bus in the
  middle of `Vmin` and `Vmax`, and leaves it fixed. `LTC` = 0 uses a variable
  tap of 1. `LTC` = 1, a tap that also moves during the simulation, needs
  timers and is rejected. `TD`, `TC`, `Rcmp`, and `Xcmp` are omitted.

## Model Parameters

Symbol                  | Units  | JSON     | Description                                                       | Typical Value | Note
------------------------|--------|----------|-------------------------------------------------------------------|---------------|------------------------------------------------------------------------------------
$S^\mathrm{base}$       | [MVA]  | `Mbase`  | Load power base                                                   | 0.0           | 0 selects the initial active power over 0.8; a negative value is the loading factor
$B_\mathrm{ss}$         | [p.u.] | `Bss`    | Substation shunt susceptance                                      | 0.0           |
$R_\mathrm{fdr}$        | [p.u.] | `Rfdr`   | Feeder resistance                                                 | 0.04          |
$X_\mathrm{fdr}$        | [p.u.] | `Xfdr`   | Feeder reactance                                                  | 0.04          |
$F_\mathrm{b}$          | [-]    | `Fb`     | Fraction of the feeder shunt compensation at the substation end   | 0.75          |
$X_\mathrm{xf}$         | [p.u.] | `Xxf`    | Transformer reactance                                             | 0.08          |
$T_\mathrm{fixhs}$      | [p.u.] | `Tfixhs` | Transformer high-side fixed tap                                   | 1.0           |
$T_\mathrm{fixls}$      | [p.u.] | `Tfixls` | Transformer low-side fixed tap                                    | 1.0           |
$M_\mathrm{LTC}$        | [-]    | `LTC`    | Automatic tap adjustment                                          | 0             | 0 fixed tap, -1 tap set at initialization
$T^{\min}$              | [p.u.] | `Tmin`   | Minimum variable tap                                              | 0.9           |
$T^{\max}$              | [p.u.] | `Tmax`   | Maximum variable tap                                              | 1.1           |
$T^\mathrm{step}$       | [p.u.] | `Step`   | Variable tap step                                                 | 0.00625       |
$V^{\min}$              | [p.u.] | `Vmin`   | Minimum low-side bus voltage                                      | 1.025         |
$V^{\max}$              | [p.u.] | `Vmax`   | Maximum low-side bus voltage                                      | 1.04          |
$F_\mathrm{mA}$         | [-]    | `FmA`    | Motor A fraction of the active power                              | 0.2           |
$F_\mathrm{mB}$         | [-]    | `FmB`    | Motor B fraction of the active power                              | 0.1           |
$F_\mathrm{mC}$         | [-]    | `FmC`    | Motor C fraction of the active power                              | 0.1           |
$F_\mathrm{mD}$         | [-]    | `FmD`    | Motor D fraction of the active power                              | 0.2           |
$F_\mathrm{el}$         | [-]    | `Fel`    | Electronic fraction of the active power                           | 0.15          |
$p_\mathrm{fel}$        | [-]    | `PFel`   | Electronic load power factor                                      | 1.0           | Negative for a leading load
$V_{d1}$                | [p.u.] | `Vd1`    | Voltage below which the electronic load decreases                 | 0.7           |
$V_{d2}$                | [p.u.] | `Vd2`    | Voltage below which the electronic load is zero                   | 0.5           |
$p_\mathrm{fs}$         | [-]    | `PFs`    | Static load power factor                                          | -0.998        | Negative for a leading load
$P_\mathrm{1e}$         | [-]    | `P1e`    | Static load exponent of active-power term 1                       | 2.0           |
$P_\mathrm{1c}$         | [-]    | `P1c`    | Static load coefficient of active-power term 1                    | 0.4           |
$P_\mathrm{2e}$         | [-]    | `P2e`    | Static load exponent of active-power term 2                       | 1.0           |
$P_\mathrm{2c}$         | [-]    | `P2c`    | Static load coefficient of active-power term 2                    | 0.6           |
$P_\mathrm{frq}$        | [p.u.] | `Pfrq`   | Static load frequency sensitivity of active power                 | 0.0           |
$Q_\mathrm{1e}$         | [-]    | `Q1e`    | Static load exponent of reactive-power term 1                     | 2.0           |
$Q_\mathrm{1c}$         | [-]    | `Q1c`    | Static load coefficient of reactive-power term 1                  | -0.5          |
$Q_\mathrm{2e}$         | [-]    | `Q2e`    | Static load exponent of reactive-power term 2                     | 1.0           |
$Q_\mathrm{2c}$         | [-]    | `Q2c`    | Static load coefficient of reactive-power term 2                  | 1.5           |
$Q_\mathrm{frq}$        | [p.u.] | `Qfrq`   | Static load frequency sensitivity of reactive power               | -1.0          |
$M_\mathrm{typA}$       | [-]    | `MtypA`  | Motor A type                                                      | 3             | Must be 3, three-phase
$L_\mathrm{FA}$         | [-]    | `LFmA`   | Motor A loading factor                                            | 0.75          | Initial power over rating
$R_\mathrm{aA}$         | [p.u.] | `RaA`    | Motor A stator resistance                                         | 0.04          |
$L_\mathrm{sA}$         | [p.u.] | `LsA`    | Motor A synchronous reactance                                     | 1.8           |
$L'_\mathrm{A}$         | [p.u.] | `LpA`    | Motor A transient reactance                                       | 0.12          |
$L''_\mathrm{A}$        | [p.u.] | `LppA`   | Motor A sub-transient reactance                                   | 0.104         |
$T'_\mathrm{poA}$       | [s]    | `TpoA`   | Motor A transient rotor time constant                             | 0.095         |
$T''_\mathrm{poA}$      | [s]    | `TppoA`  | Motor A sub-transient rotor time constant                         | 0.0021        | 0 selects a single cage
$H_\mathrm{A}$          | [s]    | `HA`     | Motor A inertia constant                                          | 0.1           |
$e_\mathrm{trqA}$       | [-]    | `etrqA`  | Motor A torque speed exponent                                     | 0.0           |
$F_\mathrm{tr1A}$       | [-]    | `Ftr1A`  | Motor A first undervoltage trip fraction                          | 0.0           | Must be 0
$F_\mathrm{tr2A}$       | [-]    | `Ftrt2A` | Motor A second undervoltage trip fraction                         | 0.0           | Must be 0
$M_\mathrm{typB}$       | [-]    | `MtypB`  | Motor B type                                                      | 3             | Must be 3, three-phase
$L_\mathrm{FB}$         | [-]    | `LFmB`   | Motor B loading factor                                            | 0.75          | Initial power over rating
$R_\mathrm{aB}$         | [p.u.] | `RaB`    | Motor B stator resistance                                         | 0.03          |
$L_\mathrm{sB}$         | [p.u.] | `LsB`    | Motor B synchronous reactance                                     | 1.8           |
$L'_\mathrm{B}$         | [p.u.] | `LpB`    | Motor B transient reactance                                       | 0.19          |
$L''_\mathrm{B}$        | [p.u.] | `LppB`   | Motor B sub-transient reactance                                   | 0.14          |
$T'_\mathrm{poB}$       | [s]    | `TpoB`   | Motor B transient rotor time constant                             | 0.2           |
$T''_\mathrm{poB}$      | [s]    | `TppoB`  | Motor B sub-transient rotor time constant                         | 0.0026        | 0 selects a single cage
$H_\mathrm{B}$          | [s]    | `HB`     | Motor B inertia constant                                          | 0.5           |
$e_\mathrm{trqB}$       | [-]    | `etrqB`  | Motor B torque speed exponent                                     | 2.0           |
$F_\mathrm{tr1B}$       | [-]    | `Ftr1B`  | Motor B first undervoltage trip fraction                          | 0.0           | Must be 0
$F_\mathrm{tr2B}$       | [-]    | `Ftrt2B` | Motor B second undervoltage trip fraction                         | 0.0           | Must be 0
$M_\mathrm{typC}$       | [-]    | `MtypC`  | Motor C type                                                      | 3             | Must be 3, three-phase
$L_\mathrm{FC}$         | [-]    | `LFmC`   | Motor C loading factor                                            | 0.75          | Initial power over rating
$R_\mathrm{aC}$         | [p.u.] | `RaC`    | Motor C stator resistance                                         | 0.03          |
$L_\mathrm{sC}$         | [p.u.] | `LsC`    | Motor C synchronous reactance                                     | 1.8           |
$L'_\mathrm{C}$         | [p.u.] | `LpC`    | Motor C transient reactance                                       | 0.19          |
$L''_\mathrm{C}$        | [p.u.] | `LppC`   | Motor C sub-transient reactance                                   | 0.14          |
$T'_\mathrm{poC}$       | [s]    | `TpoC`   | Motor C transient rotor time constant                             | 0.2           |
$T''_\mathrm{poC}$      | [s]    | `TppoC`  | Motor C sub-transient rotor time constant                         | 0.0026        | 0 selects a single cage
$H_\mathrm{C}$          | [s]    | `HC`     | Motor C inertia constant                                          | 0.1           |
$e_\mathrm{trqC}$       | [-]    | `etrqC`  | Motor C torque speed exponent                                     | 2.0           |
$F_\mathrm{tr1C}$       | [-]    | `Ftr1C`  | Motor C first undervoltage trip fraction                          | 0.0           | Must be 0
$F_\mathrm{tr2C}$       | [-]    | `Ftrt2C` | Motor C second undervoltage trip fraction                         | 0.0           | Must be 0
$T_\mathrm{stallD}$     | [s]    | `Tstall` | Motor D stall time delay                                          | 9999.0        | At least 9999, no stalling
$T_\mathrm{vD}$         | [s]    | `Tv`     | Motor D voltage measurement time constant                         | 0.025         |
$T_\mathrm{f}$          | [s]    | `Tf`     | Motor D frequency measurement time constant                       | 0.05          |
$L_\mathrm{FD}$         | [-]    | `CompLF` | Motor D loading factor                                            | 1.0           | Initial power over rating
$p_\mathrm{fD}$         | [-]    | `CompPF` | Motor D power factor at a voltage of 1 p.u.                       | 0.98          |
$R_\mathrm{stallD}$     | [p.u.] | `Rstall` | Motor D stall resistance                                          | 0.1           |
$X_\mathrm{stallD}$     | [p.u.] | `Xstall` | Motor D stall reactance                                           | 0.1           |
$L_\mathrm{fadj}$       | [-]    | `LFadj`  | Motor D adjustment of the breakdown voltage to the loading factor | 0.0           |
$K_{P1}$                | [p.u.] | `Kp1`    | Motor D active-power coefficient above breakdown                  | 0.0           |
$N_{P1}$                | [-]    | `Np1`    | Motor D active-power exponent above breakdown                     | 1.0           |
$K_{Q1}$                | [p.u.] | `Kq1`    | Motor D reactive-power coefficient above breakdown                | 6.0           |
$N_{Q1}$                | [-]    | `Nq1`    | Motor D reactive-power exponent above breakdown                   | 2.0           |
$K_{P2}$                | [p.u.] | `Kp2`    | Motor D active-power coefficient below breakdown                  | 12.0          |
$N_{P2}$                | [-]    | `Np2`    | Motor D active-power exponent below breakdown                     | 3.2           |
$K_{Q2}$                | [p.u.] | `Kq2`    | Motor D reactive-power coefficient below breakdown                | 11.0          |
$N_{Q2}$                | [-]    | `Nq2`    | Motor D reactive-power exponent below breakdown                   | 2.5           |
$V_\mathrm{brk}$        | [p.u.] | `Vbrk`   | Motor D breakdown voltage                                         | 0.86          |
$K_\mathrm{pf}$         | [p.u.] | `CmpKpf` | Motor D active-power frequency sensitivity                        | 1.0           |
$K_\mathrm{qf}$         | [p.u.] | `CmpKqf` | Motor D reactive-power frequency sensitivity                      | -3.3          |
$V_\mathrm{c1offD}$     | [p.u.] | `Vc1off` | Motor D voltage at which contactors start to open                 | 0.5           |
$V_\mathrm{c2offD}$     | [p.u.] | `Vc2off` | Motor D voltage at which all contactors are open                  | 0.4           |
$V_\mathrm{c1onD}$      | [p.u.] | `Vc1on`  | Motor D voltage at which all contactors are closed                | 0.5           | Must equal `Vc1off`
$V_\mathrm{c2onD}$      | [p.u.] | `Vc2on`  | Motor D voltage at which contactors start to close                | 0.4           | Must equal `Vc2off`
$T_\mathrm{thD}$        | [s]    | `Tth`    | Motor D heating time constant                                     | 15.0          |
$\theta_{1,\mathrm{D}}$ | [p.u.] | `Th1t`   | Motor D temperature at which relays start to trip                 | 0.7           |
$\theta_{2,\mathrm{D}}$ | [p.u.] | `Th2t`   | Motor D temperature at which all relays have tripped              | 1.9           |
$F_\mathrm{uvrD}$       | [-]    | `Fuvr`   | Motor D fraction with undervoltage relays                         | 0.0           | Must be 0
$F_\mathrm{rcel}$       | [-]    | `Frcel`  | Fraction of the electronic load that recovers from low voltage    | 1.0           | Must be 1

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{vD}, T_\mathrm{f}\} \\
  R_\mathrm{fdr}, X_\mathrm{fdr}, F_\mathrm{b}, X_\mathrm{xf}, F_\mathrm{mA}, F_\mathrm{mB}, F_\mathrm{mC}, F_\mathrm{mD}, F_\mathrm{el}, P_\mathrm{1e}, P_\mathrm{2e}, Q_\mathrm{1e}, Q_\mathrm{2e}, R_\mathrm{aA}, T''_\mathrm{poA}, e_\mathrm{trqA}, R_\mathrm{aB}, T''_\mathrm{poB}, e_\mathrm{trqB}, R_\mathrm{aC}, T''_\mathrm{poC}, e_\mathrm{trqC}, R_\mathrm{stallD}, K_{P2}, V_\mathrm{c2offD}, V_\mathrm{c2onD} &\ge 0 \\
  M_\mathrm{LTC} &\in \{-1, 0\} \\
  T^\mathrm{step} > 0,\; T^{\min} &< T^{\max} \\
  T^{\min} + T_\mathrm{fixls} &> 1 \\
  0 < V^{\min} &\le V^{\max} \\
  T_\mathrm{fixhs}, T_\mathrm{fixls} &> 0 \\
  F_\mathrm{b} &\le 1 \\
  F_\mathrm{st} &\ge 0 \\
  0 < V_{d2} &< V_{d1} \\
  0 < |p_\mathrm{fel}|, |p_\mathrm{fs}| &\le 1 \\
  F_\mathrm{rcel} &= 1 \quad F_\mathrm{el} > 0 \\
  M_{\mathrm{typ}k} &= 3 \\
  L_{\mathrm{F}k} &> 0 \\
  0 < L'_k &< L_{\mathrm{s}k} \\
  0 < L''_k &\le L'_k \quad T''_{\mathrm{po}k} > 0 \\
  T'_{\mathrm{po}k}, H_k &> 0 \\
  F_{\mathrm{tr1}k} = F_{\mathrm{tr2}k} &= 0 \quad F_{\mathrm{m}k} > 0 \\
  L_\mathrm{FD} &> 0 \\
  0 < p_\mathrm{fD} &\le 1 \\
  X_\mathrm{stallD} &> 0 \\
  T_\mathrm{stallD} &\ge 9999 \quad F_\mathrm{mD} > 0 \\
  N_{P1}, N_{P2}, N_{Q1}, N_{Q2} &> 0 \\
  0 < V_\mathrm{brk}^\ast &< 1 \\
  V_\mathrm{c2offD} &< V_\mathrm{c1offD} \\
  V_\mathrm{c1onD} = V_\mathrm{c1offD},\; V_\mathrm{c2onD} &= V_\mathrm{c2offD} \quad F_\mathrm{mD} > 0 \\
  T_\mathrm{thD} &> 0 \\
  0 < \theta_{1,\mathrm{D}} &< \theta_{2,\mathrm{D}} \\
  F_\mathrm{uvrD} &= 0 \quad F_\mathrm{mD} > 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  m_k &= \begin{cases} 1 & F_{\mathrm{m}k} > 0 \\
  0 & F_{\mathrm{m}k} = 0 \end{cases} \\
  X_{\mathrm{src}k} &= \begin{cases} L''_k & T''_{\mathrm{po}k} > 0 \\
  L'_k & T''_{\mathrm{po}k} = 0 \end{cases} \\
  T_k &= \begin{cases} T''_{\mathrm{po}k} & T''_{\mathrm{po}k} > 0 \\
  10^{-3}\ \text{s} & T''_{\mathrm{po}k} = 0 \end{cases} \\
  \Delta X_k &= m_k(L_{\mathrm{s}k} - L'_k) \\
  \Delta X'_k &= m_k(L'_k - X_{\mathrm{src}k}) \\
  G_{\mathrm{z}k} &= \dfrac{m_k R_{\mathrm{a}k}}{R_{\mathrm{a}k}^2 + X_{\mathrm{src}k}^2} \\
  B_{\mathrm{z}k} &= \dfrac{m_k X_{\mathrm{src}k}}{R_{\mathrm{a}k}^2 + X_{\mathrm{src}k}^2} \\
  G_\mathrm{stallD} &= \dfrac{R_\mathrm{stallD}}{R_\mathrm{stallD}^2 + X_\mathrm{stallD}^2} \\
  B_\mathrm{stallD} &= \dfrac{X_\mathrm{stallD}}{R_\mathrm{stallD}^2 + X_\mathrm{stallD}^2} \\
  k_\mathrm{pfD} &= \dfrac{1}{p_\mathrm{fD}}\sqrt{1 - p_\mathrm{fD}^2} \\
  V_\mathrm{brk}^\ast &= V_\mathrm{brk}\left[1 + L_\mathrm{fadj}(L_\mathrm{FD} - 1)\right] \\
  F_\mathrm{st} &= 1 - F_\mathrm{el} - \sum_k F_{\mathrm{m}k} \\
  P_3 &= 1 - P_\mathrm{1c} - P_\mathrm{2c} \\
  Q_3 &= 1 - Q_\mathrm{1c} - Q_\mathrm{2c} \\
  k_\mathrm{el} &= \dfrac{1}{p_\mathrm{fel}}\sqrt{1 - p_\mathrm{fel}^2} \\
  k_\mathrm{st} &= \dfrac{1}{p_\mathrm{fs}}\sqrt{1 - p_\mathrm{fs}^2} \\
  T_G &= 10^{-3} \\
  V_\mathrm{lo} &= 0.1 \\
  X_\mathrm{t} &= X_\mathrm{xf} T_\mathrm{fixhs}^2
\end{aligned}
```

The index $k$ is the motor, A to D.

## Model Ports

Name   | Port  | Init  | Description
-------|-------|-------|---------------------------------
`bus`  | Bus   | Known | Terminal bus voltage
`freq` | Input | Known | Bus frequency, absolute per unit

## Model Variables

### Internal Variables

#### Differential

Symbol               | Units  | Description                                        | Note
---------------------|--------|----------------------------------------------------|-----
$\omega_\mathrm{A}$  | [p.u.] | Motor A speed deviation                            |
$E'_{r,\mathrm{A}}$  | [p.u.] | Motor A transient voltage, real component          |
$E'_{i,\mathrm{A}}$  | [p.u.] | Motor A transient voltage, imaginary component     |
$E''_{r,\mathrm{A}}$ | [p.u.] | Motor A sub-transient voltage, real component      |
$E''_{i,\mathrm{A}}$ | [p.u.] | Motor A sub-transient voltage, imaginary component |
$\omega_\mathrm{B}$  | [p.u.] | Motor B speed deviation                            |
$E'_{r,\mathrm{B}}$  | [p.u.] | Motor B transient voltage, real component          |
$E'_{i,\mathrm{B}}$  | [p.u.] | Motor B transient voltage, imaginary component     |
$E''_{r,\mathrm{B}}$ | [p.u.] | Motor B sub-transient voltage, real component      |
$E''_{i,\mathrm{B}}$ | [p.u.] | Motor B sub-transient voltage, imaginary component |
$\omega_\mathrm{C}$  | [p.u.] | Motor C speed deviation                            |
$E'_{r,\mathrm{C}}$  | [p.u.] | Motor C transient voltage, real component          |
$E'_{i,\mathrm{C}}$  | [p.u.] | Motor C transient voltage, imaginary component     |
$E''_{r,\mathrm{C}}$ | [p.u.] | Motor C sub-transient voltage, real component      |
$E''_{i,\mathrm{C}}$ | [p.u.] | Motor C sub-transient voltage, imaginary component |
$V_\mathrm{fD}$      | [p.u.] | Motor D filtered voltage                           |
$\theta_\mathrm{D}$  | [p.u.] | Motor D temperature                                |
$f_\Delta$           | [p.u.] | Filtered frequency deviation                       |
$G_\mathrm{el}$      | [p.u.] | Electronic load conductance                        |
$G_\mathrm{s}$       | [p.u.] | Static load conductance                            |
$B_\mathrm{s}$       | [p.u.] | Static load susceptance                            |

#### Algebraic

Symbol             | Units  | Description                                      | Note
-------------------|--------|--------------------------------------------------|------------
$V_{\mathrm{s},r}$ | [p.u.] | Low-side bus voltage, real component             |
$V_{\mathrm{s},i}$ | [p.u.] | Low-side bus voltage, imaginary component        |
$V_{\mathrm{L},r}$ | [p.u.] | Load bus voltage, real component                 |
$V_{\mathrm{L},i}$ | [p.u.] | Load bus voltage, imaginary component            |
$I_{\mathrm{f},r}$ | [p.u.] | Feeder current, real component                   |
$I_{\mathrm{f},i}$ | [p.u.] | Feeder current, imaginary component              |
$I_{r,\mathrm{A}}$ | [p.u.] | Motor A current, real component                  | Motor base
$I_{i,\mathrm{A}}$ | [p.u.] | Motor A current, imaginary component             | Motor base
$I_{r,\mathrm{B}}$ | [p.u.] | Motor B current, real component                  | Motor base
$I_{i,\mathrm{B}}$ | [p.u.] | Motor B current, imaginary component             | Motor base
$I_{r,\mathrm{C}}$ | [p.u.] | Motor C current, real component                  | Motor base
$I_{i,\mathrm{C}}$ | [p.u.] | Motor C current, imaginary component             | Motor base
$G_\mathrm{mD}$    | [p.u.] | Motor D conductance before contactors and relays |
$B_\mathrm{mD}$    | [p.u.] | Motor D susceptance before contactors and relays |
$I_{r,\mathrm{D}}$ | [p.u.] | Motor D current, real component                  | Motor base
$I_{i,\mathrm{D}}$ | [p.u.] | Motor D current, imaginary component             | Motor base
$I_r$              | [p.u.] | Terminal current, real component                 | System base
$I_i$              | [p.u.] | Terminal current, imaginary component            | System base

### External Variables

#### Differential

None.

#### Algebraic

Symbol | Units  | Description                           | Note
-------|--------|---------------------------------------|-------------------
$V_r$  | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$  | [p.u.] | Terminal voltage, imaginary component | Bus input
$f$    | [p.u.] | Bus frequency, absolute per unit      | Signal port `freq`

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`linseg`](../../../../CommonMath.md#linear-segment), [`max`](../../../../CommonMath.md#maximum), [`ramp`](../../../../CommonMath.md#ramp).

```math
\begin{aligned}
  V_\mathrm{L} &= \sqrt{V_{\mathrm{L},r}^2 + V_{\mathrm{L},i}^2} \\
  \omega_0 &= 2\pi f_\mathrm{base} \\
  F_{r,k} &= -\dfrac{1}{T'_{\mathrm{po}k}}(E'_{r,k} + \Delta X_k I_{i,k}) \\
  F_{i,k} &= -\dfrac{1}{T'_{\mathrm{po}k}}(E'_{i,k} - \Delta X_k I_{r,k}) \\
  T_{\mathrm{e}k} &= E''_{r,k} I_{r,k} + E''_{i,k} I_{i,k} \\
  T_{\mathrm{m}k} &= T_{\mathrm{load}k}|1 + \omega_k|^{e_{\mathrm{trq}k}} \\
  V_\mathrm{upD} &= \text{ramp}(V_\mathrm{fD} - V_\mathrm{brk}^\ast) \\
  V_\mathrm{dnD} &= \text{ramp}(V_\mathrm{brk}^\ast - V_\mathrm{fD}) \\
  P_\mathrm{runD} &= (P_{0,\mathrm{D}} + K_{P1} V_\mathrm{upD}^{N_{P1}} + K_{P2} V_\mathrm{dnD}^{N_{P2}})(1 + K_\mathrm{pf}f_\Delta) \\
  Q_\mathrm{runD} &= (Q_{0,\mathrm{D}} + K_{Q1} V_\mathrm{upD}^{N_{Q1}} + K_{Q2} V_\mathrm{dnD}^{N_{Q2}})(1 + K_\mathrm{qf}f_\Delta) \\
  s_\mathrm{stD} &= \text{above}(P_\mathrm{runD};\, G_\mathrm{stallD} V_\mathrm{fD}^2) \\
  K_\mathrm{conD} &= \text{linseg}(V_\mathrm{fD};\, V_\mathrm{c2offD}, V_\mathrm{c1offD}, 1) \\
  K_\mathrm{onD} &= K_\mathrm{conD}\left[1 - \text{linseg}(\theta_\mathrm{D};\, \theta_{1,\mathrm{D}}, \theta_{2,\mathrm{D}}, 1)\right] \\
  F_\mathrm{vl} &= \text{linseg}(V_\mathrm{L};\, V_{d2}, V_{d1}, 1) \\
  V_\mathrm{x} &= \text{max}(V_\mathrm{L},\, V_\mathrm{lo}) \\
  G_\mathrm{L} &= G_\mathrm{el} + G_\mathrm{s} \\
  B_\mathrm{L} &= k_\mathrm{el} G_\mathrm{el} + B_\mathrm{s} \\
  I_{\mathrm{L},r} &= \sum_k W_k I_{r,k} + G_\mathrm{L} V_{\mathrm{L},r} + B_\mathrm{L} V_{\mathrm{L},i} \\
  I_{\mathrm{L},i} &= \sum_k W_k I_{i,k} + G_\mathrm{L} V_{\mathrm{L},i} - B_\mathrm{L} V_{\mathrm{L},r}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{\omega}_\mathrm{A} + \dfrac{1}{2H_\mathrm{A}}(T_\mathrm{eA} - T_\mathrm{mA}) \\
  0 &= -\dot{E}'_{r,\mathrm{A}} + F_{r,\mathrm{A}} - \omega_0 \omega_\mathrm{A} E'_{i,\mathrm{A}} \\
  0 &= -\dot{E}'_{i,\mathrm{A}} + F_{i,\mathrm{A}} + \omega_0 \omega_\mathrm{A} E'_{r,\mathrm{A}} \\
  0 &= -\dot{E}''_{r,\mathrm{A}} + F_{r,\mathrm{A}} + \dfrac{1}{T_\mathrm{A}}(E'_{r,\mathrm{A}} - E''_{r,\mathrm{A}} - \Delta X'_\mathrm{A} I_{i,\mathrm{A}}) - \omega_0 \omega_\mathrm{A} E''_{i,\mathrm{A}} \\
  0 &= -\dot{E}''_{i,\mathrm{A}} + F_{i,\mathrm{A}} + \dfrac{1}{T_\mathrm{A}}(E'_{i,\mathrm{A}} - E''_{i,\mathrm{A}} + \Delta X'_\mathrm{A} I_{r,\mathrm{A}}) + \omega_0 \omega_\mathrm{A} E''_{r,\mathrm{A}} \\
  0 &= -\dot{\omega}_\mathrm{B} + \dfrac{1}{2H_\mathrm{B}}(T_\mathrm{eB} - T_\mathrm{mB}) \\
  0 &= -\dot{E}'_{r,\mathrm{B}} + F_{r,\mathrm{B}} - \omega_0 \omega_\mathrm{B} E'_{i,\mathrm{B}} \\
  0 &= -\dot{E}'_{i,\mathrm{B}} + F_{i,\mathrm{B}} + \omega_0 \omega_\mathrm{B} E'_{r,\mathrm{B}} \\
  0 &= -\dot{E}''_{r,\mathrm{B}} + F_{r,\mathrm{B}} + \dfrac{1}{T_\mathrm{B}}(E'_{r,\mathrm{B}} - E''_{r,\mathrm{B}} - \Delta X'_\mathrm{B} I_{i,\mathrm{B}}) - \omega_0 \omega_\mathrm{B} E''_{i,\mathrm{B}} \\
  0 &= -\dot{E}''_{i,\mathrm{B}} + F_{i,\mathrm{B}} + \dfrac{1}{T_\mathrm{B}}(E'_{i,\mathrm{B}} - E''_{i,\mathrm{B}} + \Delta X'_\mathrm{B} I_{r,\mathrm{B}}) + \omega_0 \omega_\mathrm{B} E''_{r,\mathrm{B}} \\
  0 &= -\dot{\omega}_\mathrm{C} + \dfrac{1}{2H_\mathrm{C}}(T_\mathrm{eC} - T_\mathrm{mC}) \\
  0 &= -\dot{E}'_{r,\mathrm{C}} + F_{r,\mathrm{C}} - \omega_0 \omega_\mathrm{C} E'_{i,\mathrm{C}} \\
  0 &= -\dot{E}'_{i,\mathrm{C}} + F_{i,\mathrm{C}} + \omega_0 \omega_\mathrm{C} E'_{r,\mathrm{C}} \\
  0 &= -\dot{E}''_{r,\mathrm{C}} + F_{r,\mathrm{C}} + \dfrac{1}{T_\mathrm{C}}(E'_{r,\mathrm{C}} - E''_{r,\mathrm{C}} - \Delta X'_\mathrm{C} I_{i,\mathrm{C}}) - \omega_0 \omega_\mathrm{C} E''_{i,\mathrm{C}} \\
  0 &= -\dot{E}''_{i,\mathrm{C}} + F_{i,\mathrm{C}} + \dfrac{1}{T_\mathrm{C}}(E'_{i,\mathrm{C}} - E''_{i,\mathrm{C}} + \Delta X'_\mathrm{C} I_{r,\mathrm{C}}) + \omega_0 \omega_\mathrm{C} E''_{r,\mathrm{C}} \\
  0 &= -\dot{V}_\mathrm{fD} + \dfrac{1}{T_\mathrm{vD}}(V_\mathrm{L} - V_\mathrm{fD}) \\
  0 &= -\dot{\theta}_\mathrm{D} + \dfrac{1}{T_\mathrm{thD}}\left[R_\mathrm{stallD} K_\mathrm{conD}^2 V_\mathrm{fD}^2(G_\mathrm{mD}^2 + B_\mathrm{mD}^2) - \theta_\mathrm{D}\right] \\
  0 &= -\dot{f}_\Delta + \dfrac{1}{T_\mathrm{f}}(f - 1 - f_\Delta) \\
  0 &= -\dot{G}_\mathrm{el} + \dfrac{1}{T_G}\left(\dfrac{F_\mathrm{vl} P_\mathrm{el0}}{V_\mathrm{x}^2} - G_\mathrm{el}\right) \\
  0 &= -\dot{G}_\mathrm{s} + \dfrac{1}{T_G}\left[\dfrac{P_\mathrm{st0}}{V_\mathrm{x}^2}(P_\mathrm{1c}V_\mathrm{x}^{P_\mathrm{1e}} + P_\mathrm{2c}V_\mathrm{x}^{P_\mathrm{2e}} + P_3)(1 + P_\mathrm{frq}(f - 1)) - G_\mathrm{s}\right] \\
  0 &= -\dot{B}_\mathrm{s} + \dfrac{1}{T_G}\left[\dfrac{Q_\mathrm{st0}}{V_\mathrm{x}^2}(Q_\mathrm{1c}V_\mathrm{x}^{Q_\mathrm{1e}} + Q_\mathrm{2c}V_\mathrm{x}^{Q_\mathrm{2e}} + Q_3)(1 + Q_\mathrm{frq}(f - 1)) - B_\mathrm{s}\right]
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_{\mathrm{s},r} + k_\mathrm{t}(V_r - k_\mathrm{base} X_\mathrm{t} I_i) \\
  0 &= -V_{\mathrm{s},i} + k_\mathrm{t}(V_i + k_\mathrm{base} X_\mathrm{t} I_r) \\
  0 &= -V_{\mathrm{L},r} + V_{\mathrm{s},r} - R_\mathrm{f} I_{\mathrm{f},r} + X_\mathrm{f} I_{\mathrm{f},i} \\
  0 &= -V_{\mathrm{L},i} + V_{\mathrm{s},i} - R_\mathrm{f} I_{\mathrm{f},i} - X_\mathrm{f} I_{\mathrm{f},r} \\
  0 &= -I_{\mathrm{f},r} + I_{\mathrm{L},r} - B_\mathrm{f2} V_{\mathrm{L},i} \\
  0 &= -I_{\mathrm{f},i} + I_{\mathrm{L},i} + B_\mathrm{f2} V_{\mathrm{L},r} \\
  0 &= -I_{r,\mathrm{A}} + G_\mathrm{zA}(V_{\mathrm{L},r} - E''_{r,\mathrm{A}}) + B_\mathrm{zA}(V_{\mathrm{L},i} - E''_{i,\mathrm{A}}) \\
  0 &= -I_{i,\mathrm{A}} + G_\mathrm{zA}(V_{\mathrm{L},i} - E''_{i,\mathrm{A}}) - B_\mathrm{zA}(V_{\mathrm{L},r} - E''_{r,\mathrm{A}}) \\
  0 &= -I_{r,\mathrm{B}} + G_\mathrm{zB}(V_{\mathrm{L},r} - E''_{r,\mathrm{B}}) + B_\mathrm{zB}(V_{\mathrm{L},i} - E''_{i,\mathrm{B}}) \\
  0 &= -I_{i,\mathrm{B}} + G_\mathrm{zB}(V_{\mathrm{L},i} - E''_{i,\mathrm{B}}) - B_\mathrm{zB}(V_{\mathrm{L},r} - E''_{r,\mathrm{B}}) \\
  0 &= -I_{r,\mathrm{C}} + G_\mathrm{zC}(V_{\mathrm{L},r} - E''_{r,\mathrm{C}}) + B_\mathrm{zC}(V_{\mathrm{L},i} - E''_{i,\mathrm{C}}) \\
  0 &= -I_{i,\mathrm{C}} + G_\mathrm{zC}(V_{\mathrm{L},i} - E''_{i,\mathrm{C}}) - B_\mathrm{zC}(V_{\mathrm{L},r} - E''_{r,\mathrm{C}}) \\
  0 &= -G_\mathrm{mD} + m_\mathrm{D}\left[(1 - s_\mathrm{stD})\dfrac{P_\mathrm{runD}}{V_\mathrm{fD}^2} + s_\mathrm{stD} G_\mathrm{stallD}\right] \\
  0 &= -B_\mathrm{mD} + m_\mathrm{D}\left[(1 - s_\mathrm{stD})\dfrac{Q_\mathrm{runD}}{V_\mathrm{fD}^2} + s_\mathrm{stD} B_\mathrm{stallD}\right] \\
  0 &= -I_{r,\mathrm{D}} + K_\mathrm{onD}(G_\mathrm{mD} V_{\mathrm{L},r} + B_\mathrm{mD} V_{\mathrm{L},i}) \\
  0 &= -I_{i,\mathrm{D}} + K_\mathrm{onD}(G_\mathrm{mD} V_{\mathrm{L},i} - B_\mathrm{mD} V_{\mathrm{L},r}) \\
  0 &= -k_\mathrm{base} I_r - k_\mathrm{t}\left[I_{\mathrm{f},r} - (B_\mathrm{ss} + B_\mathrm{f1})V_{\mathrm{s},i}\right] \\
  0 &= -k_\mathrm{base} I_i - k_\mathrm{t}\left[I_{\mathrm{f},i} + (B_\mathrm{ss} + B_\mathrm{f1})V_{\mathrm{s},r}\right]
\end{aligned}
```

### External Equations

```math
\begin{aligned}
  \Delta I_r^\mathrm{bus} &+= I_r \\
  \Delta I_i^\mathrm{bus} &+= I_i
\end{aligned}
```

## Initialization

### Initial Values

Symbol              | Units  | JSON         | Description                                                    | Default
--------------------|--------|--------------|----------------------------------------------------------------|--------
$I_r$               | [p.u.] | `ir`         | Initial real terminal current into the bus on system base      |
$I_i$               | [p.u.] | `ii`         | Initial imaginary terminal current into the bus on system base |
                    | -      | `in_service` | Initial service status                                         | `true`
$f$                 | [p.u.] | `freq`       | Bus frequency, absolute per unit                               | 1.0
$\omega_\mathrm{A}$ | [p.u.] | `speed_a`    | Motor A speed deviation                                        |
$\omega_\mathrm{B}$ | [p.u.] | `speed_b`    | Motor B speed deviation                                        |
$\omega_\mathrm{C}$ | [p.u.] | `speed_c`    | Motor C speed deviation                                        |
$B_\mathrm{f}$      | [p.u.] | `bf`         | Total feeder shunt compensation                                |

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
  P_\mathrm{init} &\leftarrow -(V_r I_r + V_i I_i) \\
  k_\mathrm{base} &\leftarrow \begin{cases} S^\mathrm{sys} / S^\mathrm{base} & S^\mathrm{base} > 0 \\ 0.8 / P_\mathrm{init} & S^\mathrm{base} = 0 \\ |S^\mathrm{base}| / P_\mathrm{init} & S^\mathrm{base} < 0 \end{cases} \\
  \omega_0 &\leftarrow 2\pi f_\mathrm{base} \\
  a_k, b_k &\leftarrow \omega_0 T'_{\mathrm{po}k} \omega_k,\ \omega_0 T_k \omega_k \quad k \in \{\text{A}, \text{B}, \text{C}\} \\
  k_{ak}, k_{bk} &\leftarrow \dfrac{\Delta X_k}{1 + a_k^2},\ \dfrac{\Delta X'_k}{1 + b_k^2} \quad k \in \{\text{A}, \text{B}, \text{C}\} \\
  Z_k &\leftarrow R_{\mathrm{a}k} - a_k k_{ak} - b_k k_{bk} + \mathrm{j}(X_{\mathrm{src}k} + k_{ak} + k_{bk}) \quad k \in \{\text{A}, \text{B}, \text{C}\} \\
  B_\mathrm{f1} &\leftarrow F_\mathrm{b} B_\mathrm{f} \\
  V_\mathrm{h} &\leftarrow \sqrt{(V_r - k_\mathrm{base}X_\mathrm{t}I_i)^2 + (V_i + k_\mathrm{base}X_\mathrm{t}I_r)^2} \\
  T^\ast &\leftarrow \dfrac{V^{\min} + V^{\max}}{2V_\mathrm{h}}T_\mathrm{fixhs} + 1 - T_\mathrm{fixls} \\
  T &\leftarrow \begin{cases} \text{clamp}\left(T^{\min} + T^\mathrm{step}\,\text{round}\left(\dfrac{T^\ast - T^{\min}}{T^\mathrm{step}}\right);\, T^{\min}, T^{\max}\right) & M_\mathrm{LTC} = -1 \\ 1 & M_\mathrm{LTC} = 0 \end{cases} \\
  k_\mathrm{t} &\leftarrow \begin{cases} (T + T_\mathrm{fixls} - 1) / T_\mathrm{fixhs} & X_\mathrm{xf} > 0 \\ 1 & X_\mathrm{xf} = 0 \end{cases} \\
  V_{\mathrm{s},r} &\leftarrow k_\mathrm{t}(V_r - k_\mathrm{base} X_\mathrm{t} I_i) \\
  I_{\mathrm{f},i} &\leftarrow -\dfrac{k_\mathrm{base}}{k_\mathrm{t}}I_i - (B_\mathrm{ss} + B_\mathrm{f1})V_{\mathrm{s},r} \\
  V_{\mathrm{s},i} &\leftarrow k_\mathrm{t}(V_i + k_\mathrm{base} X_\mathrm{t} I_r) \\
  I_{\mathrm{f},r} &\leftarrow -\dfrac{k_\mathrm{base}}{k_\mathrm{t}}I_r + (B_\mathrm{ss} + B_\mathrm{f1})V_{\mathrm{s},i} \\
  k_\mathrm{f} &\leftarrow \text{largest value up to 1 with } 0.95 \le V_\mathrm{L} \le V_\mathrm{s} + 0.1 \\
  R_\mathrm{f}, X_\mathrm{f} &\leftarrow k_\mathrm{f} R_\mathrm{fdr}, k_\mathrm{f} X_\mathrm{fdr} \\
  V_{\mathrm{L},i} &\leftarrow V_{\mathrm{s},i} - R_\mathrm{f} I_{\mathrm{f},i} - X_\mathrm{f} I_{\mathrm{f},r} \\
  V_{\mathrm{L},r} &\leftarrow V_{\mathrm{s},r} - R_\mathrm{f} I_{\mathrm{f},r} + X_\mathrm{f} I_{\mathrm{f},i} \\
  I_{r,k} + \mathrm{j}I_{i,k} &\leftarrow \dfrac{1}{Z_k}(V_{\mathrm{L},r} + \mathrm{j}V_{\mathrm{L},i}) \quad k \in \{\text{A}, \text{B}, \text{C}\} \\
  E'_{r,k} + \mathrm{j}E'_{i,k} &\leftarrow k_{ak}(\mathrm{j} - a_k)(I_{r,k} + \mathrm{j}I_{i,k}) \quad k \in \{\text{A}, \text{B}, \text{C}\} \\
  E''_{r,k} + \mathrm{j}E''_{i,k} &\leftarrow E'_{r,k} + \mathrm{j}E'_{i,k} + k_{bk}(\mathrm{j} - b_k)(I_{r,k} + \mathrm{j}I_{i,k}) \quad k \in \{\text{A}, \text{B}, \text{C}\} \\
  V_\mathrm{L} &\leftarrow \sqrt{V_{\mathrm{L},r}^2 + V_{\mathrm{L},i}^2} \\
  V_\mathrm{fD} &\leftarrow V_\mathrm{L} \\
  Q_{0,\mathrm{D}} &\leftarrow k_\mathrm{pfD} L_\mathrm{FD} - K_{Q1}(1 - V_\mathrm{brk}^\ast)^{N_{Q1}} \\
  V_\mathrm{dnD} &\leftarrow \text{ramp}(V_\mathrm{brk}^\ast - V_\mathrm{fD}) \\
  f_\Delta &\leftarrow f - 1 \\
  V_\mathrm{upD} &\leftarrow \text{ramp}(V_\mathrm{fD} - V_\mathrm{brk}^\ast) \\
  Q_\mathrm{runD} &\leftarrow (Q_{0,\mathrm{D}} + K_{Q1} V_\mathrm{upD}^{N_{Q1}} + K_{Q2} V_\mathrm{dnD}^{N_{Q2}})(1 + K_\mathrm{qf}f_\Delta) \\
  P_{0,\mathrm{D}} &\leftarrow \dfrac{L_\mathrm{FD}}{1 + K_\mathrm{pf}f_\Delta} - K_{P1} V_\mathrm{upD}^{N_{P1}} - K_{P2} V_\mathrm{dnD}^{N_{P2}} \\
  P_\mathrm{runD} &\leftarrow (P_{0,\mathrm{D}} + K_{P1} V_\mathrm{upD}^{N_{P1}} + K_{P2} V_\mathrm{dnD}^{N_{P2}})(1 + K_\mathrm{pf}f_\Delta) \\
  s_\mathrm{stD} &\leftarrow \text{above}(P_\mathrm{runD};\, G_\mathrm{stallD} V_\mathrm{fD}^2) \\
  B_\mathrm{mD} &\leftarrow m_\mathrm{D}\left[(1 - s_\mathrm{stD})\dfrac{Q_\mathrm{runD}}{V_\mathrm{fD}^2} + s_\mathrm{stD} B_\mathrm{stallD}\right] \\
  G_\mathrm{mD} &\leftarrow m_\mathrm{D}\left[(1 - s_\mathrm{stD})\dfrac{P_\mathrm{runD}}{V_\mathrm{fD}^2} + s_\mathrm{stD} G_\mathrm{stallD}\right] \\
  K_\mathrm{conD} &\leftarrow \text{linseg}(V_\mathrm{fD};\, V_\mathrm{c2offD}, V_\mathrm{c1offD}, 1) \\
  \theta_\mathrm{D} &\leftarrow R_\mathrm{stallD} K_\mathrm{conD}^2 V_\mathrm{fD}^2(G_\mathrm{mD}^2 + B_\mathrm{mD}^2) \\
  P_\mathrm{L} &\leftarrow V_{\mathrm{L},r} I_{\mathrm{f},r} + V_{\mathrm{L},i} I_{\mathrm{f},i} \\
  P_\mathrm{el0} &\leftarrow F_\mathrm{el}P_\mathrm{L} \\
  F_\mathrm{vl} &\leftarrow \text{linseg}(V_\mathrm{L};\, V_{d2}, V_{d1}, 1) \\
  V_\mathrm{x} &\leftarrow \text{max}(V_\mathrm{L},\, V_\mathrm{lo}) \\
  G_\mathrm{el} &\leftarrow \dfrac{F_\mathrm{vl} P_\mathrm{el0}}{V_\mathrm{x}^2} \\
  P_\mathrm{st0} &\leftarrow \dfrac{F_\mathrm{st}P_\mathrm{L}}{(P_\mathrm{1c}V_\mathrm{x}^{P_\mathrm{1e}} + P_\mathrm{2c}V_\mathrm{x}^{P_\mathrm{2e}} + P_3)(1 + P_\mathrm{frq}f_\Delta)} \\
  G_\mathrm{s} &\leftarrow \dfrac{P_\mathrm{st0}}{V_\mathrm{x}^2}(P_\mathrm{1c}V_\mathrm{x}^{P_\mathrm{1e}} + P_\mathrm{2c}V_\mathrm{x}^{P_\mathrm{2e}} + P_3)(1 + P_\mathrm{frq}(f - 1)) \\
  Q_\mathrm{st0} &\leftarrow k_\mathrm{st}P_\mathrm{st0} \\
  B_\mathrm{s} &\leftarrow \dfrac{Q_\mathrm{st0}}{V_\mathrm{x}^2}(Q_\mathrm{1c}V_\mathrm{x}^{Q_\mathrm{1e}} + Q_\mathrm{2c}V_\mathrm{x}^{Q_\mathrm{2e}} + Q_3)(1 + Q_\mathrm{frq}(f - 1)) \\
  K_\mathrm{onD} &\leftarrow K_\mathrm{conD}\left[1 - \text{linseg}(\theta_\mathrm{D};\, \theta_{1,\mathrm{D}}, \theta_{2,\mathrm{D}}, 1)\right] \\
  I_{r,\mathrm{D}} &\leftarrow K_\mathrm{onD}(G_\mathrm{mD} V_{\mathrm{L},r} + B_\mathrm{mD} V_{\mathrm{L},i}) \\
  I_{i,\mathrm{D}} &\leftarrow K_\mathrm{onD}(G_\mathrm{mD} V_{\mathrm{L},i} - B_\mathrm{mD} V_{\mathrm{L},r}) \\
  B_\mathrm{f2} &\leftarrow (1 - F_\mathrm{b})B_\mathrm{f} \\
  T_{\mathrm{e}k} &\leftarrow E''_{r,k} I_{r,k} + E''_{i,k} I_{i,k} \\
  T_{\mathrm{load}k} &\leftarrow \dfrac{T_{\mathrm{e}k}}{(1 + \omega_k)^{e_{\mathrm{trq}k}}} \quad k \in \{\text{A}, \text{B}, \text{C}\} \\
  W_k &\leftarrow \dfrac{1}{L_{\mathrm{F}k}} F_{\mathrm{m}k} P_\mathrm{L}
\end{aligned}
```

## Monitors

Monitor   | Units  | Description                           | Note
----------|--------|---------------------------------------|--------------------
`ir`      | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`      | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`       | [p.u.] | Active power into the bus             | System base
`q`       | [p.u.] | Reactive power into the bus           | System base
`vload`   | [p.u.] | Load bus voltage magnitude            |
`omega_a` | [p.u.] | Motor A speed deviation               | $\omega_\mathrm{A}$
`omega_b` | [p.u.] | Motor B speed deviation               | $\omega_\mathrm{B}$
`omega_c` | [p.u.] | Motor C speed deviation               | $\omega_\mathrm{C}$
