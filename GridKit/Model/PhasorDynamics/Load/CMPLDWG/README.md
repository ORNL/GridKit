# CMPLDWG

CMPLDWG is the WECC composite load with distributed generation. Four motors, an
electronic load, a static load, and inverter-based generation are connected to a
load bus behind a transformer and a feeder. The model has no motor stalling,
tripping, or tap changing, so it does not show fault-induced delayed voltage
recovery.

## Notes

- The Notes of [CMPLDW](../CMPLDW/README.md) on the load, the feeder, and the
  transformer apply.
- The generation is that of [DGPV](../../Converter/DGPV/README.md) at the load
  bus, the only type that the WECC specification defines.
- The state file gives the net load current. The gross load, the net load plus
  the generation, is divided among the components. With `Mbase` at or below 0
  the net load must be positive.
- With `pflgdg` = 2 the state file gives the generation through `pdg` and `qdg`.
- `Vrec` and `frec` must be 1: all generation reconnects when the voltage or the
  frequency recovers. Partial and permanent cut-out need the memory of the
  lowest value and are not modeled.
- The connected fraction follows the voltage and the frequency through a 1 ms
  lag. The frequency cut-out is evaluated in rad/s.

## Block Diagram

![CMPLDWG load block diagram](../../../../../docs/Figures/PhasorDynamics/CMPLDWG/diagram.png)

Figure 1: CMPLDWG load model. Figure courtesy of the
[WECC CMPLDWG model specification](https://www.wecc.org/sites/default/files/documents/meeting/2024/WECC%20Approved%20CMPLDW%20Model%20with%20DG%20Spec.pdf).

## Model Parameters

Symbol                               | Units     | JSON            | Description                                                                     | Typical Value | Note
-------------------------------------|-----------|-----------------|---------------------------------------------------------------------------------|---------------|------------------------------------------------------------------------------------
$S^\mathrm{base}$                    | [MVA]     | `Mbase`         | Load power base                                                                 | 0.0           | 0 selects the initial active power over 0.8; a negative value is the loading factor
$B_\mathrm{ss}$                      | [p.u.]    | `Bss`           | Substation shunt susceptance                                                    | 0.0           |
$R_\mathrm{fdr}$                     | [p.u.]    | `Rfdr`          | Feeder resistance                                                               | 0.04          |
$X_\mathrm{fdr}$                     | [p.u.]    | `Xfdr`          | Feeder reactance                                                                | 0.04          |
$F_\mathrm{b}$                       | [-]       | `Fb`            | Fraction of the feeder shunt compensation at the substation end                 | 0.75          |
$X_\mathrm{xf}$                      | [p.u.]    | `Xxf`           | Transformer reactance                                                           | 0.08          |
$T_\mathrm{fixhs}$                   | [p.u.]    | `Tfixhs`        | Transformer high-side fixed tap                                                 | 1.0           |
$T_\mathrm{fixls}$                   | [p.u.]    | `Tfixls`        | Transformer low-side fixed tap                                                  | 1.0           |
$M_\mathrm{LTC}$                     | [-]       | `LTC`           | Automatic tap adjustment                                                        | 0             | Must be 0, the tap set at initialization
$T^{\min}$                           | [p.u.]    | `Tmin`          | Minimum variable tap                                                            | 0.9           |
$T^{\max}$                           | [p.u.]    | `Tmax`          | Maximum variable tap                                                            | 1.1           |
$T^\mathrm{step}$                    | [p.u.]    | `step`          | Variable tap step                                                               | 0.00625       |
$V^{\min}$                           | [p.u.]    | `Vmin`          | Minimum low-side bus voltage                                                    | 1.025         |
$V^{\max}$                           | [p.u.]    | `Vmax`          | Maximum low-side bus voltage                                                    | 1.04          |
$F_\mathrm{mA}$                      | [-]       | `FmA`           | Motor A fraction of the active power                                            | 0.2           |
$F_\mathrm{mB}$                      | [-]       | `FmB`           | Motor B fraction of the active power                                            | 0.1           |
$F_\mathrm{mC}$                      | [-]       | `FmC`           | Motor C fraction of the active power                                            | 0.1           |
$F_\mathrm{mD}$                      | [-]       | `FmD`           | Motor D fraction of the active power                                            | 0.2           |
$F_\mathrm{el}$                      | [-]       | `Fel`           | Electronic fraction of the active power                                         | 0.15          |
$p_\mathrm{fel}$                     | [-]       | `PFel`          | Electronic load power factor                                                    | 1.0           | Negative for a leading load
$V_{d1}$                             | [p.u.]    | `Vd1`           | Voltage below which the electronic load decreases                               | 0.7           |
$V_{d2}$                             | [p.u.]    | `Vd2`           | Voltage below which the electronic load is zero                                 | 0.5           |
$F_\mathrm{rcel}$                    | [-]       | `frcel`         | Fraction of the electronic load that recovers from low voltage                  | 1.0           | Must be 1
$p_\mathrm{fs}$                      | [-]       | `PFs`           | Static load power factor                                                        | -0.998        | Negative for a leading load
$P_\mathrm{1e}$                      | [-]       | `P1e`           | Static load exponent of active-power term 1                                     | 2.0           |
$P_\mathrm{1c}$                      | [-]       | `P1c`           | Static load coefficient of active-power term 1                                  | 0.4           |
$P_\mathrm{2e}$                      | [-]       | `P2e`           | Static load exponent of active-power term 2                                     | 1.0           |
$P_\mathrm{2c}$                      | [-]       | `P2c`           | Static load coefficient of active-power term 2                                  | 0.6           |
$P_\mathrm{frq}$                     | [p.u.]    | `Pfrq`          | Static load frequency sensitivity of active power                               | 0.0           |
$Q_\mathrm{1e}$                      | [-]       | `Q1e`           | Static load exponent of reactive-power term 1                                   | 2.0           |
$Q_\mathrm{1c}$                      | [-]       | `Q1c`           | Static load coefficient of reactive-power term 1                                | -0.5          |
$Q_\mathrm{2e}$                      | [-]       | `Q2e`           | Static load exponent of reactive-power term 2                                   | 1.0           |
$Q_\mathrm{2c}$                      | [-]       | `Q2c`           | Static load coefficient of reactive-power term 2                                | 1.5           |
$Q_\mathrm{frq}$                     | [p.u.]    | `Qfrq`          | Static load frequency sensitivity of reactive power                             | -1.0          |
$M_\mathrm{typA}$                    | [-]       | `Mtypa`         | Motor A type                                                                    | 3             | 3 three-phase, 1 single-phase
$M_\mathrm{typB}$                    | [-]       | `Mtypb`         | Motor B type                                                                    | 3             | 3 three-phase, 1 single-phase
$M_\mathrm{typC}$                    | [-]       | `Mtypc`         | Motor C type                                                                    | 3             | 3 three-phase, 1 single-phase
$M_\mathrm{typD}$                    | [-]       | `Mtypd`         | Motor D type                                                                    | 1             | 3 three-phase, 1 single-phase
$L_\mathrm{FA}$                      | [-]       | `LFma`          | Motor A loading factor                                                          | 0.75          | Initial power over rating
$R_\mathrm{aA}, p_\mathrm{fA}$       | [p.u., -] | `Rsa_CompPFa`   | Motor A stator resistance; power factor                                         | 0.04          |
$L_\mathrm{sA}, V_\mathrm{stallA}$   | [p.u.]    | `Lsa_Vstalla`   | Motor A synchronous reactance; stall voltage                                    | 1.8           | Unused for type 1
$L'_\mathrm{A}, R_\mathrm{stallA}$   | [p.u.]    | `Lpa_Rstalla`   | Motor A transient reactance; stall resistance                                   | 0.12          |
$L''_\mathrm{A}, X_\mathrm{stallA}$  | [p.u.]    | `Lppa_Xstalla`  | Motor A sub-transient reactance; stall reactance                                | 0.104         |
$T'_\mathrm{poA}, T_\mathrm{stallA}$ | [s]       | `Tpoa_Tstalla`  | Motor A transient rotor time constant; stall time delay                         | 0.095         | At least 9999 for type 1, no stalling
$T''_\mathrm{poA}, F_\mathrm{rstA}$  | [s, -]    | `Tppoa_Frsta`   | Motor A sub-transient rotor time constant; restarting fraction                  | 0.0021        | 0 selects a single cage; unused for type 1
$H_\mathrm{A}, V_\mathrm{rstA}$      | [s, p.u.] | `Ha_Vrsta`      | Motor A inertia constant; restart voltage                                       | 0.1           | Unused for type 1
$e_\mathrm{trqA}, T_\mathrm{rstA}$   | [-, s]    | `Etrqa_Trsta`   | Motor A torque speed exponent; restart delay                                    | 0.0           | Unused for type 1
$V_\mathrm{tr1A}, F_\mathrm{uvrA}$   | [p.u., -] | `Vtr1a_Fuvra`   | Motor A first trip voltage; fraction with undervoltage relays                   | 0.0           | Unused for type 3, 0 for type 1
$T_\mathrm{tr1A}, V_\mathrm{uv1A}$   | [s, p.u.] | `Ttr1a_Vtr1a`   | Motor A first trip delay; first undervoltage relay voltage                      | 0.0           | Unused
$F_\mathrm{tr1A}, T_\mathrm{uv1A}$   | [-, s]    | `Ftr1a_TTr1a`   | Motor A first trip fraction; first undervoltage relay delay                     | 0.0           | 0 for type 3, unused for type 1
$V_\mathrm{rc1A}, V_\mathrm{uv2A}$   | [p.u.]    | `Vrc1a_Vtr2a`   | Motor A first reconnection voltage; second undervoltage relay voltage           | 0.0           | Unused
$T_\mathrm{rc1A}, T_\mathrm{uv2A}$   | [s]       | `Trc1a_Ttr2a`   | Motor A first reconnection delay; second undervoltage relay delay               | 0.0           | Unused
$V_\mathrm{tr2A}, V_\mathrm{c1offA}$ | [p.u.]    | `Vtr2a_Vc1offa` | Motor A second trip voltage; voltage at which contactors start to open          | 0.0           | Unused for type 3
$T_\mathrm{tr2A}, V_\mathrm{c2offA}$ | [s, p.u.] | `Ttr2a_Vc2offa` | Motor A second trip delay; voltage at which all contactors are open             | 0.0           | Unused for type 3
$F_\mathrm{tr2A}, V_\mathrm{c1onA}$  | [-, p.u.] | `Ftr2a_Vc1ona`  | Motor A second trip fraction; voltage at which all contactors are closed        | 0.0           | 0 for type 3, the opening voltage for type 1
$V_\mathrm{rc2A}, V_\mathrm{c2onA}$  | [p.u.]    | `Vrc2a_Vc2ona`  | Motor A second reconnection voltage; voltage at which contactors start to close | 0.0           | Unused for type 3, the opening voltage for type 1
$T_\mathrm{rc2A}, T_\mathrm{thA}$    | [s]       | `Trc2a_Ttha`    | Motor A second reconnection delay; heating time constant                        | 0.0           | Unused for type 3
$\theta_{1,\mathrm{A}}$              | [p.u.]    | `Th1ta`         | Motor A temperature at which relays start to trip                               | 0.7           | Type 1
$\theta_{2,\mathrm{A}}$              | [p.u.]    | `Th2ta`         | Motor A temperature at which all relays have tripped                            | 1.9           | Type 1
$T_\mathrm{vA}$                      | [s]       | `Tva`           | Motor A voltage measurement time constant                                       | 0.025         | Type 1
$L_\mathrm{FB}$                      | [-]       | `LFmb`          | Motor B loading factor                                                          | 0.75          | Initial power over rating
$R_\mathrm{aB}, p_\mathrm{fB}$       | [p.u., -] | `Rsb_CompPFb`   | Motor B stator resistance; power factor                                         | 0.03          |
$L_\mathrm{sB}, V_\mathrm{stallB}$   | [p.u.]    | `Lsb_Vstallb`   | Motor B synchronous reactance; stall voltage                                    | 1.8           | Unused for type 1
$L'_\mathrm{B}, R_\mathrm{stallB}$   | [p.u.]    | `Lpb_Rstallb`   | Motor B transient reactance; stall resistance                                   | 0.19          |
$L''_\mathrm{B}, X_\mathrm{stallB}$  | [p.u.]    | `Lppb_Xstallb`  | Motor B sub-transient reactance; stall reactance                                | 0.14          |
$T'_\mathrm{poB}, T_\mathrm{stallB}$ | [s]       | `Tpob_Tstallb`  | Motor B transient rotor time constant; stall time delay                         | 0.2           | At least 9999 for type 1, no stalling
$T''_\mathrm{poB}, F_\mathrm{rstB}$  | [s, -]    | `Tppob_Frstb`   | Motor B sub-transient rotor time constant; restarting fraction                  | 0.0026        | 0 selects a single cage; unused for type 1
$H_\mathrm{B}, V_\mathrm{rstB}$      | [s, p.u.] | `Hb_Vrstb`      | Motor B inertia constant; restart voltage                                       | 0.5           | Unused for type 1
$e_\mathrm{trqB}, T_\mathrm{rstB}$   | [-, s]    | `Etrqb_Trstb`   | Motor B torque speed exponent; restart delay                                    | 2.0           | Unused for type 1
$V_\mathrm{tr1B}, F_\mathrm{uvrB}$   | [p.u., -] | `Vtr1b_Fuvrb`   | Motor B first trip voltage; fraction with undervoltage relays                   | 0.0           | Unused for type 3, 0 for type 1
$T_\mathrm{tr1B}, V_\mathrm{uv1B}$   | [s, p.u.] | `Ttr1b_Vtr1b`   | Motor B first trip delay; first undervoltage relay voltage                      | 0.0           | Unused
$F_\mathrm{tr1B}, T_\mathrm{uv1B}$   | [-, s]    | `Ftr1b_TTr1b`   | Motor B first trip fraction; first undervoltage relay delay                     | 0.0           | 0 for type 3, unused for type 1
$V_\mathrm{rc1B}, V_\mathrm{uv2B}$   | [p.u.]    | `Vrc1b_Vtr2b`   | Motor B first reconnection voltage; second undervoltage relay voltage           | 0.0           | Unused
$T_\mathrm{rc1B}, T_\mathrm{uv2B}$   | [s]       | `Trc1b_Ttr2b`   | Motor B first reconnection delay; second undervoltage relay delay               | 0.0           | Unused
$V_\mathrm{tr2B}, V_\mathrm{c1offB}$ | [p.u.]    | `Vtr2b_Vc1offb` | Motor B second trip voltage; voltage at which contactors start to open          | 0.0           | Unused for type 3
$T_\mathrm{tr2B}, V_\mathrm{c2offB}$ | [s, p.u.] | `Ttr2b_Vc2offb` | Motor B second trip delay; voltage at which all contactors are open             | 0.0           | Unused for type 3
$F_\mathrm{tr2B}, V_\mathrm{c1onB}$  | [-, p.u.] | `Ftr2b_Vc1onb`  | Motor B second trip fraction; voltage at which all contactors are closed        | 0.0           | 0 for type 3, the opening voltage for type 1
$V_\mathrm{rc2B}, V_\mathrm{c2onB}$  | [p.u.]    | `Vrc2b_Vc2onb`  | Motor B second reconnection voltage; voltage at which contactors start to close | 0.0           | Unused for type 3, the opening voltage for type 1
$T_\mathrm{rc2B}, T_\mathrm{thB}$    | [s]       | `Trc2b_Tthb`    | Motor B second reconnection delay; heating time constant                        | 0.0           | Unused for type 3
$\theta_{1,\mathrm{B}}$              | [p.u.]    | `Th1tb`         | Motor B temperature at which relays start to trip                               | 0.7           | Type 1
$\theta_{2,\mathrm{B}}$              | [p.u.]    | `Th2tb`         | Motor B temperature at which all relays have tripped                            | 1.9           | Type 1
$T_\mathrm{vB}$                      | [s]       | `Tvb`           | Motor B voltage measurement time constant                                       | 0.025         | Type 1
$L_\mathrm{FC}$                      | [-]       | `LFmc`          | Motor C loading factor                                                          | 0.75          | Initial power over rating
$R_\mathrm{aC}, p_\mathrm{fC}$       | [p.u., -] | `Rsc_CompPFc`   | Motor C stator resistance; power factor                                         | 0.03          |
$L_\mathrm{sC}, V_\mathrm{stallC}$   | [p.u.]    | `Lsc_Vstallc`   | Motor C synchronous reactance; stall voltage                                    | 1.8           | Unused for type 1
$L'_\mathrm{C}, R_\mathrm{stallC}$   | [p.u.]    | `Lpc_Rstallc`   | Motor C transient reactance; stall resistance                                   | 0.19          |
$L''_\mathrm{C}, X_\mathrm{stallC}$  | [p.u.]    | `Lppc_Xstallc`  | Motor C sub-transient reactance; stall reactance                                | 0.14          |
$T'_\mathrm{poC}, T_\mathrm{stallC}$ | [s]       | `Tpoc_Tstallc`  | Motor C transient rotor time constant; stall time delay                         | 0.2           | At least 9999 for type 1, no stalling
$T''_\mathrm{poC}, F_\mathrm{rstC}$  | [s, -]    | `Tppoc_Frstc`   | Motor C sub-transient rotor time constant; restarting fraction                  | 0.0026        | 0 selects a single cage; unused for type 1
$H_\mathrm{C}, V_\mathrm{rstC}$      | [s, p.u.] | `Hc_Vrstc`      | Motor C inertia constant; restart voltage                                       | 0.1           | Unused for type 1
$e_\mathrm{trqC}, T_\mathrm{rstC}$   | [-, s]    | `Etrqc_Trstc`   | Motor C torque speed exponent; restart delay                                    | 2.0           | Unused for type 1
$V_\mathrm{tr1C}, F_\mathrm{uvrC}$   | [p.u., -] | `Vtr1c_Fuvrc`   | Motor C first trip voltage; fraction with undervoltage relays                   | 0.0           | Unused for type 3, 0 for type 1
$T_\mathrm{tr1C}, V_\mathrm{uv1C}$   | [s, p.u.] | `Ttr1c_Vtr1c`   | Motor C first trip delay; first undervoltage relay voltage                      | 0.0           | Unused
$F_\mathrm{tr1C}, T_\mathrm{uv1C}$   | [-, s]    | `Ftr1c_TTr1c`   | Motor C first trip fraction; first undervoltage relay delay                     | 0.0           | 0 for type 3, unused for type 1
$V_\mathrm{rc1C}, V_\mathrm{uv2C}$   | [p.u.]    | `Vrc1c_Vtr2c`   | Motor C first reconnection voltage; second undervoltage relay voltage           | 0.0           | Unused
$T_\mathrm{rc1C}, T_\mathrm{uv2C}$   | [s]       | `Trc1c_Ttr2c`   | Motor C first reconnection delay; second undervoltage relay delay               | 0.0           | Unused
$V_\mathrm{tr2C}, V_\mathrm{c1offC}$ | [p.u.]    | `Vtr2c_Vc1offc` | Motor C second trip voltage; voltage at which contactors start to open          | 0.0           | Unused for type 3
$T_\mathrm{tr2C}, V_\mathrm{c2offC}$ | [s, p.u.] | `Ttr2c_Vc2offc` | Motor C second trip delay; voltage at which all contactors are open             | 0.0           | Unused for type 3
$F_\mathrm{tr2C}, V_\mathrm{c1onC}$  | [-, p.u.] | `Ftr2c_Vc1onc`  | Motor C second trip fraction; voltage at which all contactors are closed        | 0.0           | 0 for type 3, the opening voltage for type 1
$V_\mathrm{rc2C}, V_\mathrm{c2onC}$  | [p.u.]    | `Vrc2c_Vc2onc`  | Motor C second reconnection voltage; voltage at which contactors start to close | 0.0           | Unused for type 3, the opening voltage for type 1
$T_\mathrm{rc2C}, T_\mathrm{thC}$    | [s]       | `Trc2c_Tthc`    | Motor C second reconnection delay; heating time constant                        | 0.0           | Unused for type 3
$\theta_{1,\mathrm{C}}$              | [p.u.]    | `Th1tc`         | Motor C temperature at which relays start to trip                               | 0.7           | Type 1
$\theta_{2,\mathrm{C}}$              | [p.u.]    | `Th2tc`         | Motor C temperature at which all relays have tripped                            | 1.9           | Type 1
$T_\mathrm{vC}$                      | [s]       | `Tvc`           | Motor C voltage measurement time constant                                       | 0.025         | Type 1
$L_\mathrm{FD}$                      | [-]       | `LFmd`          | Motor D loading factor                                                          | 1.0           | Initial power over rating
$R_\mathrm{aD}, p_\mathrm{fD}$       | [p.u., -] | `Rsd_CompPFd`   | Motor D stator resistance; power factor                                         | 0.98          |
$L_\mathrm{sD}, V_\mathrm{stallD}$   | [p.u.]    | `Lsd_Vstalld`   | Motor D synchronous reactance; stall voltage                                    | 0.45          | Unused for type 1
$L'_\mathrm{D}, R_\mathrm{stallD}$   | [p.u.]    | `Lpd_Rstalld`   | Motor D transient reactance; stall resistance                                   | 0.1           |
$L''_\mathrm{D}, X_\mathrm{stallD}$  | [p.u.]    | `Lppd_Xstalld`  | Motor D sub-transient reactance; stall reactance                                | 0.1           |
$T'_\mathrm{poD}, T_\mathrm{stallD}$ | [s]       | `Tpod_Tstalld`  | Motor D transient rotor time constant; stall time delay                         | 9999.0        | At least 9999 for type 1, no stalling
$T''_\mathrm{poD}, F_\mathrm{rstD}$  | [s, -]    | `Tppod_Frstd`   | Motor D sub-transient rotor time constant; restarting fraction                  | 0.2           | 0 selects a single cage; unused for type 1
$H_\mathrm{D}, V_\mathrm{rstD}$      | [s, p.u.] | `Hd_Vrstd`      | Motor D inertia constant; restart voltage                                       | 0.95          | Unused for type 1
$e_\mathrm{trqD}, T_\mathrm{rstD}$   | [-, s]    | `Etrqd_Trstd`   | Motor D torque speed exponent; restart delay                                    | 0.3           | Unused for type 1
$V_\mathrm{tr1D}, F_\mathrm{uvrD}$   | [p.u., -] | `Vtr1d_Fuvrd`   | Motor D first trip voltage; fraction with undervoltage relays                   | 0.0           | Unused for type 3, 0 for type 1
$T_\mathrm{tr1D}, V_\mathrm{uv1D}$   | [s, p.u.] | `Ttr1d_Vtr1d`   | Motor D first trip delay; first undervoltage relay voltage                      | 0.0           | Unused
$F_\mathrm{tr1D}, T_\mathrm{uv1D}$   | [-, s]    | `Ftr1d_TTr1d`   | Motor D first trip fraction; first undervoltage relay delay                     | 0.0           | 0 for type 3, unused for type 1
$V_\mathrm{rc1D}, V_\mathrm{uv2D}$   | [p.u.]    | `Vrc1d_Vtr2d`   | Motor D first reconnection voltage; second undervoltage relay voltage           | 0.0           | Unused
$T_\mathrm{rc1D}, T_\mathrm{uv2D}$   | [s]       | `Trc1d_Ttr2d`   | Motor D first reconnection delay; second undervoltage relay delay               | 0.0           | Unused
$V_\mathrm{tr2D}, V_\mathrm{c1offD}$ | [p.u.]    | `Vtr2d_Vc1offd` | Motor D second trip voltage; voltage at which contactors start to open          | 0.5           | Unused for type 3
$T_\mathrm{tr2D}, V_\mathrm{c2offD}$ | [s, p.u.] | `Ttr2d_Vc2offd` | Motor D second trip delay; voltage at which all contactors are open             | 0.4           | Unused for type 3
$F_\mathrm{tr2D}, V_\mathrm{c1onD}$  | [-, p.u.] | `Ftr2d_Vc1ond`  | Motor D second trip fraction; voltage at which all contactors are closed        | 0.5           | 0 for type 3, the opening voltage for type 1
$V_\mathrm{rc2D}, V_\mathrm{c2onD}$  | [p.u.]    | `Vrc2d_Vc2ond`  | Motor D second reconnection voltage; voltage at which contactors start to close | 0.4           | Unused for type 3, the opening voltage for type 1
$T_\mathrm{rc2D}, T_\mathrm{thD}$    | [s]       | `Trc2d_Tthd`    | Motor D second reconnection delay; heating time constant                        | 15.0          | Unused for type 3
$\theta_{1,\mathrm{D}}$              | [p.u.]    | `Th1td`         | Motor D temperature at which relays start to trip                               | 0.7           | Type 1
$\theta_{2,\mathrm{D}}$              | [p.u.]    | `Th2td`         | Motor D temperature at which all relays have tripped                            | 1.9           | Type 1
$T_\mathrm{vD}$                      | [s]       | `Tvd`           | Motor D voltage measurement time constant                                       | 0.025         | Type 1
$M_\mathrm{dg}$                      | [-]       | `DGtype`        | Generation type                                                                 | 1             | 0 none; 1 inverter-based
$M_P$                                | [-]       | `pflgdg`        | Input method of the generation power                                            | 0             | 0 fraction of the gross load; 1 MW; 2 initial values `pdg` and `qdg`
$P_\mathrm{gdg}$                     | [-, MW]   | `Pgdg`          | Active power of the generation                                                  | 0.0           | Fraction or MW by `pflgdg`; unused for `pflgdg` = 2
$p_\mathrm{fdg}$                     | [-]       | `Pfdg`          | Power factor of the generation                                                  | 1.0           | Negative when reactive power is absorbed; unused for `pflgdg` = 2
$I^{\max}$                           | [p.u.]    | `Imax`          | Apparent current limit                                                          | 1.2           | Per unit of the initial active power of the generation
$V_{t0}$                             | [p.u.]    | `Vt0`           | Voltage below which all generation is cut out                                   | 0.88          |
$V_{t1}$                             | [p.u.]    | `Vt1`           | Voltage below which cut-out starts                                              | 0.9           |
$V_{t2}$                             | [p.u.]    | `Vt2`           | Voltage above which cut-out starts                                              | 1.1           |
$V_{t3}$                             | [p.u.]    | `Vt3`           | Voltage above which all generation is cut out                                   | 1.2           |
$r_V$                                | [-]       | `Vrec`          | Fraction that reconnects after a voltage cut-out                                | 1.0           | Must be 1
$f_{t0}$                             | [Hz]      | `ft0`           | Frequency below which all generation is cut out                                 | 59.5          |
$f_{t1}$                             | [Hz]      | `ft1`           | Frequency below which cut-out starts                                            | 59.7          |
$f_{t2}$                             | [Hz]      | `ft2`           | Frequency above which cut-out starts                                            | 60.3          |
$f_{t3}$                             | [Hz]      | `ft3`           | Frequency above which all generation is cut out                                 | 60.5          |
$r_f$                                | [-]       | `frec`          | Fraction that reconnects after a frequency cut-out                              | 1.0           | Must be 1

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{vA}, T_\mathrm{vB}, T_\mathrm{vC}, T_\mathrm{vD}\} \\
  R_\mathrm{fdr}, X_\mathrm{fdr}, F_\mathrm{b}, X_\mathrm{xf}, F_\mathrm{mA}, F_\mathrm{mB}, F_\mathrm{mC}, F_\mathrm{mD}, F_\mathrm{el}, P_\mathrm{1e}, P_\mathrm{2e}, Q_\mathrm{1e}, Q_\mathrm{2e}, T''_\mathrm{poA}, F_\mathrm{rstA}, e_\mathrm{trqA}, T_\mathrm{rstA}, T''_\mathrm{poB}, F_\mathrm{rstB}, e_\mathrm{trqB}, T_\mathrm{rstB}, T''_\mathrm{poC}, F_\mathrm{rstC}, e_\mathrm{trqC}, T_\mathrm{rstC}, T''_\mathrm{poD}, F_\mathrm{rstD}, e_\mathrm{trqD}, T_\mathrm{rstD} &\ge 0 \\
  M_\mathrm{LTC} &= 0 \\
  T^\mathrm{step} > 0,\; T^{\min} &< T^{\max} \\
  T^{\min} + T_\mathrm{fixls} &> 1 \\
  0 < V^{\min} &\le V^{\max} \\
  T_\mathrm{fixhs}, T_\mathrm{fixls} &> 0 \\
  F_\mathrm{b} &\le 1 \\
  F_\mathrm{st} &\ge 0 \\
  0 < V_{d2} &< V_{d1} \\
  0 < |p_\mathrm{fel}|, |p_\mathrm{fs}| &\le 1 \\
  F_\mathrm{rcel} &= 1 \quad F_\mathrm{el} > 0 \\
  M_{\mathrm{typ}k} &\in \{1, 3\} \\
  L_{\mathrm{F}k} &> 0 \\
  0 < L'_k &< L_{\mathrm{s}k} \quad M_{\mathrm{typ}k} = 3 \\
  0 < L''_k &\le L'_k \quad M_{\mathrm{typ}k} = 3,\; T''_{\mathrm{po}k} > 0 \\
  R_{\mathrm{a}k} \ge 0,\; T'_{\mathrm{po}k}, H_k &> 0 \quad M_{\mathrm{typ}k} = 3 \\
  F_{\mathrm{tr1}k} = F_{\mathrm{tr2}k} &= 0 \quad M_{\mathrm{typ}k} = 3,\; F_{\mathrm{m}k} > 0 \\
  0 < p_{\mathrm{f}k} &\le 1 \quad M_{\mathrm{typ}k} = 1 \\
  R_{\mathrm{stall}k} \ge 0,\; X_{\mathrm{stall}k} &> 0 \quad M_{\mathrm{typ}k} = 1 \\
  0 \le V_{\mathrm{c2off}k} &< V_{\mathrm{c1off}k} \quad M_{\mathrm{typ}k} = 1 \\
  T_{\mathrm{th}k} > 0,\; 0 < \theta_{1,k} &< \theta_{2,k} \quad M_{\mathrm{typ}k} = 1 \\
  T_{\mathrm{stall}k} &\ge 9999 \quad M_{\mathrm{typ}k} = 1,\; F_{\mathrm{m}k} > 0 \\
  F_{\mathrm{uvr}k} &= 0 \quad M_{\mathrm{typ}k} = 1,\; F_{\mathrm{m}k} > 0 \\
  V_{\mathrm{c1on}k} = V_{\mathrm{c1off}k},\; V_{\mathrm{c2on}k} &= V_{\mathrm{c2off}k} \quad M_{\mathrm{typ}k} = 1,\; F_{\mathrm{m}k} > 0 \\
  M_\mathrm{dg} &\in \{0, 1\} \\
  M_P &\in \{0, 1, 2\} \\
  P_\mathrm{gdg} &\ge 0 \\
  P_\mathrm{gdg} &< 1 \quad M_P = 0 \\
  0 < |p_\mathrm{fdg}| &\le 1 \\
  I^{\max} &> 0 \\
  V_{t0} &< V_{t1} < V_{t2} < V_{t3} \\
  r_V &= 1 \\
  f_{t0} &< f_{t1} < f_{t2} < f_{t3} \\
  r_f &= 1
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  m_{3,k} &= \begin{cases} 1 & M_{\mathrm{typ}k} = 3,\; F_{\mathrm{m}k} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  m_{1,k} &= \begin{cases} 1 & M_{\mathrm{typ}k} = 1,\; F_{\mathrm{m}k} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  X_{\mathrm{src}k} &= \begin{cases} L''_k & T''_{\mathrm{po}k} > 0 \\
  L'_k & T''_{\mathrm{po}k} = 0 \end{cases} \\
  T_k &= \begin{cases} T''_{\mathrm{po}k} & T''_{\mathrm{po}k} > 0 \\
  10^{-3}\ \text{s} & T''_{\mathrm{po}k} = 0 \end{cases} \\
  \Delta X_k &= m_{3,k}(L_{\mathrm{s}k} - L'_k) \\
  \Delta X'_k &= m_{3,k}(L'_k - X_{\mathrm{src}k}) \\
  G_{\mathrm{z}k} &= \dfrac{m_{3,k} R_{\mathrm{a}k}}{R_{\mathrm{a}k}^2 + X_{\mathrm{src}k}^2} \\
  B_{\mathrm{z}k} &= \dfrac{m_{3,k} X_{\mathrm{src}k}}{R_{\mathrm{a}k}^2 + X_{\mathrm{src}k}^2} \\
  G_{\mathrm{stall}k} &= \dfrac{R_{\mathrm{stall}k}}{R_{\mathrm{stall}k}^2 + X_{\mathrm{stall}k}^2} \\
  B_{\mathrm{stall}k} &= \dfrac{X_{\mathrm{stall}k}}{R_{\mathrm{stall}k}^2 + X_{\mathrm{stall}k}^2} \\
  k_{\mathrm{pf}k} &= \dfrac{1}{p_{\mathrm{f}k}}\sqrt{1 - p_{\mathrm{f}k}^2} \\
  T_\mathrm{f} &= 0.05 \\
  K_{P2} &= 12 \\
  N_{P2} &= 3.2 \\
  K_{Q1} &= 6 \\
  N_{Q1} &= 2 \\
  K_{Q2} &= 11 \\
  N_{Q2} &= 2.5 \\
  K_\mathrm{pf} &= 1 \\
  K_\mathrm{qf} &= -3.3 \\
  V_\mathrm{brk}^\ast &= 0.86 \\
  F_\mathrm{st} &= 1 - F_\mathrm{el} - \sum_k F_{\mathrm{m}k} \\
  P_3 &= 1 - P_\mathrm{1c} - P_\mathrm{2c} \\
  Q_3 &= 1 - Q_\mathrm{1c} - Q_\mathrm{2c} \\
  k_\mathrm{el} &= \dfrac{1}{p_\mathrm{fel}}\sqrt{1 - p_\mathrm{fel}^2} \\
  k_\mathrm{st} &= \dfrac{1}{p_\mathrm{fs}}\sqrt{1 - p_\mathrm{fs}^2} \\
  T_G &= 10^{-3} \\
  V_\mathrm{lo} &= 0.1 \\
  X_\mathrm{t} &= X_\mathrm{xf} T_\mathrm{fixhs}^2 \\
  k_\mathrm{pdg} &= \dfrac{1}{p_\mathrm{fdg}}\sqrt{1 - p_\mathrm{fdg}^2} \\
  V_T^{\min} &= 0.01 \\
  T_F &= 10^{-3}
\end{aligned}
```

The index $k$ is the motor, A to D. A motor of one type draws no current
through the equations of the other type.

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
$V_\mathrm{fA}$      | [p.u.] | Motor A filtered voltage                           |
$\theta_\mathrm{A}$  | [p.u.] | Motor A temperature                                |
$\omega_\mathrm{B}$  | [p.u.] | Motor B speed deviation                            |
$E'_{r,\mathrm{B}}$  | [p.u.] | Motor B transient voltage, real component          |
$E'_{i,\mathrm{B}}$  | [p.u.] | Motor B transient voltage, imaginary component     |
$E''_{r,\mathrm{B}}$ | [p.u.] | Motor B sub-transient voltage, real component      |
$E''_{i,\mathrm{B}}$ | [p.u.] | Motor B sub-transient voltage, imaginary component |
$V_\mathrm{fB}$      | [p.u.] | Motor B filtered voltage                           |
$\theta_\mathrm{B}$  | [p.u.] | Motor B temperature                                |
$\omega_\mathrm{C}$  | [p.u.] | Motor C speed deviation                            |
$E'_{r,\mathrm{C}}$  | [p.u.] | Motor C transient voltage, real component          |
$E'_{i,\mathrm{C}}$  | [p.u.] | Motor C transient voltage, imaginary component     |
$E''_{r,\mathrm{C}}$ | [p.u.] | Motor C sub-transient voltage, real component      |
$E''_{i,\mathrm{C}}$ | [p.u.] | Motor C sub-transient voltage, imaginary component |
$V_\mathrm{fC}$      | [p.u.] | Motor C filtered voltage                           |
$\theta_\mathrm{C}$  | [p.u.] | Motor C temperature                                |
$\omega_\mathrm{D}$  | [p.u.] | Motor D speed deviation                            |
$E'_{r,\mathrm{D}}$  | [p.u.] | Motor D transient voltage, real component          |
$E'_{i,\mathrm{D}}$  | [p.u.] | Motor D transient voltage, imaginary component     |
$E''_{r,\mathrm{D}}$ | [p.u.] | Motor D sub-transient voltage, real component      |
$E''_{i,\mathrm{D}}$ | [p.u.] | Motor D sub-transient voltage, imaginary component |
$V_\mathrm{fD}$      | [p.u.] | Motor D filtered voltage                           |
$\theta_\mathrm{D}$  | [p.u.] | Motor D temperature                                |
$f_\Delta$           | [p.u.] | Filtered frequency deviation                       |
$G_\mathrm{el}$      | [p.u.] | Electronic load conductance                        |
$G_\mathrm{s}$       | [p.u.] | Static load conductance                            |
$B_\mathrm{s}$       | [p.u.] | Static load susceptance                            |
$F_\mathrm{dg}$      | [-]    | Connected fraction of the generation               |

#### Algebraic

Symbol             | Units  | Description                                      | Note
-------------------|--------|--------------------------------------------------|------------
$V_{\mathrm{s},r}$ | [p.u.] | Low-side bus voltage, real component             |
$V_{\mathrm{s},i}$ | [p.u.] | Low-side bus voltage, imaginary component        |
$V_{\mathrm{L},r}$ | [p.u.] | Load bus voltage, real component                 |
$V_{\mathrm{L},i}$ | [p.u.] | Load bus voltage, imaginary component            |
$I_{\mathrm{f},r}$ | [p.u.] | Feeder current, real component                   |
$I_{\mathrm{f},i}$ | [p.u.] | Feeder current, imaginary component              |
$G_\mathrm{mA}$    | [p.u.] | Motor A conductance before contactors and relays |
$B_\mathrm{mA}$    | [p.u.] | Motor A susceptance before contactors and relays |
$I_{r,\mathrm{A}}$ | [p.u.] | Motor A current, real component                  | Motor base
$I_{i,\mathrm{A}}$ | [p.u.] | Motor A current, imaginary component             | Motor base
$G_\mathrm{mB}$    | [p.u.] | Motor B conductance before contactors and relays |
$B_\mathrm{mB}$    | [p.u.] | Motor B susceptance before contactors and relays |
$I_{r,\mathrm{B}}$ | [p.u.] | Motor B current, real component                  | Motor base
$I_{i,\mathrm{B}}$ | [p.u.] | Motor B current, imaginary component             | Motor base
$G_\mathrm{mC}$    | [p.u.] | Motor C conductance before contactors and relays |
$B_\mathrm{mC}$    | [p.u.] | Motor C susceptance before contactors and relays |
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
  V_{\mathrm{up}k} &= \text{ramp}(V_{\mathrm{f}k} - V_\mathrm{brk}^\ast) \\
  V_{\mathrm{dn}k} &= \text{ramp}(V_\mathrm{brk}^\ast - V_{\mathrm{f}k}) \\
  P_{\mathrm{run}k} &= (P_{0,k} + K_{P2} V_{\mathrm{dn}k}^{N_{P2}})(1 + K_\mathrm{pf}f_\Delta) \\
  Q_{\mathrm{run}k} &= (Q_{0,k} + K_{Q1} V_{\mathrm{up}k}^{N_{Q1}} + K_{Q2} V_{\mathrm{dn}k}^{N_{Q2}})(1 + K_\mathrm{qf}f_\Delta) \\
  s_{\mathrm{st}k} &= \text{above}(P_{\mathrm{run}k};\, G_{\mathrm{stall}k} V_{\mathrm{f}k}^2) \\
  K_{\mathrm{con}k} &= \text{linseg}(V_{\mathrm{f}k};\, V_{\mathrm{c2off}k}, V_{\mathrm{c1off}k}, 1) \\
  K_{\mathrm{on}k} &= K_{\mathrm{con}k}\left[1 - \text{linseg}(\theta_k;\, \theta_{1,k}, \theta_{2,k}, 1)\right] \\
  F_\mathrm{vl} &= \text{linseg}(V_\mathrm{L};\, V_{d2}, V_{d1}, 1) \\
  V_\mathrm{x} &= \text{max}(V_\mathrm{L},\, V_\mathrm{lo}) \\
  G_\mathrm{L} &= G_\mathrm{el} + G_\mathrm{s} \\
  B_\mathrm{L} &= k_\mathrm{el} G_\mathrm{el} + B_\mathrm{s} \\
  V_D &= \text{max}(V_\mathrm{L}, V_T^{\min}) \\
  F_V &= \text{linseg}(V_\mathrm{L};\, V_{t0}, V_{t1}, 1)\left[1 - \text{linseg}(V_\mathrm{L};\, V_{t2}, V_{t3}, 1)\right] \\
  F_f &= \text{linseg}(\omega_0 f;\, 2\pi f_{t0}, 2\pi f_{t1}, 1)\left[1 - \text{linseg}(\omega_0 f;\, 2\pi f_{t2}, 2\pi f_{t3}, 1)\right] \\
  k_I &= \dfrac{I^{\max}}{\sqrt{(I^{\max})^2 + \text{ramp}\left(\dfrac{1 + k_\mathrm{dg}^2}{V_D^2} - (I^{\max})^2\right)}} \\
  G_\mathrm{dg} &= \dfrac{1}{V_D^2}F_\mathrm{dg} k_I P_\mathrm{dg} \\
  I_{\mathrm{L},r} &= \sum_k W_k I_{r,k} + G_\mathrm{L} V_{\mathrm{L},r} + B_\mathrm{L} V_{\mathrm{L},i} - G_\mathrm{dg}(V_{\mathrm{L},r} + k_\mathrm{dg} V_{\mathrm{L},i}) \\
  I_{\mathrm{L},i} &= \sum_k W_k I_{i,k} + G_\mathrm{L} V_{\mathrm{L},i} - B_\mathrm{L} V_{\mathrm{L},r} - G_\mathrm{dg}(V_{\mathrm{L},i} - k_\mathrm{dg} V_{\mathrm{L},r})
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
  0 &= -\dot{V}_\mathrm{fA} + \dfrac{1}{T_\mathrm{vA}}(V_\mathrm{L} - V_\mathrm{fA}) \\
  0 &= -\dot{\theta}_\mathrm{A} + \dfrac{1}{T_\mathrm{thA}}\left[R_\mathrm{stallA} K_\mathrm{conA}^2 V_\mathrm{fA}^2(G_\mathrm{mA}^2 + B_\mathrm{mA}^2) - \theta_\mathrm{A}\right] \\
  0 &= -\dot{\omega}_\mathrm{B} + \dfrac{1}{2H_\mathrm{B}}(T_\mathrm{eB} - T_\mathrm{mB}) \\
  0 &= -\dot{E}'_{r,\mathrm{B}} + F_{r,\mathrm{B}} - \omega_0 \omega_\mathrm{B} E'_{i,\mathrm{B}} \\
  0 &= -\dot{E}'_{i,\mathrm{B}} + F_{i,\mathrm{B}} + \omega_0 \omega_\mathrm{B} E'_{r,\mathrm{B}} \\
  0 &= -\dot{E}''_{r,\mathrm{B}} + F_{r,\mathrm{B}} + \dfrac{1}{T_\mathrm{B}}(E'_{r,\mathrm{B}} - E''_{r,\mathrm{B}} - \Delta X'_\mathrm{B} I_{i,\mathrm{B}}) - \omega_0 \omega_\mathrm{B} E''_{i,\mathrm{B}} \\
  0 &= -\dot{E}''_{i,\mathrm{B}} + F_{i,\mathrm{B}} + \dfrac{1}{T_\mathrm{B}}(E'_{i,\mathrm{B}} - E''_{i,\mathrm{B}} + \Delta X'_\mathrm{B} I_{r,\mathrm{B}}) + \omega_0 \omega_\mathrm{B} E''_{r,\mathrm{B}} \\
  0 &= -\dot{V}_\mathrm{fB} + \dfrac{1}{T_\mathrm{vB}}(V_\mathrm{L} - V_\mathrm{fB}) \\
  0 &= -\dot{\theta}_\mathrm{B} + \dfrac{1}{T_\mathrm{thB}}\left[R_\mathrm{stallB} K_\mathrm{conB}^2 V_\mathrm{fB}^2(G_\mathrm{mB}^2 + B_\mathrm{mB}^2) - \theta_\mathrm{B}\right] \\
  0 &= -\dot{\omega}_\mathrm{C} + \dfrac{1}{2H_\mathrm{C}}(T_\mathrm{eC} - T_\mathrm{mC}) \\
  0 &= -\dot{E}'_{r,\mathrm{C}} + F_{r,\mathrm{C}} - \omega_0 \omega_\mathrm{C} E'_{i,\mathrm{C}} \\
  0 &= -\dot{E}'_{i,\mathrm{C}} + F_{i,\mathrm{C}} + \omega_0 \omega_\mathrm{C} E'_{r,\mathrm{C}} \\
  0 &= -\dot{E}''_{r,\mathrm{C}} + F_{r,\mathrm{C}} + \dfrac{1}{T_\mathrm{C}}(E'_{r,\mathrm{C}} - E''_{r,\mathrm{C}} - \Delta X'_\mathrm{C} I_{i,\mathrm{C}}) - \omega_0 \omega_\mathrm{C} E''_{i,\mathrm{C}} \\
  0 &= -\dot{E}''_{i,\mathrm{C}} + F_{i,\mathrm{C}} + \dfrac{1}{T_\mathrm{C}}(E'_{i,\mathrm{C}} - E''_{i,\mathrm{C}} + \Delta X'_\mathrm{C} I_{r,\mathrm{C}}) + \omega_0 \omega_\mathrm{C} E''_{r,\mathrm{C}} \\
  0 &= -\dot{V}_\mathrm{fC} + \dfrac{1}{T_\mathrm{vC}}(V_\mathrm{L} - V_\mathrm{fC}) \\
  0 &= -\dot{\theta}_\mathrm{C} + \dfrac{1}{T_\mathrm{thC}}\left[R_\mathrm{stallC} K_\mathrm{conC}^2 V_\mathrm{fC}^2(G_\mathrm{mC}^2 + B_\mathrm{mC}^2) - \theta_\mathrm{C}\right] \\
  0 &= -\dot{\omega}_\mathrm{D} + \dfrac{1}{2H_\mathrm{D}}(T_\mathrm{eD} - T_\mathrm{mD}) \\
  0 &= -\dot{E}'_{r,\mathrm{D}} + F_{r,\mathrm{D}} - \omega_0 \omega_\mathrm{D} E'_{i,\mathrm{D}} \\
  0 &= -\dot{E}'_{i,\mathrm{D}} + F_{i,\mathrm{D}} + \omega_0 \omega_\mathrm{D} E'_{r,\mathrm{D}} \\
  0 &= -\dot{E}''_{r,\mathrm{D}} + F_{r,\mathrm{D}} + \dfrac{1}{T_\mathrm{D}}(E'_{r,\mathrm{D}} - E''_{r,\mathrm{D}} - \Delta X'_\mathrm{D} I_{i,\mathrm{D}}) - \omega_0 \omega_\mathrm{D} E''_{i,\mathrm{D}} \\
  0 &= -\dot{E}''_{i,\mathrm{D}} + F_{i,\mathrm{D}} + \dfrac{1}{T_\mathrm{D}}(E'_{i,\mathrm{D}} - E''_{i,\mathrm{D}} + \Delta X'_\mathrm{D} I_{r,\mathrm{D}}) + \omega_0 \omega_\mathrm{D} E''_{r,\mathrm{D}} \\
  0 &= -\dot{V}_\mathrm{fD} + \dfrac{1}{T_\mathrm{vD}}(V_\mathrm{L} - V_\mathrm{fD}) \\
  0 &= -\dot{\theta}_\mathrm{D} + \dfrac{1}{T_\mathrm{thD}}\left[R_\mathrm{stallD} K_\mathrm{conD}^2 V_\mathrm{fD}^2(G_\mathrm{mD}^2 + B_\mathrm{mD}^2) - \theta_\mathrm{D}\right] \\
  0 &= -\dot{f}_\Delta + \dfrac{1}{T_\mathrm{f}}(f - 1 - f_\Delta) \\
  0 &= -\dot{G}_\mathrm{el} + \dfrac{1}{T_G}\left(\dfrac{F_\mathrm{vl} P_\mathrm{el0}}{V_\mathrm{x}^2} - G_\mathrm{el}\right) \\
  0 &= -\dot{G}_\mathrm{s} + \dfrac{1}{T_G}\left[\dfrac{P_\mathrm{st0}}{V_\mathrm{x}^2}(P_\mathrm{1c}V_\mathrm{x}^{P_\mathrm{1e}} + P_\mathrm{2c}V_\mathrm{x}^{P_\mathrm{2e}} + P_3)(1 + P_\mathrm{frq}(f - 1)) - G_\mathrm{s}\right] \\
  0 &= -\dot{B}_\mathrm{s} + \dfrac{1}{T_G}\left[\dfrac{Q_\mathrm{st0}}{V_\mathrm{x}^2}(Q_\mathrm{1c}V_\mathrm{x}^{Q_\mathrm{1e}} + Q_\mathrm{2c}V_\mathrm{x}^{Q_\mathrm{2e}} + Q_3)(1 + Q_\mathrm{frq}(f - 1)) - B_\mathrm{s}\right] \\
  0 &= -\dot{F}_\mathrm{dg} + \dfrac{1}{T_F}(F_V F_f - F_\mathrm{dg})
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
  0 &= -G_\mathrm{mA} + m_{1,\mathrm{A}}\left[(1 - s_\mathrm{stA})\dfrac{P_\mathrm{runA}}{V_\mathrm{fA}^2} + s_\mathrm{stA} G_\mathrm{stallA}\right] \\
  0 &= -B_\mathrm{mA} + m_{1,\mathrm{A}}\left[(1 - s_\mathrm{stA})\dfrac{Q_\mathrm{runA}}{V_\mathrm{fA}^2} + s_\mathrm{stA} B_\mathrm{stallA}\right] \\
  0 &= -I_{r,\mathrm{A}} + G_\mathrm{zA}(V_{\mathrm{L},r} - E''_{r,\mathrm{A}}) + B_\mathrm{zA}(V_{\mathrm{L},i} - E''_{i,\mathrm{A}}) + K_\mathrm{onA}(G_\mathrm{mA} V_{\mathrm{L},r} + B_\mathrm{mA} V_{\mathrm{L},i}) \\
  0 &= -I_{i,\mathrm{A}} + G_\mathrm{zA}(V_{\mathrm{L},i} - E''_{i,\mathrm{A}}) - B_\mathrm{zA}(V_{\mathrm{L},r} - E''_{r,\mathrm{A}}) + K_\mathrm{onA}(G_\mathrm{mA} V_{\mathrm{L},i} - B_\mathrm{mA} V_{\mathrm{L},r}) \\
  0 &= -G_\mathrm{mB} + m_{1,\mathrm{B}}\left[(1 - s_\mathrm{stB})\dfrac{P_\mathrm{runB}}{V_\mathrm{fB}^2} + s_\mathrm{stB} G_\mathrm{stallB}\right] \\
  0 &= -B_\mathrm{mB} + m_{1,\mathrm{B}}\left[(1 - s_\mathrm{stB})\dfrac{Q_\mathrm{runB}}{V_\mathrm{fB}^2} + s_\mathrm{stB} B_\mathrm{stallB}\right] \\
  0 &= -I_{r,\mathrm{B}} + G_\mathrm{zB}(V_{\mathrm{L},r} - E''_{r,\mathrm{B}}) + B_\mathrm{zB}(V_{\mathrm{L},i} - E''_{i,\mathrm{B}}) + K_\mathrm{onB}(G_\mathrm{mB} V_{\mathrm{L},r} + B_\mathrm{mB} V_{\mathrm{L},i}) \\
  0 &= -I_{i,\mathrm{B}} + G_\mathrm{zB}(V_{\mathrm{L},i} - E''_{i,\mathrm{B}}) - B_\mathrm{zB}(V_{\mathrm{L},r} - E''_{r,\mathrm{B}}) + K_\mathrm{onB}(G_\mathrm{mB} V_{\mathrm{L},i} - B_\mathrm{mB} V_{\mathrm{L},r}) \\
  0 &= -G_\mathrm{mC} + m_{1,\mathrm{C}}\left[(1 - s_\mathrm{stC})\dfrac{P_\mathrm{runC}}{V_\mathrm{fC}^2} + s_\mathrm{stC} G_\mathrm{stallC}\right] \\
  0 &= -B_\mathrm{mC} + m_{1,\mathrm{C}}\left[(1 - s_\mathrm{stC})\dfrac{Q_\mathrm{runC}}{V_\mathrm{fC}^2} + s_\mathrm{stC} B_\mathrm{stallC}\right] \\
  0 &= -I_{r,\mathrm{C}} + G_\mathrm{zC}(V_{\mathrm{L},r} - E''_{r,\mathrm{C}}) + B_\mathrm{zC}(V_{\mathrm{L},i} - E''_{i,\mathrm{C}}) + K_\mathrm{onC}(G_\mathrm{mC} V_{\mathrm{L},r} + B_\mathrm{mC} V_{\mathrm{L},i}) \\
  0 &= -I_{i,\mathrm{C}} + G_\mathrm{zC}(V_{\mathrm{L},i} - E''_{i,\mathrm{C}}) - B_\mathrm{zC}(V_{\mathrm{L},r} - E''_{r,\mathrm{C}}) + K_\mathrm{onC}(G_\mathrm{mC} V_{\mathrm{L},i} - B_\mathrm{mC} V_{\mathrm{L},r}) \\
  0 &= -G_\mathrm{mD} + m_{1,\mathrm{D}}\left[(1 - s_\mathrm{stD})\dfrac{P_\mathrm{runD}}{V_\mathrm{fD}^2} + s_\mathrm{stD} G_\mathrm{stallD}\right] \\
  0 &= -B_\mathrm{mD} + m_{1,\mathrm{D}}\left[(1 - s_\mathrm{stD})\dfrac{Q_\mathrm{runD}}{V_\mathrm{fD}^2} + s_\mathrm{stD} B_\mathrm{stallD}\right] \\
  0 &= -I_{r,\mathrm{D}} + G_\mathrm{zD}(V_{\mathrm{L},r} - E''_{r,\mathrm{D}}) + B_\mathrm{zD}(V_{\mathrm{L},i} - E''_{i,\mathrm{D}}) + K_\mathrm{onD}(G_\mathrm{mD} V_{\mathrm{L},r} + B_\mathrm{mD} V_{\mathrm{L},i}) \\
  0 &= -I_{i,\mathrm{D}} + G_\mathrm{zD}(V_{\mathrm{L},i} - E''_{i,\mathrm{D}}) - B_\mathrm{zD}(V_{\mathrm{L},r} - E''_{r,\mathrm{D}}) + K_\mathrm{onD}(G_\mathrm{mD} V_{\mathrm{L},i} - B_\mathrm{mD} V_{\mathrm{L},r}) \\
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

Symbol                        | Units  | JSON         | Description                                                    | Default
------------------------------|--------|--------------|----------------------------------------------------------------|--------
$I_r$                         | [p.u.] | `ir`         | Initial real terminal current into the bus on system base      |
$I_i$                         | [p.u.] | `ii`         | Initial imaginary terminal current into the bus on system base |
                              | -      | `in_service` | Initial service status                                         | `true`
$f$                           | [p.u.] | `freq`       | Bus frequency, absolute per unit                               | 1.0
$\omega_\mathrm{A}$           | [p.u.] | `speed_a`    | Motor A speed deviation                                        |
$\omega_\mathrm{B}$           | [p.u.] | `speed_b`    | Motor B speed deviation                                        |
$\omega_\mathrm{C}$           | [p.u.] | `speed_c`    | Motor C speed deviation                                        |
$\omega_\mathrm{D}$           | [p.u.] | `speed_d`    | Motor D speed deviation                                        |
$B_\mathrm{f}$                | [p.u.] | `bf`         | Total feeder shunt compensation                                |
$P_\mathrm{dg}^\mathrm{init}$ | [p.u.] | `pdg`        | Active power of the generation with `pflgdg` = 2               | 0.0
$Q_\mathrm{dg}^\mathrm{init}$ | [p.u.] | `qdg`        | Reactive power of the generation with `pflgdg` = 2             | 0.0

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
  Q_{0,k} &\leftarrow k_{\mathrm{pf}k} L_{\mathrm{F}k} - K_{Q1}(1 - V_\mathrm{brk}^\ast)^{N_{Q1}} \quad m_{1,k} = 1 \\
  B_\mathrm{f1} &\leftarrow F_\mathrm{b} B_\mathrm{f} \\
  V_\mathrm{h} &\leftarrow \sqrt{(V_r - k_\mathrm{base}X_\mathrm{t}I_i)^2 + (V_i + k_\mathrm{base}X_\mathrm{t}I_r)^2} \\
  T^\ast &\leftarrow \dfrac{V^{\min} + V^{\max}}{2V_\mathrm{h}}T_\mathrm{fixhs} + 1 - T_\mathrm{fixls} \\
  T &\leftarrow \text{clamp}\left(T^{\min} + T^\mathrm{step}\,\text{round}\left(\dfrac{T^\ast - T^{\min}}{T^\mathrm{step}}\right);\, T^{\min}, T^{\max}\right) \\
  k_\mathrm{t} &\leftarrow \begin{cases} (T + T_\mathrm{fixls} - 1) / T_\mathrm{fixhs} & X_\mathrm{xf} > 0 \\ 1 & X_\mathrm{xf} = 0 \end{cases} \\
  V_{\mathrm{s},r} &\leftarrow k_\mathrm{t}(V_r - k_\mathrm{base} X_\mathrm{t} I_i) \\
  I_{\mathrm{f},i} &\leftarrow -\dfrac{k_\mathrm{base}}{k_\mathrm{t}}I_i - (B_\mathrm{ss} + B_\mathrm{f1})V_{\mathrm{s},r} \\
  V_{\mathrm{s},i} &\leftarrow k_\mathrm{t}(V_i + k_\mathrm{base} X_\mathrm{t} I_r) \\
  I_{\mathrm{f},r} &\leftarrow -\dfrac{k_\mathrm{base}}{k_\mathrm{t}}I_r + (B_\mathrm{ss} + B_\mathrm{f1})V_{\mathrm{s},i} \\
  k_\mathrm{f} &\leftarrow \text{largest value up to 1 with } 0.95 \le V_\mathrm{L} \le V_\mathrm{s} + 0.1 \\
  R_\mathrm{f}, X_\mathrm{f} &\leftarrow k_\mathrm{f} R_\mathrm{fdr}, k_\mathrm{f} X_\mathrm{fdr} \\
  V_{\mathrm{L},i} &\leftarrow V_{\mathrm{s},i} - R_\mathrm{f} I_{\mathrm{f},i} - X_\mathrm{f} I_{\mathrm{f},r} \\
  V_{\mathrm{L},r} &\leftarrow V_{\mathrm{s},r} - R_\mathrm{f} I_{\mathrm{f},r} + X_\mathrm{f} I_{\mathrm{f},i} \\
  V_\mathrm{L} &\leftarrow \sqrt{V_{\mathrm{L},r}^2 + V_{\mathrm{L},i}^2} \\
  V_\mathrm{fA} &\leftarrow V_\mathrm{L} \\
  V_{\mathrm{dn}k} &\leftarrow \text{ramp}(V_\mathrm{brk}^\ast - V_{\mathrm{f}k}) \\
  f_\Delta &\leftarrow f - 1 \\
  V_{\mathrm{up}k} &\leftarrow \text{ramp}(V_{\mathrm{f}k} - V_\mathrm{brk}^\ast) \\
  Q_{\mathrm{run}k} &\leftarrow (Q_{0,k} + K_{Q1} V_{\mathrm{up}k}^{N_{Q1}} + K_{Q2} V_{\mathrm{dn}k}^{N_{Q2}})(1 + K_\mathrm{qf}f_\Delta) \\
  P_{0,k} &\leftarrow \dfrac{L_{\mathrm{F}k}}{1 + K_\mathrm{pf}f_\Delta} - K_{P2} V_{\mathrm{dn}k}^{N_{P2}} \quad m_{1,k} = 1 \\
  P_{\mathrm{run}k} &\leftarrow (P_{0,k} + K_{P2} V_{\mathrm{dn}k}^{N_{P2}})(1 + K_\mathrm{pf}f_\Delta) \\
  s_{\mathrm{st}k} &\leftarrow \text{above}(P_{\mathrm{run}k};\, G_{\mathrm{stall}k} V_{\mathrm{f}k}^2) \\
  B_\mathrm{mA} &\leftarrow m_{1,\mathrm{A}}\left[(1 - s_\mathrm{stA})\dfrac{Q_\mathrm{runA}}{V_\mathrm{fA}^2} + s_\mathrm{stA} B_\mathrm{stallA}\right] \\
  G_\mathrm{mA} &\leftarrow m_{1,\mathrm{A}}\left[(1 - s_\mathrm{stA})\dfrac{P_\mathrm{runA}}{V_\mathrm{fA}^2} + s_\mathrm{stA} G_\mathrm{stallA}\right] \\
  K_{\mathrm{con}k} &\leftarrow \text{linseg}(V_{\mathrm{f}k};\, V_{\mathrm{c2off}k}, V_{\mathrm{c1off}k}, 1) \\
  \theta_\mathrm{A} &\leftarrow R_\mathrm{stallA} K_\mathrm{conA}^2 V_\mathrm{fA}^2(G_\mathrm{mA}^2 + B_\mathrm{mA}^2) \\
  K_{\mathrm{on}k} &\leftarrow K_{\mathrm{con}k}\left[1 - \text{linseg}(\theta_k;\, \theta_{1,k}, \theta_{2,k}, 1)\right] \\
  \omega_0 &\leftarrow 2\pi f_\mathrm{base} \\
  a_k, b_k &\leftarrow \omega_0 T'_{\mathrm{po}k} \omega_k,\ \omega_0 T_k \omega_k \quad m_{3,k} = 1 \\
  k_{ak}, k_{bk} &\leftarrow \dfrac{\Delta X_k}{1 + a_k^2},\ \dfrac{\Delta X'_k}{1 + b_k^2} \quad m_{3,k} = 1 \\
  R_{\mathrm{z}k} &\leftarrow R_{\mathrm{a}k} - a_k k_{ak} - b_k k_{bk} \quad m_{3,k} = 1 \\
  X_{\mathrm{z}k} &\leftarrow X_{\mathrm{src}k} + k_{ak} + k_{bk} \quad m_{3,k} = 1 \\
  I_{r,k} &\leftarrow \dfrac{1}{R_{\mathrm{z}k}^2 + X_{\mathrm{z}k}^2}(R_{\mathrm{z}k} V_{\mathrm{L},r} + X_{\mathrm{z}k} V_{\mathrm{L},i}) \quad m_{3,k} = 1 \\
  I_{i,k} &\leftarrow \dfrac{1}{R_{\mathrm{z}k}^2 + X_{\mathrm{z}k}^2}(R_{\mathrm{z}k} V_{\mathrm{L},i} - X_{\mathrm{z}k} V_{\mathrm{L},r}) \quad m_{3,k} = 1 \\
  E'_{r,k} &\leftarrow -k_{ak}(a_k I_{r,k} + I_{i,k}) \quad m_{3,k} = 1 \\
  E'_{i,k} &\leftarrow k_{ak}(I_{r,k} - a_k I_{i,k}) \quad m_{3,k} = 1 \\
  E''_{r,k} &\leftarrow E'_{r,k} - k_{bk}(b_k I_{r,k} + I_{i,k}) \quad m_{3,k} = 1 \\
  E''_{i,k} &\leftarrow E'_{i,k} + k_{bk}(I_{r,k} - b_k I_{i,k}) \quad m_{3,k} = 1 \\
  V_\mathrm{fB} &\leftarrow V_\mathrm{L} \\
  B_\mathrm{mB} &\leftarrow m_{1,\mathrm{B}}\left[(1 - s_\mathrm{stB})\dfrac{Q_\mathrm{runB}}{V_\mathrm{fB}^2} + s_\mathrm{stB} B_\mathrm{stallB}\right] \\
  G_\mathrm{mB} &\leftarrow m_{1,\mathrm{B}}\left[(1 - s_\mathrm{stB})\dfrac{P_\mathrm{runB}}{V_\mathrm{fB}^2} + s_\mathrm{stB} G_\mathrm{stallB}\right] \\
  \theta_\mathrm{B} &\leftarrow R_\mathrm{stallB} K_\mathrm{conB}^2 V_\mathrm{fB}^2(G_\mathrm{mB}^2 + B_\mathrm{mB}^2) \\
  V_\mathrm{fC} &\leftarrow V_\mathrm{L} \\
  B_\mathrm{mC} &\leftarrow m_{1,\mathrm{C}}\left[(1 - s_\mathrm{stC})\dfrac{Q_\mathrm{runC}}{V_\mathrm{fC}^2} + s_\mathrm{stC} B_\mathrm{stallC}\right] \\
  G_\mathrm{mC} &\leftarrow m_{1,\mathrm{C}}\left[(1 - s_\mathrm{stC})\dfrac{P_\mathrm{runC}}{V_\mathrm{fC}^2} + s_\mathrm{stC} G_\mathrm{stallC}\right] \\
  \theta_\mathrm{C} &\leftarrow R_\mathrm{stallC} K_\mathrm{conC}^2 V_\mathrm{fC}^2(G_\mathrm{mC}^2 + B_\mathrm{mC}^2) \\
  V_\mathrm{fD} &\leftarrow V_\mathrm{L} \\
  B_\mathrm{mD} &\leftarrow m_{1,\mathrm{D}}\left[(1 - s_\mathrm{stD})\dfrac{Q_\mathrm{runD}}{V_\mathrm{fD}^2} + s_\mathrm{stD} B_\mathrm{stallD}\right] \\
  G_\mathrm{mD} &\leftarrow m_{1,\mathrm{D}}\left[(1 - s_\mathrm{stD})\dfrac{P_\mathrm{runD}}{V_\mathrm{fD}^2} + s_\mathrm{stD} G_\mathrm{stallD}\right] \\
  \theta_\mathrm{D} &\leftarrow R_\mathrm{stallD} K_\mathrm{conD}^2 V_\mathrm{fD}^2(G_\mathrm{mD}^2 + B_\mathrm{mD}^2) \\
  P_\mathrm{net} &\leftarrow V_{\mathrm{L},r} I_{\mathrm{f},r} + V_{\mathrm{L},i} I_{\mathrm{f},i} \\
  P_\mathrm{dg} &\leftarrow M_\mathrm{dg}\begin{cases} \dfrac{P_\mathrm{gdg}}{1 - P_\mathrm{gdg}}P_\mathrm{net} & M_P = 0 \\ \dfrac{k_\mathrm{base}}{S^\mathrm{sys}}P_\mathrm{gdg} & M_P = 1 \\ k_\mathrm{base}P_\mathrm{dg}^\mathrm{init} & M_P = 2 \end{cases} \\
  k_\mathrm{dg} &\leftarrow \begin{cases} k_\mathrm{pdg} & M_P < 2 \\ \dfrac{Q_\mathrm{dg}^\mathrm{init}}{P_\mathrm{dg}^\mathrm{init}} & M_P = 2,\; P_\mathrm{dg}^\mathrm{init} > 0 \\ 0 & \text{otherwise} \end{cases} \\
  V_D &\leftarrow \text{max}(V_\mathrm{L}, V_T^{\min}) \\
  F_V &\leftarrow \text{linseg}(V_\mathrm{L};\, V_{t0}, V_{t1}, 1)\left[1 - \text{linseg}(V_\mathrm{L};\, V_{t2}, V_{t3}, 1)\right] \\
  F_f &\leftarrow \text{linseg}(\omega_0 f;\, 2\pi f_{t0}, 2\pi f_{t1}, 1)\left[1 - \text{linseg}(\omega_0 f;\, 2\pi f_{t2}, 2\pi f_{t3}, 1)\right] \\
  k_I &\leftarrow \dfrac{I^{\max}}{\sqrt{(I^{\max})^2 + \text{ramp}\left(\dfrac{1 + k_\mathrm{dg}^2}{V_D^2} - (I^{\max})^2\right)}} \\
  F_\mathrm{dg} &\leftarrow F_V F_f \\
  G_\mathrm{dg} &\leftarrow \dfrac{1}{V_D^2}F_\mathrm{dg} k_I P_\mathrm{dg} \\
  P_\mathrm{L} &\leftarrow P_\mathrm{net} + G_\mathrm{dg} V_\mathrm{L}^2 \\
  P_\mathrm{el0} &\leftarrow F_\mathrm{el}P_\mathrm{L} \\
  F_\mathrm{vl} &\leftarrow \text{linseg}(V_\mathrm{L};\, V_{d2}, V_{d1}, 1) \\
  V_\mathrm{x} &\leftarrow \text{max}(V_\mathrm{L},\, V_\mathrm{lo}) \\
  G_\mathrm{el} &\leftarrow \dfrac{F_\mathrm{vl} P_\mathrm{el0}}{V_\mathrm{x}^2} \\
  P_\mathrm{st0} &\leftarrow \dfrac{F_\mathrm{st}P_\mathrm{L}}{(P_\mathrm{1c}V_\mathrm{x}^{P_\mathrm{1e}} + P_\mathrm{2c}V_\mathrm{x}^{P_\mathrm{2e}} + P_3)(1 + P_\mathrm{frq}f_\Delta)} \\
  G_\mathrm{s} &\leftarrow \dfrac{P_\mathrm{st0}}{V_\mathrm{x}^2}(P_\mathrm{1c}V_\mathrm{x}^{P_\mathrm{1e}} + P_\mathrm{2c}V_\mathrm{x}^{P_\mathrm{2e}} + P_3)(1 + P_\mathrm{frq}(f - 1)) \\
  Q_\mathrm{st0} &\leftarrow k_\mathrm{st}P_\mathrm{st0} \\
  B_\mathrm{s} &\leftarrow \dfrac{Q_\mathrm{st0}}{V_\mathrm{x}^2}(Q_\mathrm{1c}V_\mathrm{x}^{Q_\mathrm{1e}} + Q_\mathrm{2c}V_\mathrm{x}^{Q_\mathrm{2e}} + Q_3)(1 + Q_\mathrm{frq}(f - 1)) \\
  B_\mathrm{f2} &\leftarrow (1 - F_\mathrm{b})B_\mathrm{f} \\
  T_{\mathrm{e}k} &\leftarrow E''_{r,k} I_{r,k} + E''_{i,k} I_{i,k} \\
  T_{\mathrm{load}k} &\leftarrow \dfrac{T_{\mathrm{e}k}}{(1 + \omega_k)^{e_{\mathrm{trq}k}}} \quad m_{3,k} = 1 \\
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
`omega_d` | [p.u.] | Motor D speed deviation               | $\omega_\mathrm{D}$
`pdg`     | [p.u.] | Active power of the generation        | System base
`qdg`     | [p.u.] | Reactive power of the generation      | System base
`cut`     | [-]    | Connected fraction of the generation  | $F_\mathrm{dg}$
