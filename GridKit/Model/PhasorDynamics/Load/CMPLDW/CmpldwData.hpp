/**
 * @file CmpldwData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the CMPLDW load model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the CMPLDW load model.
    enum class CmpldwParameters : size_t
    {
      Mbase,         ///< \f$S^\mathrm{base}\f$ Load power base
      Bss,           ///< \f$B_\mathrm{ss}\f$ Substation shunt susceptance
      Rfdr,          ///< \f$R_\mathrm{fdr}\f$ Feeder resistance
      Xfdr,          ///< \f$X_\mathrm{fdr}\f$ Feeder reactance
      Fb,            ///< \f$F_\mathrm{b}\f$ Fraction of the feeder shunt compensation at the substation end
      Xxf,           ///< \f$X_\mathrm{xf}\f$ Transformer reactance
      Tfixhs,        ///< \f$T_\mathrm{fixhs}\f$ Transformer high-side fixed tap
      Tfixls,        ///< \f$T_\mathrm{fixls}\f$ Transformer low-side fixed tap
      LTC,           ///< \f$M_\mathrm{LTC}\f$ Automatic tap adjustment
      Tmin,          ///< \f$T^{\min}\f$ Minimum variable tap
      Tmax,          ///< \f$T^{\max}\f$ Maximum variable tap
      step,          ///< \f$T^\mathrm{step}\f$ Variable tap step
      Vmin,          ///< \f$V^{\min}\f$ Minimum low-side bus voltage
      Vmax,          ///< \f$V^{\max}\f$ Maximum low-side bus voltage
      FmA,           ///< \f$F_\mathrm{mA}\f$ Motor A fraction of the active power
      FmB,           ///< \f$F_\mathrm{mB}\f$ Motor B fraction of the active power
      FmC,           ///< \f$F_\mathrm{mC}\f$ Motor C fraction of the active power
      FmD,           ///< \f$F_\mathrm{mD}\f$ Motor D fraction of the active power
      Fel,           ///< \f$F_\mathrm{el}\f$ Electronic fraction of the active power
      PFel,          ///< \f$p_\mathrm{fel}\f$ Electronic load power factor
      Vd1,           ///< \f$V_{d1}\f$ Voltage below which the electronic load decreases
      Vd2,           ///< \f$V_{d2}\f$ Voltage below which the electronic load is zero
      frcel,         ///< \f$F_\mathrm{rcel}\f$ Fraction of the electronic load that recovers from low voltage
      PFs,           ///< \f$p_\mathrm{fs}\f$ Static load power factor
      P1e,           ///< \f$P_\mathrm{1e}\f$ Static load exponent of active-power term 1
      P1c,           ///< \f$P_\mathrm{1c}\f$ Static load coefficient of active-power term 1
      P2e,           ///< \f$P_\mathrm{2e}\f$ Static load exponent of active-power term 2
      P2c,           ///< \f$P_\mathrm{2c}\f$ Static load coefficient of active-power term 2
      Pfrq,          ///< \f$P_\mathrm{frq}\f$ Static load frequency sensitivity of active power
      Q1e,           ///< \f$Q_\mathrm{1e}\f$ Static load exponent of reactive-power term 1
      Q1c,           ///< \f$Q_\mathrm{1c}\f$ Static load coefficient of reactive-power term 1
      Q2e,           ///< \f$Q_\mathrm{2e}\f$ Static load exponent of reactive-power term 2
      Q2c,           ///< \f$Q_\mathrm{2c}\f$ Static load coefficient of reactive-power term 2
      Qfrq,          ///< \f$Q_\mathrm{frq}\f$ Static load frequency sensitivity of reactive power
      Mtypa,         ///< \f$M_\mathrm{typA}\f$ Motor A type
      Mtypb,         ///< \f$M_\mathrm{typB}\f$ Motor B type
      Mtypc,         ///< \f$M_\mathrm{typC}\f$ Motor C type
      Mtypd,         ///< \f$M_\mathrm{typD}\f$ Motor D type
      LFma,          ///< \f$L_\mathrm{FA}\f$ Motor A loading factor
      Rsa_CompPFa,   ///< \f$R_\mathrm{aA}, p_\mathrm{fA}\f$ Motor A stator resistance; power factor
      Lsa_Vstalla,   ///< \f$L_\mathrm{sA}, V_\mathrm{stallA}\f$ Motor A synchronous reactance; stall voltage
      Lpa_Rstalla,   ///< \f$L'_\mathrm{A}, R_\mathrm{stallA}\f$ Motor A transient reactance; stall resistance
      Lppa_Xstalla,  ///< \f$L''_\mathrm{A}, X_\mathrm{stallA}\f$ Motor A sub-transient reactance; stall reactance
      Tpoa_Tstalla,  ///< \f$T'_\mathrm{poA}, T_\mathrm{stallA}\f$ Motor A transient rotor time constant; stall time delay
      Tppoa_Frsta,   ///< \f$T''_\mathrm{poA}, F_\mathrm{rstA}\f$ Motor A sub-transient rotor time constant; restarting fraction
      Ha_Vrsta,      ///< \f$H_\mathrm{A}, V_\mathrm{rstA}\f$ Motor A inertia constant; restart voltage
      Etrqa_Trsta,   ///< \f$e_\mathrm{trqA}, T_\mathrm{rstA}\f$ Motor A torque speed exponent; restart delay
      Vtr1a_Fuvra,   ///< \f$V_\mathrm{tr1A}, F_\mathrm{uvrA}\f$ Motor A first trip voltage; fraction with undervoltage relays
      Ttr1a_Vtr1a,   ///< \f$T_\mathrm{tr1A}, V_\mathrm{uv1A}\f$ Motor A first trip delay; first undervoltage relay voltage
      Ftr1a_TTr1a,   ///< \f$F_\mathrm{tr1A}, T_\mathrm{uv1A}\f$ Motor A first trip fraction; first undervoltage relay delay
      Vrc1a_Vtr2a,   ///< \f$V_\mathrm{rc1A}, V_\mathrm{uv2A}\f$ Motor A first reconnection voltage; second undervoltage relay voltage
      Trc1a_Ttr2a,   ///< \f$T_\mathrm{rc1A}, T_\mathrm{uv2A}\f$ Motor A first reconnection delay; second undervoltage relay delay
      Vtr2a_Vc1offa, ///< \f$V_\mathrm{tr2A}, V_\mathrm{c1offA}\f$ Motor A second trip voltage; voltage at which contactors start to open
      Ttr2a_Vc2offa, ///< \f$T_\mathrm{tr2A}, V_\mathrm{c2offA}\f$ Motor A second trip delay; voltage at which all contactors are open
      Ftr2a_Vc1ona,  ///< \f$F_\mathrm{tr2A}, V_\mathrm{c1onA}\f$ Motor A second trip fraction; voltage at which all contactors are closed
      Vrc2a_Vc2ona,  ///< \f$V_\mathrm{rc2A}, V_\mathrm{c2onA}\f$ Motor A second reconnection voltage; voltage at which contactors start to close
      Trc2a_Ttha,    ///< \f$T_\mathrm{rc2A}, T_\mathrm{thA}\f$ Motor A second reconnection delay; heating time constant
      Th1ta,         ///< \f$\theta_{1,\mathrm{A}}\f$ Motor A temperature at which relays start to trip
      Th2ta,         ///< \f$\theta_{2,\mathrm{A}}\f$ Motor A temperature at which all relays have tripped
      Tva,           ///< \f$T_\mathrm{vA}\f$ Motor A voltage measurement time constant
      LFmb,          ///< \f$L_\mathrm{FB}\f$ Motor B loading factor
      Rsb_CompPFb,   ///< \f$R_\mathrm{aB}, p_\mathrm{fB}\f$ Motor B stator resistance; power factor
      Lsb_Vstallb,   ///< \f$L_\mathrm{sB}, V_\mathrm{stallB}\f$ Motor B synchronous reactance; stall voltage
      Lpb_Rstallb,   ///< \f$L'_\mathrm{B}, R_\mathrm{stallB}\f$ Motor B transient reactance; stall resistance
      Lppb_Xstallb,  ///< \f$L''_\mathrm{B}, X_\mathrm{stallB}\f$ Motor B sub-transient reactance; stall reactance
      Tpob_Tstallb,  ///< \f$T'_\mathrm{poB}, T_\mathrm{stallB}\f$ Motor B transient rotor time constant; stall time delay
      Tppob_Frstb,   ///< \f$T''_\mathrm{poB}, F_\mathrm{rstB}\f$ Motor B sub-transient rotor time constant; restarting fraction
      Hb_Vrstb,      ///< \f$H_\mathrm{B}, V_\mathrm{rstB}\f$ Motor B inertia constant; restart voltage
      Etrqb_Trstb,   ///< \f$e_\mathrm{trqB}, T_\mathrm{rstB}\f$ Motor B torque speed exponent; restart delay
      Vtr1b_Fuvrb,   ///< \f$V_\mathrm{tr1B}, F_\mathrm{uvrB}\f$ Motor B first trip voltage; fraction with undervoltage relays
      Ttr1b_Vtr1b,   ///< \f$T_\mathrm{tr1B}, V_\mathrm{uv1B}\f$ Motor B first trip delay; first undervoltage relay voltage
      Ftr1b_TTr1b,   ///< \f$F_\mathrm{tr1B}, T_\mathrm{uv1B}\f$ Motor B first trip fraction; first undervoltage relay delay
      Vrc1b_Vtr2b,   ///< \f$V_\mathrm{rc1B}, V_\mathrm{uv2B}\f$ Motor B first reconnection voltage; second undervoltage relay voltage
      Trc1b_Ttr2b,   ///< \f$T_\mathrm{rc1B}, T_\mathrm{uv2B}\f$ Motor B first reconnection delay; second undervoltage relay delay
      Vtr2b_Vc1offb, ///< \f$V_\mathrm{tr2B}, V_\mathrm{c1offB}\f$ Motor B second trip voltage; voltage at which contactors start to open
      Ttr2b_Vc2offb, ///< \f$T_\mathrm{tr2B}, V_\mathrm{c2offB}\f$ Motor B second trip delay; voltage at which all contactors are open
      Ftr2b_Vc1onb,  ///< \f$F_\mathrm{tr2B}, V_\mathrm{c1onB}\f$ Motor B second trip fraction; voltage at which all contactors are closed
      Vrc2b_Vc2onb,  ///< \f$V_\mathrm{rc2B}, V_\mathrm{c2onB}\f$ Motor B second reconnection voltage; voltage at which contactors start to close
      Trc2b_Tthb,    ///< \f$T_\mathrm{rc2B}, T_\mathrm{thB}\f$ Motor B second reconnection delay; heating time constant
      Th1tb,         ///< \f$\theta_{1,\mathrm{B}}\f$ Motor B temperature at which relays start to trip
      Th2tb,         ///< \f$\theta_{2,\mathrm{B}}\f$ Motor B temperature at which all relays have tripped
      Tvb,           ///< \f$T_\mathrm{vB}\f$ Motor B voltage measurement time constant
      LFmc,          ///< \f$L_\mathrm{FC}\f$ Motor C loading factor
      Rsc_CompPFc,   ///< \f$R_\mathrm{aC}, p_\mathrm{fC}\f$ Motor C stator resistance; power factor
      Lsc_Vstallc,   ///< \f$L_\mathrm{sC}, V_\mathrm{stallC}\f$ Motor C synchronous reactance; stall voltage
      Lpc_Rstallc,   ///< \f$L'_\mathrm{C}, R_\mathrm{stallC}\f$ Motor C transient reactance; stall resistance
      Lppc_Xstallc,  ///< \f$L''_\mathrm{C}, X_\mathrm{stallC}\f$ Motor C sub-transient reactance; stall reactance
      Tpoc_Tstallc,  ///< \f$T'_\mathrm{poC}, T_\mathrm{stallC}\f$ Motor C transient rotor time constant; stall time delay
      Tppoc_Frstc,   ///< \f$T''_\mathrm{poC}, F_\mathrm{rstC}\f$ Motor C sub-transient rotor time constant; restarting fraction
      Hc_Vrstc,      ///< \f$H_\mathrm{C}, V_\mathrm{rstC}\f$ Motor C inertia constant; restart voltage
      Etrqc_Trstc,   ///< \f$e_\mathrm{trqC}, T_\mathrm{rstC}\f$ Motor C torque speed exponent; restart delay
      Vtr1c_Fuvrc,   ///< \f$V_\mathrm{tr1C}, F_\mathrm{uvrC}\f$ Motor C first trip voltage; fraction with undervoltage relays
      Ttr1c_Vtr1c,   ///< \f$T_\mathrm{tr1C}, V_\mathrm{uv1C}\f$ Motor C first trip delay; first undervoltage relay voltage
      Ftr1c_TTr1c,   ///< \f$F_\mathrm{tr1C}, T_\mathrm{uv1C}\f$ Motor C first trip fraction; first undervoltage relay delay
      Vrc1c_Vtr2c,   ///< \f$V_\mathrm{rc1C}, V_\mathrm{uv2C}\f$ Motor C first reconnection voltage; second undervoltage relay voltage
      Trc1c_Ttr2c,   ///< \f$T_\mathrm{rc1C}, T_\mathrm{uv2C}\f$ Motor C first reconnection delay; second undervoltage relay delay
      Vtr2c_Vc1offc, ///< \f$V_\mathrm{tr2C}, V_\mathrm{c1offC}\f$ Motor C second trip voltage; voltage at which contactors start to open
      Ttr2c_Vc2offc, ///< \f$T_\mathrm{tr2C}, V_\mathrm{c2offC}\f$ Motor C second trip delay; voltage at which all contactors are open
      Ftr2c_Vc1onc,  ///< \f$F_\mathrm{tr2C}, V_\mathrm{c1onC}\f$ Motor C second trip fraction; voltage at which all contactors are closed
      Vrc2c_Vc2onc,  ///< \f$V_\mathrm{rc2C}, V_\mathrm{c2onC}\f$ Motor C second reconnection voltage; voltage at which contactors start to close
      Trc2c_Tthc,    ///< \f$T_\mathrm{rc2C}, T_\mathrm{thC}\f$ Motor C second reconnection delay; heating time constant
      Th1tc,         ///< \f$\theta_{1,\mathrm{C}}\f$ Motor C temperature at which relays start to trip
      Th2tc,         ///< \f$\theta_{2,\mathrm{C}}\f$ Motor C temperature at which all relays have tripped
      Tvc,           ///< \f$T_\mathrm{vC}\f$ Motor C voltage measurement time constant
      LFmd,          ///< \f$L_\mathrm{FD}\f$ Motor D loading factor
      Rsd_CompPFd,   ///< \f$R_\mathrm{aD}, p_\mathrm{fD}\f$ Motor D stator resistance; power factor
      Lsd_Vstalld,   ///< \f$L_\mathrm{sD}, V_\mathrm{stallD}\f$ Motor D synchronous reactance; stall voltage
      Lpd_Rstalld,   ///< \f$L'_\mathrm{D}, R_\mathrm{stallD}\f$ Motor D transient reactance; stall resistance
      Lppd_Xstalld,  ///< \f$L''_\mathrm{D}, X_\mathrm{stallD}\f$ Motor D sub-transient reactance; stall reactance
      Tpod_Tstalld,  ///< \f$T'_\mathrm{poD}, T_\mathrm{stallD}\f$ Motor D transient rotor time constant; stall time delay
      Tppod_Frstd,   ///< \f$T''_\mathrm{poD}, F_\mathrm{rstD}\f$ Motor D sub-transient rotor time constant; restarting fraction
      Hd_Vrstd,      ///< \f$H_\mathrm{D}, V_\mathrm{rstD}\f$ Motor D inertia constant; restart voltage
      Etrqd_Trstd,   ///< \f$e_\mathrm{trqD}, T_\mathrm{rstD}\f$ Motor D torque speed exponent; restart delay
      Vtr1d_Fuvrd,   ///< \f$V_\mathrm{tr1D}, F_\mathrm{uvrD}\f$ Motor D first trip voltage; fraction with undervoltage relays
      Ttr1d_Vtr1d,   ///< \f$T_\mathrm{tr1D}, V_\mathrm{uv1D}\f$ Motor D first trip delay; first undervoltage relay voltage
      Ftr1d_TTr1d,   ///< \f$F_\mathrm{tr1D}, T_\mathrm{uv1D}\f$ Motor D first trip fraction; first undervoltage relay delay
      Vrc1d_Vtr2d,   ///< \f$V_\mathrm{rc1D}, V_\mathrm{uv2D}\f$ Motor D first reconnection voltage; second undervoltage relay voltage
      Trc1d_Ttr2d,   ///< \f$T_\mathrm{rc1D}, T_\mathrm{uv2D}\f$ Motor D first reconnection delay; second undervoltage relay delay
      Vtr2d_Vc1offd, ///< \f$V_\mathrm{tr2D}, V_\mathrm{c1offD}\f$ Motor D second trip voltage; voltage at which contactors start to open
      Ttr2d_Vc2offd, ///< \f$T_\mathrm{tr2D}, V_\mathrm{c2offD}\f$ Motor D second trip delay; voltage at which all contactors are open
      Ftr2d_Vc1ond,  ///< \f$F_\mathrm{tr2D}, V_\mathrm{c1onD}\f$ Motor D second trip fraction; voltage at which all contactors are closed
      Vrc2d_Vc2ond,  ///< \f$V_\mathrm{rc2D}, V_\mathrm{c2onD}\f$ Motor D second reconnection voltage; voltage at which contactors start to close
      Trc2d_Tthd,    ///< \f$T_\mathrm{rc2D}, T_\mathrm{thD}\f$ Motor D second reconnection delay; heating time constant
      Th1td,         ///< \f$\theta_{1,\mathrm{D}}\f$ Motor D temperature at which relays start to trip
      Th2td,         ///< \f$\theta_{2,\mathrm{D}}\f$ Motor D temperature at which all relays have tripped
      Tvd,           ///< \f$T_\mathrm{vD}\f$ Motor D voltage measurement time constant
    };

    /// Buses for the CMPLDW load model.
    enum class CmpldwBuses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the CMPLDW load model.
    enum class CmpldwSignalInputs : size_t
    {
      freq, ///< Optional bus frequency, absolute per unit signal ID
    };

    /// Signal outputs for the CMPLDW load model.
    enum class CmpldwSignalOutputs : size_t
    {
    };

    /// Variables available through the monitor interface.
    enum class CmpldwMonitorableVariables : size_t
    {
      ir,      ///< Terminal current, real component (system base)
      ii,      ///< Terminal current, imaginary component (system base)
      p,       ///< Active power into the bus (system base)
      q,       ///< Reactive power into the bus (system base)
      vload,   ///< Load bus voltage magnitude
      omega_a, ///< Motor A speed deviation
      omega_b, ///< Motor B speed deviation
      omega_c, ///< Motor C speed deviation
      omega_d, ///< Motor D speed deviation
    };

    /// Initial values for the CMPLDW load model.
    enum class CmpldwInitialValues : size_t
    {
      ir,         ///< Initial real terminal current into the bus on system base
      ii,         ///< Initial imaginary terminal current into the bus on system base
      in_service, ///< Initial service status
      freq,       ///< Bus frequency, absolute per unit
      speed_a,    ///< Motor A speed deviation
      speed_b,    ///< Motor B speed deviation
      speed_c,    ///< Motor C speed deviation
      speed_d,    ///< Motor D speed deviation
      bf,         ///< Total feeder shunt compensation
    };

    /**
     * @brief Model data for CMPLDW: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Cmpldw
     */
    template <typename real_type, typename index_type>
    using CmpldwData =
        ComponentData<real_type,
                      index_type,
                      CmpldwParameters,
                      CmpldwBuses,
                      CmpldwSignalInputs,
                      CmpldwSignalOutputs,
                      CmpldwMonitorableVariables,
                      CmpldwInitialValues>;

    /// Type of the manifest of the CMPLDW data
    using CmpldwManifest = ComponentManifest<CmpldwParameters,
                                             CmpldwBuses,
                                             CmpldwSignalInputs,
                                             CmpldwSignalOutputs,
                                             CmpldwMonitorableVariables,
                                             CmpldwInitialValues>;

    /// Units, symbols and descriptions of the CMPLDW data
    inline constexpr CmpldwManifest CMPLDW_MANIFEST{
        .class_name     = "Cmpldw",
        .description    = "Composite load model of four motors, electronic load, and static load behind a transformer and feeder",
        .parameters     = {{
            {CmpldwParameters::Mbase, "MVA", "S^\\mathrm{base}", "Load power base"},
            {CmpldwParameters::Bss, "p.u.", "B_\\mathrm{ss}", "Substation shunt susceptance"},
            {CmpldwParameters::Rfdr, "p.u.", "R_\\mathrm{fdr}", "Feeder resistance"},
            {CmpldwParameters::Xfdr, "p.u.", "X_\\mathrm{fdr}", "Feeder reactance"},
            {CmpldwParameters::Fb, "-", "F_\\mathrm{b}", "Fraction of the feeder shunt compensation at the substation end"},
            {CmpldwParameters::Xxf, "p.u.", "X_\\mathrm{xf}", "Transformer reactance"},
            {CmpldwParameters::Tfixhs, "p.u.", "T_\\mathrm{fixhs}", "Transformer high-side fixed tap"},
            {CmpldwParameters::Tfixls, "p.u.", "T_\\mathrm{fixls}", "Transformer low-side fixed tap"},
            {CmpldwParameters::LTC, "-", "M_\\mathrm{LTC}", "Automatic tap adjustment"},
            {CmpldwParameters::Tmin, "p.u.", "T^{\\min}", "Minimum variable tap"},
            {CmpldwParameters::Tmax, "p.u.", "T^{\\max}", "Maximum variable tap"},
            {CmpldwParameters::step, "p.u.", "T^\\mathrm{step}", "Variable tap step"},
            {CmpldwParameters::Vmin, "p.u.", "V^{\\min}", "Minimum low-side bus voltage"},
            {CmpldwParameters::Vmax, "p.u.", "V^{\\max}", "Maximum low-side bus voltage"},
            {CmpldwParameters::FmA, "-", "F_\\mathrm{mA}", "Motor A fraction of the active power"},
            {CmpldwParameters::FmB, "-", "F_\\mathrm{mB}", "Motor B fraction of the active power"},
            {CmpldwParameters::FmC, "-", "F_\\mathrm{mC}", "Motor C fraction of the active power"},
            {CmpldwParameters::FmD, "-", "F_\\mathrm{mD}", "Motor D fraction of the active power"},
            {CmpldwParameters::Fel, "-", "F_\\mathrm{el}", "Electronic fraction of the active power"},
            {CmpldwParameters::PFel, "-", "p_\\mathrm{fel}", "Electronic load power factor"},
            {CmpldwParameters::Vd1, "p.u.", "V_{d1}", "Voltage below which the electronic load decreases"},
            {CmpldwParameters::Vd2, "p.u.", "V_{d2}", "Voltage below which the electronic load is zero"},
            {CmpldwParameters::frcel, "-", "F_\\mathrm{rcel}", "Fraction of the electronic load that recovers from low voltage"},
            {CmpldwParameters::PFs, "-", "p_\\mathrm{fs}", "Static load power factor"},
            {CmpldwParameters::P1e, "-", "P_\\mathrm{1e}", "Static load exponent of active-power term 1"},
            {CmpldwParameters::P1c, "-", "P_\\mathrm{1c}", "Static load coefficient of active-power term 1"},
            {CmpldwParameters::P2e, "-", "P_\\mathrm{2e}", "Static load exponent of active-power term 2"},
            {CmpldwParameters::P2c, "-", "P_\\mathrm{2c}", "Static load coefficient of active-power term 2"},
            {CmpldwParameters::Pfrq, "p.u.", "P_\\mathrm{frq}", "Static load frequency sensitivity of active power"},
            {CmpldwParameters::Q1e, "-", "Q_\\mathrm{1e}", "Static load exponent of reactive-power term 1"},
            {CmpldwParameters::Q1c, "-", "Q_\\mathrm{1c}", "Static load coefficient of reactive-power term 1"},
            {CmpldwParameters::Q2e, "-", "Q_\\mathrm{2e}", "Static load exponent of reactive-power term 2"},
            {CmpldwParameters::Q2c, "-", "Q_\\mathrm{2c}", "Static load coefficient of reactive-power term 2"},
            {CmpldwParameters::Qfrq, "p.u.", "Q_\\mathrm{frq}", "Static load frequency sensitivity of reactive power"},
            {CmpldwParameters::Mtypa, "-", "M_\\mathrm{typA}", "Motor A type"},
            {CmpldwParameters::Mtypb, "-", "M_\\mathrm{typB}", "Motor B type"},
            {CmpldwParameters::Mtypc, "-", "M_\\mathrm{typC}", "Motor C type"},
            {CmpldwParameters::Mtypd, "-", "M_\\mathrm{typD}", "Motor D type"},
            {CmpldwParameters::LFma, "-", "L_\\mathrm{FA}", "Motor A loading factor"},
            {CmpldwParameters::Rsa_CompPFa, "p.u., -", "R_\\mathrm{aA}, p_\\mathrm{fA}", "Motor A stator resistance; power factor"},
            {CmpldwParameters::Lsa_Vstalla, "p.u.", "L_\\mathrm{sA}, V_\\mathrm{stallA}", "Motor A synchronous reactance; stall voltage"},
            {CmpldwParameters::Lpa_Rstalla, "p.u.", "L'_\\mathrm{A}, R_\\mathrm{stallA}", "Motor A transient reactance; stall resistance"},
            {CmpldwParameters::Lppa_Xstalla, "p.u.", "L''_\\mathrm{A}, X_\\mathrm{stallA}", "Motor A sub-transient reactance; stall reactance"},
            {CmpldwParameters::Tpoa_Tstalla, "s", "T'_\\mathrm{poA}, T_\\mathrm{stallA}", "Motor A transient rotor time constant; stall time delay"},
            {CmpldwParameters::Tppoa_Frsta, "s, -", "T''_\\mathrm{poA}, F_\\mathrm{rstA}", "Motor A sub-transient rotor time constant; restarting fraction"},
            {CmpldwParameters::Ha_Vrsta, "s, p.u.", "H_\\mathrm{A}, V_\\mathrm{rstA}", "Motor A inertia constant; restart voltage"},
            {CmpldwParameters::Etrqa_Trsta, "-, s", "e_\\mathrm{trqA}, T_\\mathrm{rstA}", "Motor A torque speed exponent; restart delay"},
            {CmpldwParameters::Vtr1a_Fuvra, "p.u., -", "V_\\mathrm{tr1A}, F_\\mathrm{uvrA}", "Motor A first trip voltage; fraction with undervoltage relays"},
            {CmpldwParameters::Ttr1a_Vtr1a, "s, p.u.", "T_\\mathrm{tr1A}, V_\\mathrm{uv1A}", "Motor A first trip delay; first undervoltage relay voltage"},
            {CmpldwParameters::Ftr1a_TTr1a, "-, s", "F_\\mathrm{tr1A}, T_\\mathrm{uv1A}", "Motor A first trip fraction; first undervoltage relay delay"},
            {CmpldwParameters::Vrc1a_Vtr2a, "p.u.", "V_\\mathrm{rc1A}, V_\\mathrm{uv2A}", "Motor A first reconnection voltage; second undervoltage relay voltage"},
            {CmpldwParameters::Trc1a_Ttr2a, "s", "T_\\mathrm{rc1A}, T_\\mathrm{uv2A}", "Motor A first reconnection delay; second undervoltage relay delay"},
            {CmpldwParameters::Vtr2a_Vc1offa, "p.u.", "V_\\mathrm{tr2A}, V_\\mathrm{c1offA}", "Motor A second trip voltage; voltage at which contactors start to open"},
            {CmpldwParameters::Ttr2a_Vc2offa, "s, p.u.", "T_\\mathrm{tr2A}, V_\\mathrm{c2offA}", "Motor A second trip delay; voltage at which all contactors are open"},
            {CmpldwParameters::Ftr2a_Vc1ona, "-, p.u.", "F_\\mathrm{tr2A}, V_\\mathrm{c1onA}", "Motor A second trip fraction; voltage at which all contactors are closed"},
            {CmpldwParameters::Vrc2a_Vc2ona, "p.u.", "V_\\mathrm{rc2A}, V_\\mathrm{c2onA}", "Motor A second reconnection voltage; voltage at which contactors start to close"},
            {CmpldwParameters::Trc2a_Ttha, "s", "T_\\mathrm{rc2A}, T_\\mathrm{thA}", "Motor A second reconnection delay; heating time constant"},
            {CmpldwParameters::Th1ta, "p.u.", "\\theta_{1,\\mathrm{A}}", "Motor A temperature at which relays start to trip"},
            {CmpldwParameters::Th2ta, "p.u.", "\\theta_{2,\\mathrm{A}}", "Motor A temperature at which all relays have tripped"},
            {CmpldwParameters::Tva, "s", "T_\\mathrm{vA}", "Motor A voltage measurement time constant"},
            {CmpldwParameters::LFmb, "-", "L_\\mathrm{FB}", "Motor B loading factor"},
            {CmpldwParameters::Rsb_CompPFb, "p.u., -", "R_\\mathrm{aB}, p_\\mathrm{fB}", "Motor B stator resistance; power factor"},
            {CmpldwParameters::Lsb_Vstallb, "p.u.", "L_\\mathrm{sB}, V_\\mathrm{stallB}", "Motor B synchronous reactance; stall voltage"},
            {CmpldwParameters::Lpb_Rstallb, "p.u.", "L'_\\mathrm{B}, R_\\mathrm{stallB}", "Motor B transient reactance; stall resistance"},
            {CmpldwParameters::Lppb_Xstallb, "p.u.", "L''_\\mathrm{B}, X_\\mathrm{stallB}", "Motor B sub-transient reactance; stall reactance"},
            {CmpldwParameters::Tpob_Tstallb, "s", "T'_\\mathrm{poB}, T_\\mathrm{stallB}", "Motor B transient rotor time constant; stall time delay"},
            {CmpldwParameters::Tppob_Frstb, "s, -", "T''_\\mathrm{poB}, F_\\mathrm{rstB}", "Motor B sub-transient rotor time constant; restarting fraction"},
            {CmpldwParameters::Hb_Vrstb, "s, p.u.", "H_\\mathrm{B}, V_\\mathrm{rstB}", "Motor B inertia constant; restart voltage"},
            {CmpldwParameters::Etrqb_Trstb, "-, s", "e_\\mathrm{trqB}, T_\\mathrm{rstB}", "Motor B torque speed exponent; restart delay"},
            {CmpldwParameters::Vtr1b_Fuvrb, "p.u., -", "V_\\mathrm{tr1B}, F_\\mathrm{uvrB}", "Motor B first trip voltage; fraction with undervoltage relays"},
            {CmpldwParameters::Ttr1b_Vtr1b, "s, p.u.", "T_\\mathrm{tr1B}, V_\\mathrm{uv1B}", "Motor B first trip delay; first undervoltage relay voltage"},
            {CmpldwParameters::Ftr1b_TTr1b, "-, s", "F_\\mathrm{tr1B}, T_\\mathrm{uv1B}", "Motor B first trip fraction; first undervoltage relay delay"},
            {CmpldwParameters::Vrc1b_Vtr2b, "p.u.", "V_\\mathrm{rc1B}, V_\\mathrm{uv2B}", "Motor B first reconnection voltage; second undervoltage relay voltage"},
            {CmpldwParameters::Trc1b_Ttr2b, "s", "T_\\mathrm{rc1B}, T_\\mathrm{uv2B}", "Motor B first reconnection delay; second undervoltage relay delay"},
            {CmpldwParameters::Vtr2b_Vc1offb, "p.u.", "V_\\mathrm{tr2B}, V_\\mathrm{c1offB}", "Motor B second trip voltage; voltage at which contactors start to open"},
            {CmpldwParameters::Ttr2b_Vc2offb, "s, p.u.", "T_\\mathrm{tr2B}, V_\\mathrm{c2offB}", "Motor B second trip delay; voltage at which all contactors are open"},
            {CmpldwParameters::Ftr2b_Vc1onb, "-, p.u.", "F_\\mathrm{tr2B}, V_\\mathrm{c1onB}", "Motor B second trip fraction; voltage at which all contactors are closed"},
            {CmpldwParameters::Vrc2b_Vc2onb, "p.u.", "V_\\mathrm{rc2B}, V_\\mathrm{c2onB}", "Motor B second reconnection voltage; voltage at which contactors start to close"},
            {CmpldwParameters::Trc2b_Tthb, "s", "T_\\mathrm{rc2B}, T_\\mathrm{thB}", "Motor B second reconnection delay; heating time constant"},
            {CmpldwParameters::Th1tb, "p.u.", "\\theta_{1,\\mathrm{B}}", "Motor B temperature at which relays start to trip"},
            {CmpldwParameters::Th2tb, "p.u.", "\\theta_{2,\\mathrm{B}}", "Motor B temperature at which all relays have tripped"},
            {CmpldwParameters::Tvb, "s", "T_\\mathrm{vB}", "Motor B voltage measurement time constant"},
            {CmpldwParameters::LFmc, "-", "L_\\mathrm{FC}", "Motor C loading factor"},
            {CmpldwParameters::Rsc_CompPFc, "p.u., -", "R_\\mathrm{aC}, p_\\mathrm{fC}", "Motor C stator resistance; power factor"},
            {CmpldwParameters::Lsc_Vstallc, "p.u.", "L_\\mathrm{sC}, V_\\mathrm{stallC}", "Motor C synchronous reactance; stall voltage"},
            {CmpldwParameters::Lpc_Rstallc, "p.u.", "L'_\\mathrm{C}, R_\\mathrm{stallC}", "Motor C transient reactance; stall resistance"},
            {CmpldwParameters::Lppc_Xstallc, "p.u.", "L''_\\mathrm{C}, X_\\mathrm{stallC}", "Motor C sub-transient reactance; stall reactance"},
            {CmpldwParameters::Tpoc_Tstallc, "s", "T'_\\mathrm{poC}, T_\\mathrm{stallC}", "Motor C transient rotor time constant; stall time delay"},
            {CmpldwParameters::Tppoc_Frstc, "s, -", "T''_\\mathrm{poC}, F_\\mathrm{rstC}", "Motor C sub-transient rotor time constant; restarting fraction"},
            {CmpldwParameters::Hc_Vrstc, "s, p.u.", "H_\\mathrm{C}, V_\\mathrm{rstC}", "Motor C inertia constant; restart voltage"},
            {CmpldwParameters::Etrqc_Trstc, "-, s", "e_\\mathrm{trqC}, T_\\mathrm{rstC}", "Motor C torque speed exponent; restart delay"},
            {CmpldwParameters::Vtr1c_Fuvrc, "p.u., -", "V_\\mathrm{tr1C}, F_\\mathrm{uvrC}", "Motor C first trip voltage; fraction with undervoltage relays"},
            {CmpldwParameters::Ttr1c_Vtr1c, "s, p.u.", "T_\\mathrm{tr1C}, V_\\mathrm{uv1C}", "Motor C first trip delay; first undervoltage relay voltage"},
            {CmpldwParameters::Ftr1c_TTr1c, "-, s", "F_\\mathrm{tr1C}, T_\\mathrm{uv1C}", "Motor C first trip fraction; first undervoltage relay delay"},
            {CmpldwParameters::Vrc1c_Vtr2c, "p.u.", "V_\\mathrm{rc1C}, V_\\mathrm{uv2C}", "Motor C first reconnection voltage; second undervoltage relay voltage"},
            {CmpldwParameters::Trc1c_Ttr2c, "s", "T_\\mathrm{rc1C}, T_\\mathrm{uv2C}", "Motor C first reconnection delay; second undervoltage relay delay"},
            {CmpldwParameters::Vtr2c_Vc1offc, "p.u.", "V_\\mathrm{tr2C}, V_\\mathrm{c1offC}", "Motor C second trip voltage; voltage at which contactors start to open"},
            {CmpldwParameters::Ttr2c_Vc2offc, "s, p.u.", "T_\\mathrm{tr2C}, V_\\mathrm{c2offC}", "Motor C second trip delay; voltage at which all contactors are open"},
            {CmpldwParameters::Ftr2c_Vc1onc, "-, p.u.", "F_\\mathrm{tr2C}, V_\\mathrm{c1onC}", "Motor C second trip fraction; voltage at which all contactors are closed"},
            {CmpldwParameters::Vrc2c_Vc2onc, "p.u.", "V_\\mathrm{rc2C}, V_\\mathrm{c2onC}", "Motor C second reconnection voltage; voltage at which contactors start to close"},
            {CmpldwParameters::Trc2c_Tthc, "s", "T_\\mathrm{rc2C}, T_\\mathrm{thC}", "Motor C second reconnection delay; heating time constant"},
            {CmpldwParameters::Th1tc, "p.u.", "\\theta_{1,\\mathrm{C}}", "Motor C temperature at which relays start to trip"},
            {CmpldwParameters::Th2tc, "p.u.", "\\theta_{2,\\mathrm{C}}", "Motor C temperature at which all relays have tripped"},
            {CmpldwParameters::Tvc, "s", "T_\\mathrm{vC}", "Motor C voltage measurement time constant"},
            {CmpldwParameters::LFmd, "-", "L_\\mathrm{FD}", "Motor D loading factor"},
            {CmpldwParameters::Rsd_CompPFd, "p.u., -", "R_\\mathrm{aD}, p_\\mathrm{fD}", "Motor D stator resistance; power factor"},
            {CmpldwParameters::Lsd_Vstalld, "p.u.", "L_\\mathrm{sD}, V_\\mathrm{stallD}", "Motor D synchronous reactance; stall voltage"},
            {CmpldwParameters::Lpd_Rstalld, "p.u.", "L'_\\mathrm{D}, R_\\mathrm{stallD}", "Motor D transient reactance; stall resistance"},
            {CmpldwParameters::Lppd_Xstalld, "p.u.", "L''_\\mathrm{D}, X_\\mathrm{stallD}", "Motor D sub-transient reactance; stall reactance"},
            {CmpldwParameters::Tpod_Tstalld, "s", "T'_\\mathrm{poD}, T_\\mathrm{stallD}", "Motor D transient rotor time constant; stall time delay"},
            {CmpldwParameters::Tppod_Frstd, "s, -", "T''_\\mathrm{poD}, F_\\mathrm{rstD}", "Motor D sub-transient rotor time constant; restarting fraction"},
            {CmpldwParameters::Hd_Vrstd, "s, p.u.", "H_\\mathrm{D}, V_\\mathrm{rstD}", "Motor D inertia constant; restart voltage"},
            {CmpldwParameters::Etrqd_Trstd, "-, s", "e_\\mathrm{trqD}, T_\\mathrm{rstD}", "Motor D torque speed exponent; restart delay"},
            {CmpldwParameters::Vtr1d_Fuvrd, "p.u., -", "V_\\mathrm{tr1D}, F_\\mathrm{uvrD}", "Motor D first trip voltage; fraction with undervoltage relays"},
            {CmpldwParameters::Ttr1d_Vtr1d, "s, p.u.", "T_\\mathrm{tr1D}, V_\\mathrm{uv1D}", "Motor D first trip delay; first undervoltage relay voltage"},
            {CmpldwParameters::Ftr1d_TTr1d, "-, s", "F_\\mathrm{tr1D}, T_\\mathrm{uv1D}", "Motor D first trip fraction; first undervoltage relay delay"},
            {CmpldwParameters::Vrc1d_Vtr2d, "p.u.", "V_\\mathrm{rc1D}, V_\\mathrm{uv2D}", "Motor D first reconnection voltage; second undervoltage relay voltage"},
            {CmpldwParameters::Trc1d_Ttr2d, "s", "T_\\mathrm{rc1D}, T_\\mathrm{uv2D}", "Motor D first reconnection delay; second undervoltage relay delay"},
            {CmpldwParameters::Vtr2d_Vc1offd, "p.u.", "V_\\mathrm{tr2D}, V_\\mathrm{c1offD}", "Motor D second trip voltage; voltage at which contactors start to open"},
            {CmpldwParameters::Ttr2d_Vc2offd, "s, p.u.", "T_\\mathrm{tr2D}, V_\\mathrm{c2offD}", "Motor D second trip delay; voltage at which all contactors are open"},
            {CmpldwParameters::Ftr2d_Vc1ond, "-, p.u.", "F_\\mathrm{tr2D}, V_\\mathrm{c1onD}", "Motor D second trip fraction; voltage at which all contactors are closed"},
            {CmpldwParameters::Vrc2d_Vc2ond, "p.u.", "V_\\mathrm{rc2D}, V_\\mathrm{c2onD}", "Motor D second reconnection voltage; voltage at which contactors start to close"},
            {CmpldwParameters::Trc2d_Tthd, "s", "T_\\mathrm{rc2D}, T_\\mathrm{thD}", "Motor D second reconnection delay; heating time constant"},
            {CmpldwParameters::Th1td, "p.u.", "\\theta_{1,\\mathrm{D}}", "Motor D temperature at which relays start to trip"},
            {CmpldwParameters::Th2td, "p.u.", "\\theta_{2,\\mathrm{D}}", "Motor D temperature at which all relays have tripped"},
            {CmpldwParameters::Tvd, "s", "T_\\mathrm{vD}", "Motor D voltage measurement time constant"},
        }},
        .buses          = {{
            {CmpldwBuses::bus, "Terminal bus"},
        }},
        .inputs         = {{
            {CmpldwSignalInputs::freq, "Bus frequency, absolute per unit"},
        }},
        .outputs        = {},
        .monitors       = {{
            {CmpldwMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {CmpldwMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {CmpldwMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {CmpldwMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
            {CmpldwMonitorableVariables::vload, "p.u.", "Load bus voltage magnitude"},
            {CmpldwMonitorableVariables::omega_a, "p.u.", "Motor A speed deviation"},
            {CmpldwMonitorableVariables::omega_b, "p.u.", "Motor B speed deviation"},
            {CmpldwMonitorableVariables::omega_c, "p.u.", "Motor C speed deviation"},
            {CmpldwMonitorableVariables::omega_d, "p.u.", "Motor D speed deviation"},
        }},
        .initial_values = {{
            {CmpldwInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {CmpldwInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {CmpldwInitialValues::in_service, "boolean", "Initial service status"},
            {CmpldwInitialValues::freq, "p.u.", "Bus frequency, absolute per unit"},
            {CmpldwInitialValues::speed_a, "p.u.", "Motor A speed deviation"},
            {CmpldwInitialValues::speed_b, "p.u.", "Motor B speed deviation"},
            {CmpldwInitialValues::speed_c, "p.u.", "Motor C speed deviation"},
            {CmpldwInitialValues::speed_d, "p.u.", "Motor D speed deviation"},
            {CmpldwInitialValues::bf, "p.u.", "Total feeder shunt compensation"},
        }},
    };

    static_assert(CMPLDW_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
